import html
import json
import re
import subprocess
from dataclasses import asdict, dataclass
from enum import Enum
from urllib.parse import quote, urlencode


MARKER = "<!-- treetime-previews -->"
LEGACY_MARKERS = ("<!-- web-preview -->", "<!-- docs-preview -->")
CACHE_MARKER = "<!-- preview-deployments\n"
LEGACY_COMMIT = re.compile(r"^Commit ([0-9a-f]{7,64})", re.MULTILINE)


def refresh(repository: str, pr_number: int) -> None:
    pr = api(repository, f"pulls/{pr_number}")
    if pr["state"] != "open" or pr["head"]["repo"]["full_name"] != repository:
        return
    branch = pr["head"]["ref"]
    label = branch_label(branch)
    comments = pages(repository, f"issues/{pr_number}/comments?per_page=100")
    comments = [
        comment for comment in comments
        if comment["user"]["login"] == "github-actions[bot]"
        and comment.get("body", "").startswith((MARKER, *LEGACY_MARKERS))
    ]
    previous = previous_deployments(repository, comments, branch)
    sections = [
        section(repository, pr_number, site, branch, label, pr["head"]["sha"], previous.get(site.name))
        for site in SITES.values()
    ]
    sections = [value for value in sections if value is not None]
    if not sections:
        return
    body = f"{MARKER}\n## Previews\n\n" + "\n\n---\n\n".join(value.text for value in sections)
    cache = {value.site: asdict(value.deployment) for value in sections
             if value.deployment.sha is not None or value.deployment.pr_sha is not None}
    cache = json.dumps({"branch": branch, "sites": cache}, sort_keys=True).replace("<", "\\u003c").replace(">", "\\u003e")
    body += f"\n\n{CACHE_MARKER}{cache}\n-->"
    current = api(repository, f"pulls/{pr_number}")
    if current["state"] != "open" or current["head"]["sha"] != pr["head"]["sha"] or current["head"]["ref"] != branch:
        return
    shared = sorted(
        (comment for comment in comments if comment["body"].startswith(MARKER)),
        key=lambda comment: comment["id"],
    )
    candidates = shared or sorted(comments, key=lambda comment: comment["id"])
    if candidates:
        canonical = candidates[0]
        if canonical["body"] != body:
            api(repository, f"issues/comments/{canonical['id']}", "PATCH", {"body": body})
    else:
        canonical = api(repository, f"issues/{pr_number}/comments", "POST", {"body": body})
    for comment in comments:
        if comment["id"] != canonical["id"]:
            api(repository, f"issues/comments/{comment['id']}", "DELETE")


def targets(repository: str, branch: str, pr_number: int | None) -> list[int]:
    if pr_number is not None:
        prs = [api(repository, f"pulls/{pr_number}")]
    else:
        query = urlencode({"state": "open", "head": f"{repository.split('/')[0]}:{branch}", "per_page": 100})
        prs = pages(repository, f"pulls?{query}")
    return [
        pr["number"] for pr in prs
        if pr["state"] == "open" and pr["head"]["repo"]["full_name"] == repository
    ]


def record(repository: str, site: "Site", branch: str, commit: str, run_id: int, attempt: int, prs: list[int]) -> None:
    environment = f"preview-{site.name}-{branch_label(branch)}"
    payload = {"branch": branch, "run_id": run_id, "attempt": attempt, "prs": prs}
    query = urlencode({"environment": environment, "per_page": 100})
    deployment = next((value for value in pages(repository, f"deployments?{query}")
                       if value["sha"] == commit and value["payload"] == payload), None)
    if deployment is None:
        deployment = api(repository, "deployments", "POST", {
            "ref": commit,
            "environment": environment,
            "auto_merge": False,
            "required_contexts": [],
            "transient_environment": True,
            "production_environment": False,
            "payload": payload,
        })
    statuses = api(repository, f"deployments/{deployment['id']}/statuses?per_page=1")
    if statuses and statuses[0]["state"] == "success":
        return
    api(repository, f"deployments/{deployment['id']}/statuses", "POST", {
        "state": "success",
        "auto_inactive": False,
        "environment_url": site.url(branch_label(branch)),
        "log_url": f"https://github.com/{repository}/actions/runs/{run_id}/attempts/{attempt}",
    })


def current_run(repository: str, site: "Site", branch: str, commit: str, run_id: int, attempt: int) -> bool:
    query = urlencode({"branch": branch, "head_sha": commit, "per_page": 100})
    run = select_run(pages(repository, f"actions/workflows/{site.workflow}/runs?{query}", "workflow_runs"), commit)
    return run is not None and (run["id"], run["run_attempt"]) == (run_id, attempt)


def section(repository: str, pr_number: int, site: "Site", branch: str, label: str, head: str,
            previous: "PublishedPreviews | None" = None) -> "PreviewSection | None":
    query = urlencode({"branch": branch, "per_page": 100})
    runs = pages(repository, f"actions/workflows/{site.workflow}/runs?{query}", "workflow_runs")
    run = select_run(runs, head)
    published = last_deployments(repository, site, branch, label, pr_number)
    previous = previous or PublishedPreviews()
    deployment = PublishedPreviews(published.sha or previous.sha, published.pr_sha or previous.pr_sha)
    if run is None:
        return None
    jobs = pages(repository, f"actions/runs/{run['id']}/jobs?filter=all&per_page=100", "jobs")
    state = pipeline_state(run, jobs, site.build_job)
    if state == State.SUCCESS and deployment.sha != run["head_sha"]:
        state = State.SKIPPED
    text = render_section(repository, pr_number, site, branch, label, head, run, state, deployment)
    return PreviewSection(site.name, text, deployment)


def select_run(runs: list[dict], head: str) -> dict | None:
    candidates = [run for run in runs if run["head_sha"] == head]
    return max(candidates or runs, key=lambda run: (run["run_number"], run["run_attempt"]), default=None)


def pipeline_state(run: dict, jobs: list[dict], build_job: str) -> "State":
    jobs = list({job["name"]: job for job in sorted(jobs, key=lambda job: job["id"])}.values())
    jobs = [job for job in jobs if job["name"] == build_job or job["name"].endswith((" / Plan", " / Previews"))]
    conclusions = {job["conclusion"] for job in jobs}
    if conclusions & {"failure", "timed_out", "action_required", "startup_failure"}:
        return State.FAILED
    if "cancelled" in conclusions:
        return State.CANCELLED
    preview = next((job for job in jobs if job["name"].endswith(" / Previews")), None)
    if preview is not None and preview["conclusion"] == "success":
        return State.SUCCESS
    if run["status"] == "completed":
        if run["conclusion"] == "cancelled":
            return State.CANCELLED
        return State.SKIPPED
    if preview is not None and preview["conclusion"] == "skipped":
        return State.SKIPPED
    return State.BUILDING


def render_section(repository: str, pr_number: int, site: "Site", branch: str, label: str, head: str,
                   run: dict, state: "State", deployment: "PublishedPreviews") -> str:
    base = f"https://github.com/{repository}"
    commit = run["head_sha"]
    metadata = (
        f"[{commit[:7]}]({base}/commit/{commit}) | "
        f"[{markdown_label(branch)}]({base}/tree/{quote(branch, safe='')}) | "
        f"[Build {run['id']}]({base}/actions/runs/{run['id']}/attempts/{run['run_attempt']}) | {state.value}"
    )
    urls = (
        (site.host(f"pr-{pr_number}"), deployment.pr_sha),
        (site.host(label), deployment.sha),
        (site.host(f"commit-{(deployment.sha or commit)[:7]}"), deployment.sha),
    )
    links = [render_link(host, published, head, state) for host, published in urls]
    return f"### {site.title}\n\n{metadata}\n\n" + "\n".join(links)


@dataclass(frozen=True)
class Site:
    name: str
    title: str
    build_job: str
    workflow: str
    folder: str
    production: str
    prefix: str = ""

    def host(self, label: str) -> str:
        return f"{label}.{self.folder}{self.prefix}"

    def url(self, label: str) -> str:
        return f"https://{self.host(label)}"


class State(Enum):
    BUILDING = "⏳ **building**"
    SUCCESS = "✅ **success**"
    FAILED = "❌ **failed**"
    CANCELLED = "⏹️ **cancelled**"
    SKIPPED = "⏭️ **skipped**"


@dataclass(frozen=True)
class PreviewSection:
    site: str
    text: str
    deployment: "PublishedPreviews"


@dataclass(frozen=True)
class PublishedPreviews:
    sha: str | None = None
    pr_sha: str | None = None


SITES = {
    "web": Site("web", "🌐 Web", "Build the web app", "web.yml", "previews.treetime.neherlab.org", "treetime.neherlab.org"),
    "docs": Site("docs", "📚 Docs", "Build the docs site", "docs.yml", "docs.previews.treetime.neherlab.org", "docs.treetime.neherlab.org", "/dev"),
}


def render_link(host: str, published: str | None, head: str, state: State) -> str:
    if published is None:
        return f"- `{host}` (soon)"
    outdated = " (**outdated**)" if published != head or state in (State.BUILDING, State.FAILED) else ""
    return f"- [{host}](https://{host}){outdated}"


def previous_deployments(repository: str, comments: list[dict], branch: str) -> dict[str, PublishedPreviews]:
    shared = next((comment for comment in comments if comment["body"].startswith(MARKER)), None)
    if shared is not None and CACHE_MARKER in shared["body"]:
        cache = json.loads(shared["body"].split(CACHE_MARKER, 1)[1].split("\n-->", 1)[0])
        return {site: PublishedPreviews(value.get("sha"), value.get("pr_sha"))
                for site, value in cache["sites"].items()} if cache["branch"] == branch else {}
    previous = {}
    for site in SITES.values():
        legacy = next((comment for comment in comments if comment["body"].startswith(f"<!-- {site.name}-preview -->")), None)
        match = LEGACY_COMMIT.search(legacy["body"]) if legacy else None
        if match:
            commit = api(repository, f"commits/{match[1]}")
            previous[site.name] = PublishedPreviews(
                commit["sha"] if ": https://commit-" in legacy["body"] else None, commit["sha"],
            )
    return previous


def last_deployments(repository: str, site: Site, branch: str, label: str, pr_number: int) -> PublishedPreviews:
    query = urlencode({"environment": f"preview-{site.name}-{label}", "per_page": 100})
    deployments = pages(repository, f"deployments?{query}")
    deployments = sorted(deployments, key=lambda deployment: deployment["id"], reverse=True)
    branch_sha = None
    pr_sha = None
    for deployment in deployments:
        if deployment["payload"].get("branch") != branch:
            continue
        publishes_pr = pr_number in deployment["payload"].get("prs", [])
        if branch_sha is not None and (pr_sha is not None or not publishes_pr):
            continue
        statuses = api(repository, f"deployments/{deployment['id']}/statuses?per_page=1")
        if statuses and statuses[0]["state"] == "success":
            branch_sha = branch_sha or deployment["sha"]
            if publishes_pr:
                pr_sha = pr_sha or deployment["sha"]
        if branch_sha is not None and pr_sha is not None:
            break
    return PublishedPreviews(branch_sha, pr_sha)


def branch_label(branch: str) -> str:
    result = subprocess.run(
        ["bash", "-euo", "pipefail", "-c", 'source dev/publish-site; site_name "$1"', "--", f"branch-{branch}"],
        check=True, capture_output=True, text=True, timeout=30,
    )
    return result.stdout.strip()


def markdown_label(value: str) -> str:
    return "".join(f"&#{ord(character)};" if character in "[]|`\\@" else html.escape(character) for character in value)


def api(repository: str, endpoint: str, method: str = "GET", payload: dict | None = None) -> dict | list | None:
    command = ["gh", "api", "--method", method, f"repos/{repository}/{endpoint}"]
    if payload is not None:
        command.extend(["--input", "-"])
    result = subprocess.run(command, input=json.dumps(payload) if payload is not None else None,
                            check=True, capture_output=True, text=True, timeout=60)
    return json.loads(result.stdout) if result.stdout.strip() else None


def pages(repository: str, endpoint: str, field: str | None = None) -> list[dict]:
    result = subprocess.run(["gh", "api", "--paginate", "--slurp", f"repos/{repository}/{endpoint}"],
                            check=True, capture_output=True, text=True, timeout=120)
    return [item for page in json.loads(result.stdout) for item in (page[field] if field else page)]
