import json
import subprocess
import unittest
from dataclasses import dataclass, field
from itertools import permutations
from unittest.mock import patch

from dev.preview.comment import (
    MARKER, SITES, State, PublishedPreviews, branch_label, current_run, pipeline_state, record,
    refresh, render_section, select_run, targets,
)


class CommentTests(unittest.TestCase):
    """Preview comment contract: dev/preview/README.md."""

    def test_pr_link_precedes_branch_and_commit_links(self) -> None:
        github = Github(finished=True)
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
        body = github.comments[0]["body"]
        self.assertLess(body.index("- [pr-123.previews."), body.index("- [branch-feat-branch.previews."))
        self.assertLess(body.index("- [branch-feat-branch.previews."), body.index("- [commit-abcd123.previews."))

    def test_new_pr_url_stays_pending_until_it_is_published(self) -> None:
        github = Github(pr_deployed=False)
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
        body = github.comments[0]["body"]
        self.assertIn("- `pr-123.previews.treetime.neherlab.org` (soon)", body)
        self.assertIn("- [branch-feat-branch.previews.treetime.neherlab.org]", body)
        self.assertIn("- `pr-123.docs.previews.treetime.neherlab.org/dev` (soon)", body)

    def test_other_pr_deployment_preserves_this_pr_url(self) -> None:
        github = Github(finished=True, pr_deployed=False, old_pr_commit="9876abc")
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
        body = github.comments[0]["body"]
        self.assertIn("- [pr-123.previews.treetime.neherlab.org](https://pr-123.previews.treetime.neherlab.org) (**outdated**)", body)
        self.assertIn("- [branch-feat-branch.previews.treetime.neherlab.org](https://branch-feat-branch.previews.treetime.neherlab.org)\n", body)
        self.assertEqual(2, body.count("(**outdated**)"))

    def test_first_build_shows_expected_urls_without_links(self) -> None:
        actual = render_section("example/repo", 123, SITES["web"], "feat/branch", "branch-feat-branch",
                                "abcd123", run(), State.BUILDING, PublishedPreviews())
        expected = """### 🌐 Web

[abcd123](https://github.com/example/repo/commit/abcd123) | [feat/branch](https://github.com/example/repo/tree/feat%2Fbranch) | [Build 10](https://github.com/example/repo/actions/runs/10/attempts/1) | ⏳ **building**

- `pr-123.previews.treetime.neherlab.org` (soon)
- `branch-feat-branch.previews.treetime.neherlab.org` (soon)
- `commit-abcd123.previews.treetime.neherlab.org` (soon)"""
        self.assertEqual(expected, actual)

    def test_config_command_supplies_deployment_settings(self) -> None:
        result = subprocess.run(["python3", "dev/preview-comment", "config", "--site", "docs"],
                                check=True, capture_output=True, text=True, timeout=30)
        expected = """title=📚 Docs
previews-folder=docs.previews.treetime.neherlab.org
production-folder=docs.treetime.neherlab.org
prefix=dev
"""
        self.assertEqual(expected, result.stdout)
        self.assertEqual("", result.stderr)

    def test_failed_docs_keep_previous_commit_links(self) -> None:
        actual = render_section("example/repo", 123, SITES["docs"], "feat/branch", "branch-feat-branch",
                                "abcd123", run(), State.FAILED, PublishedPreviews("9876abc"))
        expected = """### 📚 Docs

[abcd123](https://github.com/example/repo/commit/abcd123) | [feat/branch](https://github.com/example/repo/tree/feat%2Fbranch) | [Build 10](https://github.com/example/repo/actions/runs/10/attempts/1) | ❌ **failed**

- `pr-123.docs.previews.treetime.neherlab.org/dev` (soon)
- [branch-feat-branch.docs.previews.treetime.neherlab.org/dev](https://branch-feat-branch.docs.previews.treetime.neherlab.org/dev) (**outdated**)
- [commit-9876abc.docs.previews.treetime.neherlab.org/dev](https://commit-9876abc.docs.previews.treetime.neherlab.org/dev) (**outdated**)"""
        self.assertEqual(expected, actual)

    def test_success_removes_outdated_labels(self) -> None:
        actual = render_section("example/repo", 123, SITES["web"], "feat/branch", "branch-feat-branch",
                                "abcd123", run(), State.SUCCESS, PublishedPreviews("abcd123", "abcd123"))
        self.assertIn("✅ **success**", actual)
        self.assertIn("[commit-abcd123.previews", actual)
        self.assertNotIn("outdated", actual)
        self.assertNotIn("soon", actual)

    def test_cancelled_rerun_keeps_current_urls(self) -> None:
        actual = render_section("example/repo", 123, SITES["web"], "feat/branch", "branch-feat-branch",
                                "abcd123", run(), State.CANCELLED, PublishedPreviews("abcd123"))
        self.assertIn("⏹️ **cancelled**", actual)
        self.assertIn("[commit-abcd123.previews", actual)
        self.assertNotIn("outdated", actual)

    def test_pipeline_states_ignore_production_and_status_jobs(self) -> None:
        cases = (
            (None, None, "in_progress", None, State.BUILDING),
            ("success", "success", "in_progress", None, State.SUCCESS),
            ("failure", "skipped", "completed", "failure", State.FAILED),
            ("success", "failure", "completed", "failure", State.FAILED),
            ("success", "timed_out", "completed", "failure", State.FAILED),
            ("cancelled", "skipped", "completed", "cancelled", State.CANCELLED),
            ("success", "skipped", "completed", "success", State.SKIPPED),
            ("success", None, "completed", "cancelled", State.CANCELLED),
        )
        for build, preview, status, conclusion, expected in cases:
            with self.subTest(build=build, preview=preview, status=status, conclusion=conclusion):
                jobs = [job("Build the web app", build), job("Deploy the web app / Previews", preview),
                        job("Deploy the web app / Production", "failure"), job("Preview final status", None)]
                actual = pipeline_state(run(status=status, conclusion=conclusion), jobs, "Build the web app")
                self.assertEqual(expected, actual)

    def test_old_run_and_old_attempt_cannot_replace_latest(self) -> None:
        runs = [run(number=2, attempt=1), run(number=1, attempt=7), run(number=2, attempt=2)]
        self.assertEqual(run(number=2, attempt=2), select_run(runs, "abcd123"))

    def test_run_selection_preserves_latest_for_every_arrival_order(self) -> None:
        runs = [run(number=2, attempt=1), run(number=1, attempt=7), run(number=2, attempt=2)]
        for order in permutations(runs):
            with self.subTest(order=order):
                self.assertEqual(run(number=2, attempt=2), select_run(list(order), "abcd123"))

    def test_partial_rerun_uses_latest_execution_of_each_job(self) -> None:
        jobs = [job("Build the web app", "success"),
                {"id": 2, "name": "Deploy the web app / Previews", "conclusion": "failure"},
                {"id": 3, "name": "Deploy the web app / Previews", "conclusion": "success"}]
        self.assertEqual(State.SUCCESS, pipeline_state(run(attempt=2), jobs, "Build the web app"))

    def test_preview_plan_failure_is_not_skipped(self) -> None:
        jobs = [job("Build the web app", "success"), job("Deploy the web app / Plan", "failure"),
                job("Deploy the web app / Previews", "skipped")]
        self.assertEqual(State.FAILED, pipeline_state(run(), jobs, "Build the web app"))

    def test_failed_rerun_marks_current_urls_outdated(self) -> None:
        actual = render_section("example/repo", 123, SITES["web"], "feat/branch", "branch-feat-branch",
                                "abcd123", run(), State.FAILED, PublishedPreviews("abcd123"))
        self.assertIn("[commit-abcd123.previews", actual)
        self.assertEqual(2, actual.count("(**outdated**)"))

    def test_new_pr_head_takes_priority_over_old_rerun(self) -> None:
        old = run(number=9, commit="9876abc")
        new = run(number=8)
        self.assertEqual(new, select_run([old, new], "abcd123"))

    def test_branch_names_use_publisher_naming(self) -> None:
        self.assertEqual("branch-feat-branch", branch_label("feat/branch"))
        self.assertEqual("branch-feat-branch", branch_label("FEAT_Branch"))

    def test_refresh_preserves_both_sections_and_is_idempotent(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
            refresh("example/repo", 123)
        self.assertEqual(1, len(github.comments))
        self.assertEqual(["POST"], github.writes)
        self.assertIn("### 🌐 Web", github.comments[0]["body"])
        self.assertIn("### 📚 Docs", github.comments[0]["body"])
        self.assertIn("\n\n---\n\n", github.comments[0]["body"])

    def test_delayed_refresh_reads_latest_jobs(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
            github.finished = True
            refresh("example/repo", 123)
            refresh("example/repo", 123)
        self.assertEqual(["POST", "PATCH"], github.writes)
        self.assertIn("✅ **success**", github.comments[0]["body"])
        self.assertNotIn("building", github.comments[0]["body"])

    def test_web_success_does_not_overwrite_docs_failure(self) -> None:
        github = Github(finished=True, docs_failed=True)
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
            refresh("example/repo", 123)
        web, docs = github.comments[0]["body"].split("\n\n---\n\n")
        self.assertIn("✅ **success**", web)
        self.assertNotIn("outdated", web)
        self.assertIn("❌ **failed**", docs)
        self.assertEqual(3, docs.count("(**outdated**)"))
        self.assertEqual(["POST"], github.writes)

    def test_head_change_during_refresh_prevents_stale_write(self) -> None:
        github = Github(advance_head=True)
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
        self.assertEqual([], github.writes)

    def test_legacy_comments_are_replaced_after_shared_comment_exists(self) -> None:
        github = Github(comments=[comment(1, "<!-- web-preview -->\nold web"),
                                  comment(2, "<!-- docs-preview -->\nold docs"),
                                  comment(3, "a user comment", "person")])
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
        self.assertEqual(["PATCH", "DELETE"], github.writes)
        self.assertEqual(2, len(github.comments))
        self.assertEqual("person", github.comments[1]["user"]["login"])
        self.assertTrue(github.comments[0]["body"].startswith(MARKER))
        self.assertEqual(1, github.comments[0]["id"])

    def test_existing_deployment_links_survive_comment_consolidation(self) -> None:
        github = Github(has_deployment=False, comments=[
            comment(1, "<!-- web-preview -->\nWeb app preview: https://pr-123.previews.example.org\n\n"
                    "Commit 9876abc: https://commit-9876abc.previews.example.org ([build](https://github.com/example/repo/actions/runs/9))")])
        with patch("subprocess.run", side_effect=github.execute):
            refresh("example/repo", 123)
            refresh("example/repo", 123)
        self.assertEqual(1, len(github.comments))
        self.assertIn("[commit-9876abc.previews.treetime.neherlab.org]", github.comments[0]["body"])
        self.assertIn("(**outdated**)", github.comments[0]["body"])
        self.assertEqual(["PATCH"], github.writes)

    def test_current_run_rejects_old_attempt_before_upload(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            self.assertTrue(current_run("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 1))
            self.assertFalse(current_run("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 0))
            self.assertFalse(current_run("example/repo", SITES["web"], "feat/branch", "abcd123", 9, 1))

    def test_targets_resolve_open_same_repository_pr(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            self.assertEqual([123], targets("example/repo", "feat/branch", 123))

    def test_closed_and_fork_prs_are_unchanged(self) -> None:
        for state, repository in (("closed", "example/repo"), ("open", "fork/repo")):
            with self.subTest(state=state, repository=repository):
                github = Github(pr_state=state, head_repository=repository)
                with patch("subprocess.run", side_effect=github.execute):
                    refresh("example/repo", 123)
                self.assertEqual([], github.writes)

    def test_record_has_no_checks_or_merge_and_keeps_its_run_identity(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            record("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 2, [123])
        self.assertEqual({"ref": "abcd123", "environment": "preview-web-branch-feat-branch",
                          "auto_merge": False, "required_contexts": [], "transient_environment": True,
                          "production_environment": False,
                          "payload": {"branch": "feat/branch", "run_id": 10, "attempt": 2, "prs": [123]}}, github.payloads[0])
        self.assertEqual("success", github.payloads[1]["state"])

    def test_record_retry_reuses_published_deployment(self) -> None:
        github = Github()
        with patch("subprocess.run", side_effect=github.execute):
            record("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 2, [123])
            record("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 2, [123])
        self.assertEqual(["POST", "POST"], github.writes)

    def test_record_recovers_after_creation_before_success(self) -> None:
        github = Github(recorded_deployment={"id": 21, "sha": "abcd123",
                        "payload": {"branch": "feat/branch", "run_id": 10, "attempt": 2, "prs": [123]}})
        with patch("subprocess.run", side_effect=github.execute):
            record("example/repo", SITES["web"], "feat/branch", "abcd123", 10, 2, [123])
        self.assertEqual(["POST"], github.writes)
        self.assertEqual("success", github.payloads[0]["state"])

    def test_api_error_preserves_original_diagnostic(self) -> None:
        error = subprocess.CalledProcessError(1, ["gh", "api"], stderr="HTTP 403: Resource not accessible")
        with patch("subprocess.run", side_effect=error):
            with self.assertRaises(subprocess.CalledProcessError) as caught:
                refresh("example/repo", 123)
        self.assertEqual("HTTP 403: Resource not accessible", caught.exception.stderr)


def run(number: int = 1, attempt: int = 1, commit: str = "abcd123", status: str = "in_progress",
        conclusion: str | None = None) -> dict:
    return {"id": 10, "run_number": number, "run_attempt": attempt, "head_sha": commit,
            "status": status, "conclusion": conclusion}


def job(name: str, conclusion: str | None) -> dict:
    return {"id": 1, "name": name, "conclusion": conclusion}


def comment(identifier: int, body: str, author: str = "github-actions[bot]") -> dict:
    return {"id": identifier, "body": body, "user": {"login": author}}


@dataclass
class Github:
    comments: list[dict] = field(default_factory=list)
    writes: list[str] = field(default_factory=list)
    payloads: list[dict] = field(default_factory=list)
    finished: bool = False
    pr_state: str = "open"
    head_repository: str = "example/repo"
    has_deployment: bool = True
    recorded_deployment: dict | None = None
    recorded_success: bool = False
    docs_failed: bool = False
    advance_head: bool = False
    pr_reads: int = 0
    pr_deployed: bool = True
    old_pr_commit: str | None = None

    def execute(self, command: list[str], **kwargs) -> subprocess.CompletedProcess:
        if command[0] == "bash":
            return subprocess.CompletedProcess(command, 0, "branch-feat-branch", "")
        endpoint = command[-1]
        method = command[command.index("--method") + 1] if "--method" in command else "GET"
        if "--input" in command:
            endpoint = command[-3]
        endpoint = endpoint.removeprefix("repos/example/repo/")
        value = self.response(endpoint, method, json.loads(kwargs["input"]) if kwargs.get("input") else None)
        return subprocess.CompletedProcess(command, 0, json.dumps(value), "")

    def response(self, endpoint: str, method: str, payload: dict | None) -> dict | list | None:
        if method != "GET":
            self.writes.append(method)
            self.payloads.append(payload)
        if endpoint == "pulls/123":
            self.pr_reads += 1
            head = "fffffff" if self.advance_head and self.pr_reads > 1 else "abcd123"
            return {"number": 123, "state": self.pr_state, "head": {"ref": "feat/branch", "sha": head,
                    "repo": {"full_name": self.head_repository}}}
        if endpoint.startswith("actions/workflows/"):
            value = run(status="completed" if self.finished else "in_progress")
            return [{"workflow_runs": [{**value, "id": 11 if "/docs.yml/" in endpoint else 10}]}]
        if endpoint.startswith("actions/runs/"):
            if self.docs_failed and "/11/" in endpoint:
                return [{"jobs": [job("Build the docs site", "success"),
                                   job("Deploy the docs site / Previews", "failure")]}]
            return [{"jobs": [job("Build the web app", "success"), job("Build the docs site", "success"),
                               job("Deploy the site / Previews", "success" if self.finished else None)]}]
        if endpoint.startswith("deployments?"):
            if self.recorded_deployment is not None:
                return [[self.recorded_deployment]]
            values = [{"id": 20, "sha": "abcd123" if self.finished else "9876abc",
                       "payload": {"branch": "feat/branch", "prs": [123] if self.pr_deployed else []}}]
            if self.old_pr_commit is not None:
                values.append({"id": 19, "sha": self.old_pr_commit,
                               "payload": {"branch": "feat/branch", "prs": [123]}})
            return [values] if self.has_deployment else [[]]
        if endpoint.startswith("commits/"):
            return {"sha": "9876abc"}
        if endpoint.startswith(("deployments/20/statuses", "deployments/19/statuses")):
            return [{"state": "success"}]
        if endpoint.startswith("deployments/21/statuses"):
            if method == "POST":
                self.recorded_success = True
            return [{"state": "success"}] if self.recorded_success else []
        if endpoint.startswith("issues/123/comments?"):
            return [self.comments.copy()]
        if endpoint == "issues/123/comments":
            value = comment(100, payload["body"])
            self.comments.append(value)
            return value
        if endpoint.startswith("issues/comments/"):
            identifier = int(endpoint.rsplit("/", 1)[1])
            if method == "DELETE":
                self.comments = [value for value in self.comments if value["id"] != identifier]
            else:
                self.comments = [comment(identifier, payload["body"]) if value["id"] == identifier else value
                                 for value in self.comments]
            return None
        if endpoint == "deployments":
            self.recorded_deployment = {"id": 21, "sha": payload["ref"], "payload": payload["payload"]}
            return self.recorded_deployment
        raise AssertionError(f"Unexpected request: {method} {endpoint}")
