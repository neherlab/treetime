# Preview comments

The Web app and Docs workflows maintain one preview comment per open pull request from this repository. Each section shows its commit, branch, build, preview state, and the PR, branch, and commit URLs, in that order. Fork pull requests receive no comment or deployment credentials. See [dev/preview/example.md](example.md) for a rendered example.

## Updates

`preview-comment.yml` finds the pull requests and runs one writer per pull request. All writers use the concurrency group `preview-comment-pr-<number>`, with cancellation disabled and `queue: max`. This lock covers comment lookup, current-state reads, rendering, creation or replacement, and duplicate cleanup. Builds and deployments use separate jobs and locks.

Every writer reads both workflows from the GitHub Actions API. It selects the latest run for the current PR head and the latest execution of each build and preview job. If that head has no run yet, it shows the latest run on the branch. A delayed writer reads current records instead of applying an old event payload. Production and comment jobs do not control preview status.

The workflows refresh the comment at build start, after preview deployment, and at pipeline completion, including failure and cancellation. A successful preview can therefore appear while production deployment is still running.

| Preview state    | Source                                                                 |
| ---------------- | ---------------------------------------------------------------------- |
| ⏳ **building**  | Build or preview deployment is pending or running                      |
| ✅ **success**   | Preview deployment succeeded and has a published deployment record     |
| ❌ **failed**    | Build or preview deployment failed or timed out                        |
| ⏹️ **cancelled** | Build or preview deployment was cancelled                              |
| ⏭️ **skipped**   | Preview deployment was skipped without a build failure or cancellation |

## Deployment records and URLs

`dev/preview/comment.py` owns the Web and Docs host names, URL prefixes, and job names. The deployment workflow reads these settings with `python3 dev/preview-comment config --site web` or `--site docs`.

After upload and cache invalidation, the preview deployment job records the commit, branch, run, attempt, and published PR numbers through the GitHub Deployments API. Recording finishes under the existing per-site deployment lock. Records use the environment `preview-<site>-<branch deployment label>` and require no check or test. Only the current build can publish branch and PR previews; older runs and attempts cannot replace newer builds.

The comment uses the last published branch and commit URLs. While building or failed, or when their commit differs from the current PR head, both links show **outdated**. A cancelled or skipped rerun preserves current URLs when that commit is already deployed. Before the first deployment, expected URLs appear in code ticks with (soon). During consolidation, published commit URLs from existing bot comments are retained in hidden comment metadata until a deployment record supplies the current value.

The PR URL uses the same outdated label after publication. Until a deployment record includes that PR number, its URL appears in code ticks with (soon), even when the branch and commit URLs are already published. PR and branch publications are read separately: a deployment for another PR on the branch preserves this PR's published URL and its own outdated state.

The shared comment starts with `<!-- treetime-previews -->`. The writer reuses an existing shared comment, or the oldest Web or Docs bot comment, and creates a comment only when none exists. It writes the combined content before deleting duplicate bot comments. User comments remain unchanged. Repeating a refresh with unchanged state makes no comment write.

## Recovery

A forced cancellation, GitHub outage, or full concurrency queue can prevent a status job from running. The next refresh reads both pipelines and repairs the comment from Actions and deployment records. To refresh without rebuilding or deploying:

```bash
gh workflow run preview-refresh.yml --ref rust -f pr=123
```

Replace `123` with the pull request number. This workflow does not use `workflow_run` or scheduled triggers: those require a workflow on the default branch, which holds TreeTime 0.x.

## Tests

```bash
./dev/docker/run just test-preview-comments
./dev/docker/run just lint-workflows
```

Tests use in-memory GitHub API responses. They do not create comments, deployments, or notifications.
