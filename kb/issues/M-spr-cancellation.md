# Honour cancellation inside an SPR round

`optimize/run_loop.rs::spr_refinement` checks the cancellation token before each round. In `partition/marginal/sparse/rounds.rs`, `Refined::round` passes it only to the batch application path. Neither candidate generation nor selection sees the token. `Refined::applied` first polls via the marginal pass after all edits. A round with no candidates can finish its entire search without polling. Paths are under `packages/treetime/src`.

The [500-tip run](../reports/2026-12-29-spr-review.md#search-cost) spent 22.3 s in one empty search. Cancellation requested near its start would have to wait through almost all of it. This affects cooperative cancellation. A shell timeout can still terminate the process.

Pass the token through the candidate loop and check it before each prune and batch edit. Check periodically during a single large neighbourhood and long selection scans. On cancellation drop the trial and propagate the cancellation error.

Use a counting cancellation token in a no-candidate round and a multiple-move batch. Verify prompt return, the unchanged original graph, lengths and score, and no retry on cancellation. Check that polling has negligible cost on the single-thread benchmark.
