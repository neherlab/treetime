# A cancel in the bracket search loses its error type

A cancel that arrives while Brent's method of the bracket search evaluates the cost, for example during a gamma shape search, reaches the caller as plain text. `OperationError::classify()` then reports the cancel as an inference failure instead of `OperationError::Cancelled`.

## Cause

- The cost of the shape search runs the backward passes with the cancel token, which return `CancelledError` after a cancel (`fn mixture_log_lh()` in `packages/treetime/src/partition/marginal/reconstruction.rs`)
- Inside Brent's method, `BracketCost::cost` formats the cost error to text (`Error::msg(format!("{e:#}"))`, [packages/treetime/src/gtr/expanding_bracket.rs#L274](../../packages/treetime/src/gtr/expanding_bracket.rs#L274)), and `fn minimize_in_bracket()` wraps that text in a new report ([packages/treetime/src/gtr/expanding_bracket.rs#L198](../../packages/treetime/src/gtr/expanding_bracket.rs#L198)). The bracketing steps before Brent's method propagate the original report, so only a cancel during Brent's method loses the type
- `OperationError::classify()` ([packages/treetime/src/error.rs#L47-L54](../../packages/treetime/src/error.rs#L47-L54)) finds no `CancelledError` in the chain and returns `InferenceFailed`. The ancestral pipeline classifies the errors of the reconstruction this way ([packages/treetime/src/ancestral/pipeline.rs#L60](../../packages/treetime/src/ancestral/pipeline.rs#L60))

## Effect

The app back end is not affected: `TerminalEvent::from_report` also checks `cancel.is_cancelled()` and reports the job as cancelled ([packages/app-backend/src/job.rs#L202-L204](../../packages/app-backend/src/job.rs#L202-L204)). Only library callers that rely on `OperationError::classify()` get the wrong class.

## Fix direction

Keep the original `Report` of the cost function through the argmin executor and return it when the executor stops with an error, so that `CancelledError` stays in the chain. `fn search_rate()` keeps the first cost error in a cell beside the cost in the same way ([packages/treetime/src/gtr/refinement.rs#L249-L257](../../packages/treetime/src/gtr/refinement.rs#L249-L257)).

## Validation

Add a case to the shape search tests (`packages/treetime/src/gtr/__tests__/test_gamma_shape.rs`) whose cost returns `CancelledError` at an evaluation inside the bracket, and assert that the returned report holds `CancelledError`. Show that the case fails on the current code.
