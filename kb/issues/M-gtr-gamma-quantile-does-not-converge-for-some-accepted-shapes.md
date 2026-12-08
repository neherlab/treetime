# The gamma quantile does not converge for some shapes that GammaRates accepts

`GammaRates::new()` ([packages/treetime/src/gtr/gamma.rs#L33](../../packages/treetime/src/gtr/gamma.rs#L33)) accepts every shape between `GAMMA_SHAPE_MIN` and `GAMMA_SHAPE_MAX`, and computes the category bounds with `fn scaled_quantile()` ([gamma.rs#L81](../../packages/treetime/src/gtr/gamma.rs#L81)). One run of the gate failed in `packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs` with the error "Gamma quantile of probability ... for shape ... did not converge" ([gamma.rs#L102](../../packages/treetime/src/gtr/gamma.rs#L102)). So some shape inside the accepted range makes the quantile solver fail, and a run whose gamma shape step or model document reaches that shape stops with an error.

The failure did not repeat in 3 runs of the test file alone, because the property test is not seeded: it draws other shapes in each run.

The test also breaks the project testing rules: it runs 1000 cases (`ProptestConfig::with_cases(1000)`) without a fixed seed, while a property test takes a fixed seed and at most about 100 runs.

> [!IMPORTANT]
> **Investigation required.** Find the shape and the probability that fail: run the quantile over a dense grid of shapes in the accepted range and of the category bound probabilities, and record the values where the solver stops without convergence.

## Fix direction

Make the quantile converge for every accepted shape (or narrow the accepted range to the shapes where it converges, with the reason), add the failing shape as a case of the existing gamma tests, and give the property test a fixed seed and at most about 100 cases.

## Validation

- The quantile converges for every shape and bound probability of the grid of the investigation
- The property test runs with a fixed seed and gives the same result in every run
