# The model-document round-trip property test runs 1000 unseeded cases

`test_prop_model_document_roundtrip` ([packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs#L12](../../packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs#L12)) runs 1000 cases (`ProptestConfig::with_cases(1000)`) without a fixed seed. The project testing rules ask a property test for a fixed seed and at most about 100 runs. Without a seed, each run draws other models, so a failure seen once may not repeat. A gate run once failed in this test in the gamma quantile solver, which has since been removed with gamma rate variation ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)); three runs of the test file alone did not reproduce it.

## Fix direction

Give the property test a fixed seed and at most about 100 cases.

## Validation

- The property test runs with a fixed seed and gives the same result in every run
