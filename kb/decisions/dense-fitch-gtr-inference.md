# Dense initial GTR inference uses Fitch parsimony counts

## Change

Dense `--model=infer` infers initial GTR parameters from Fitch parsimony substitution counts (`get_mutation_counts_fitch()`) instead of marginal posterior fractional counts. Both dense and sparse partitions use the same Fitch-based inference path for initial GTR estimation.

## v0 behavior

v0's `TreeAnc.infer_gtr(marginal=True)` infers GTR from branch joint distributions computed during marginal ancestral reconstruction. This requires a full marginal pass before GTR inference can run, creating a chicken-and-egg problem: partitions need a GTR to compute transition probabilities, but GTR inference needs populated partitions.

v0 works around this by initializing with a JC69 placeholder, running marginal reconstruction, inferring GTR from the (JC69-biased) profiles, then rerunning marginal with the inferred GTR. The second marginal pass uses the fitted model, but its parameters still depend on the first pass.

## v1 behavior

v1 runs Fitch parsimony compression (which does not require a GTR model) to produce integer substitution counts, then infers GTR from those counts. The inferred GTR is available before any marginal pass, eliminating the placeholder and double-pass workaround.

`build_marginal_partitions()` prepares the Fitch data, calls `fit_models()` and then seeds each marginal reconstruction with its fitted model ([packages/treetime/src/partition/create.rs#L53-L70](../../packages/treetime/src/partition/create.rs#L53-L70)).

## Measured deviations

Dense marginal-posterior GTR and Fitch parsimony GTR produce different parameters on real datasets (measured via `packages/treetime/src/gtr/infer_gtr/__tests__/test_contract_dense_sparse_real.rs`):

| Dataset          | pi cosine   | W rel Frobenius | mu rel diff |
| ---------------- | ----------- | --------------- | ----------- |
| flu/h3n2/20      | 0.999998594 | 0.0173          | 0.0040      |
| ebola/20         | 0.999999994 | 0.0180          | 0.0236      |
| rsv/a/20         | 0.999991113 | 0.0070          | 0.0229      |
| dengue/20        | 0.999786491 | 0.0080          | 0.0413      |
| tb/20            | 0.999970946 | 0.0109          | 0.0247      |
| lassa/L/50       | 0.998686724 | 0.1015          | 0.0196      |
| mpox/clade-ii/20 | 0.999999989 | 0.0858          | 0.1126      |

Equilibrium frequencies (pi) are nearly identical (cosine > 0.997). Exchangeability matrix (W) differs up to ~10% relative Frobenius on datasets with high ambiguity (lassa, mpox). Rate (mu) differs up to ~11% on mpox (long genome, few mutations).

## Rationale

- Fitch counts are GTR-independent, eliminating the circular dependency
- Dense and sparse initial GTR use the same counts, removing a source of discrepancy between the two modes
- The initial fit needs no preliminary marginal pass
- Later model updates use marginal transition counts (`packages/treetime/src/optimize/partition_models.rs#L50-L66`)
