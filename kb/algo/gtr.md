# GTR Substitution Models

## Substitution Models

All models are continuous-time Markov chains on the nucleotide (or amino acid) alphabet. Each defines a rate matrix Q such that the transition probability matrix over branch length t is P(t) = exp(Qt). Models are normalized so that the expected rate of change at equilibrium equals 1: `beta = 1 / (-sum_i pi_i * Q_ii)`, and Q is scaled by beta so that branch length directly represents expected substitutions per site.

### Conventions

v1 uses the column convention throughout. The probability $p_i$ of state $i$ at one site evolves as

$$\frac{dp_i}{dt} = \sum_j Q_{ij} p_j$$

where $Q_{ij}$ is the rate from state $j$ to state $i$. Probability conservation requires every column to sum to zero, $\sum_i Q_{ij} = 0$, so the diagonal is $Q_{jj} = -\sum_{i \neq j} Q_{ij}$. The solution is $p(t) = e^{\mathbf{Q}t} p(0)$, so $P_{ij}(t) = \left(e^{\mathbf{Q}t}\right)_{ij}$ is the probability of state $i$ after time $t$ given state $j$ at the start. Each column of $P(t)$ sums to 1.

Time-reversible models satisfy detailed balance $Q_{ij}\pi_j = Q_{ji}\pi_i$: in equilibrium the flux from $j$ to $i$ equals the flux from $i$ to $j$. v1 enforces it by construction with a symmetric exchangeability matrix $W$:

$$Q_{ij} = \pi_i W_{ij} \quad (i \neq j)$$

The average rate is $-\sum_i \pi_i Q_{ii} = \sum_{ij} \pi_i W_{ij} \pi_j$. The constructor `GTR::new()` [`packages/treetime/src/gtr/gtr.rs#L33-L70`](../../packages/treetime/src/gtr/gtr.rs#L33-L70) symmetrizes $W$, zeroes its diagonal, normalizes $\pi$, divides $W$ by the average rate (`avg_transition()` [`packages/treetime/src/gtr/gtr.rs#L206-L208`](../../packages/treetime/src/gtr/gtr.rs#L206-L208)), and sets the scalar rate `mu` according to the rate scale below. The stored $W$ therefore has average rate 1, and `mu` carries the overall scale: $P(t) = e^{\mu \mathbf{Q} t}$.

The builder argument `mu` is a `Mu` ([`packages/treetime/src/gtr/gtr.rs`](../../packages/treetime/src/gtr/gtr.rs)) that carries its unit, so the unit cannot differ from the value. With `Mu::FromMatrix(mu)`, `mu` multiplies the given $W$, so the model keeps the absolute rates of $W$; custom, inferred, and mugration models use it, as v0 `GTR.custom()` and `GTR.infer()` do through `assign_rates()`, and the inferred rate of `infer_gtr_from_counts()` is a `Mu::FromMatrix` at its producer. The named models (JC69, K80, F81, HKY85, T92, TN93, JTT92) use `Mu::Normalized(mu)`: `mu` is the average substitution rate of the finished model. Unless the user gives `mu`, the builders use the unit rate 1 (`const UNIT_RATE`, [`packages/treetime/src/gtr/get_gtr.rs#L20`](../../packages/treetime/src/gtr/get_gtr.rs#L20)), so branch lengths are expected substitutions per site; `ancestral` and `homoplasy` estimate a `mu` that is not given (see [Rate estimation in ancestral and homoplasy](#rate-estimation-in-ancestral-and-homoplasy)). v0 does the same in two steps: the model constructor folds the scale of $W$ into `mu`, and `GTR.standard()` then sets `mu` to the requested rate [`packages/legacy/treetime/treetime/gtr.py#L460`](../../packages/legacy/treetime/treetime/gtr.py#L460). The stored rate is one `f64` in the unit of the finished model.

A run names its sequence model with one `enum GtrModel` value ([`packages/treetime/src/gtr/get_gtr.rs`](../../packages/treetime/src/gtr/get_gtr.rs)): `Infer`, or a named model with its parameter struct (`JC69Params`, `K80Params`, `F81Params`, `HKY85Params`, `T92Params`, `TN93Params`, `Jtt92Params`), or `Given`, a model that `ancestral --model-file` reads from a model document. The `mu` field of each struct is an `Option<f64>`, `None` when the user did not give it, and `GtrModel::given_mu()` ([`packages/treetime/src/gtr/get_gtr.rs#L282`](../../packages/treetime/src/gtr/get_gtr.rs#L282)) returns it (`None` for `Infer`, the rate of the model for `Given`). The command layer builds it from `--model` and `--model-params` with `fn parse_model_params()` ([`packages/app-commands/src/commands/shared/model.rs`](../../packages/app-commands/src/commands/shared/model.rs)). It accepts the keys of the v0 model constructors, as v0 `create_gtr()` does [`packages/legacy/treetime/treetime/wrappers.py#L36-L79`](../../packages/legacy/treetime/treetime/wrappers.py#L36-L79): `mu` for every named model, `kappa` for K80, HKY85 and T92, `kappa1` and `kappa2` for TN93, `pi` (also `pis`, `Pi`, `Pis`) for F81, HKY85 and TN93, and `pi_GC` for T92. Where v0 skips a malformed item and passes an unknown key on to the constructor, which ignores it, v1 rejects a malformed or repeated item, an unknown key, a frequency list whose length differs from the number of states of the alphabet, and a value outside its domain (a negative rate, a non-positive frequency, `pi_GC` outside (0, 1)). The partition builders call `GtrModel::build()` with the alphabet of the partition, which replaces the alphabet field of the parameter struct; `Infer` has no parameters and is fitted from the Fitch counts instead, and `Given` keeps its model.

Consumers of $P(t)$:

- `GTR::propagate_profile()` computes `profile * P(t)`, the likelihood of each ancestral state given descendant likelihoods (rows of `profile` are sites)
- `GTR::evolve()` computes `profile * P(t)^T`, the distribution of descendant states given a distribution of ancestral states

Both are at [`packages/treetime/src/gtr/gtr.rs#L125-L153`](../../packages/treetime/src/gtr/gtr.rs#L125-L153). They choose the computation by the shape of the profile. A profile with fewer rows than states, such as the one-row profile of a discrete trait, is multiplied with the eigenvectors, scaled column by column with $e^{\mu \lambda_k t}$, and multiplied back (`fn in_eigenbasis()`, [`packages/treetime/src/gtr/gtr.rs#L229-L243`](../../packages/treetime/src/gtr/gtr.rs#L229-L243)), which costs O(k^2) per row. A one-row profile goes through vector-matrix products (BLAS `dgemv`), because OpenBLAS `dgemm` first copies ("packs") both operands into work buffers, and for one row this copy took about a third of the CPU time of mugration. A profile with more rows, such as a nucleotide alignment, is multiplied with $P(t)$ from `expQt()`, which costs O(k^3) per branch and then O(k^2) per row. The eigenbasis path clamps negative round-off of the result instead of the matrix, so the two paths agree to rounding. One helper, `rate_eigvals_at()` [`packages/treetime/src/gtr/gtr.rs#L159-L161`](../../packages/treetime/src/gtr/gtr.rs#L159-L161), forms the exponents $\mu r t \lambda_k$ for `expQt()`, `expQt_with_rate()`, `evolve()`, `propagate_profile()`, and `rate_eigvals()`; every caller passes the rate factor $r = 1$, because the sites of one partition share one rate ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)).

The model state is private and read through accessors. `GTR::new()` rejects a non-finite or negative `mu`, both as given and after the rate scale resolves it (`Mu::FromMatrix` multiplies it by the average rate, which can overflow), a `pi` with a zero, negative, or non-finite entry or a non-finite sum (the symmetric eigendecomposition divides by $\sqrt{\pi_i}$), a `W` with a negative or non-finite entry, and a zero average rate. `set_mu()` is the only update; it validates `mu` like the constructor and keeps the eigendecomposition, because the stored eigenvalues belong to the normalized $W$ and `mu` scales them only in the exponent.

v0 uses the same convention. Phylogenetics textbooks usually use the transpose (row convention, $Q_{ij}$ is the rate from $i$ to $j$, rows sum to zero). Formulas taken from such sources must be transposed before they are compared with v1 code.

The models form a nested hierarchy where simpler models are special cases of more complex ones:

```
JC69 (0 free params)
  |-- K80 (1: add kappa)
  |     |-- HKY85 (4: add unequal pi)
  |           |-- TN93 (5: split kappa into kappa_1, kappa_2)
  |                 |-- GTR (8: all 6 exchangeabilities free)
  |-- F81 (3: add unequal pi)
        |-- HKY85 (4: add kappa)
```

All models listed below are implemented in [`packages/treetime/src/gtr/get_gtr.rs`](../../packages/treetime/src/gtr/get_gtr.rs).

### JC69 (<a id="cite-1"></a>[Jukes and Cantor 1969](https://doi.org/10.1016/B978-1-4832-3211-9.50009-7) [[1](#ref-1)])

Simplest model: equal equilibrium frequencies and equal substitution rates. Zero free parameters after normalization. For an alphabet of $n$ states, $\pi_i = 1/n$ and the normalized rates are $Q_{ij} = 1/(n-1)$ for $i \neq j$ and $Q_{ii} = -1$. The eigenvalues are $0$ (once, with eigenvector $\pi$) and $-n/(n-1)$ ($n-1$ times, degenerate). The transition probability has the closed form

$$P_{ij}(t) = \frac{1 - e^{-nt/(n-1)}}{n} + e^{-nt/(n-1)}\,\delta_{ij}$$

For nucleotides ($n = 4$): `P_ii(t) = 1/4 + 3/4 * exp(-4t/3)`, `P_ij(t) = 1/4 - 1/4 * exp(-4t/3)`, eigenvalues {0, -4/3, -4/3, -4/3}.

The closed form would allow propagating a profile with $n$ numbers per site instead of a matrix-vector product. v1 does not use it: `jc69()` (`#jc69`) at [`packages/treetime/src/gtr/get_gtr.rs#L448-L459`](../../packages/treetime/src/gtr/get_gtr.rs#L448-L459) builds a generic `GTR` over the canonical states of the alphabet, and propagation goes through the numerical eigendecomposition like every other model. JC69 has no model-specific code: the single decay rate certificate below applies to it as to every model with equal exchangeabilities.

### K80 (<a id="cite-2"></a>[Kimura 1980](https://doi.org/10.1007/BF01731581) [[2](#ref-2)])

Distinguishes transitions (purine-purine A<->G, pyrimidine-pyrimidine C<->T) from transversions (purine-pyrimidine changes). One free parameter: the transition/transversion ratio kappa. Equal base frequencies. Closed-form P(t) with two exponential terms.

`k80()` (`#k80`) at [`packages/treetime/src/gtr/get_gtr.rs#L470-L481`](../../packages/treetime/src/gtr/get_gtr.rs#L470-L481).

### F81 (<a id="cite-3"></a>[Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[3](#ref-3)])

Unequal equilibrium frequencies, equal exchangeabilities. Generalizes JC69 by allowing non-uniform base composition. Three free parameters (three independent frequencies; fourth constrained to sum to 1). In the column convention, `P_ij(t) = pi_i * (1 - exp(-beta*t))` for i != j, with `beta = 1 / (1 - sum_i pi_i^2)`.

`f81()` (`#f81`) at [`packages/treetime/src/gtr/get_gtr.rs#L495-L506`](../../packages/treetime/src/gtr/get_gtr.rs#L495-L506). Accepts optional `pi` parameter for non-uniform frequencies.

### HKY85 (<a id="cite-4"></a>[Hasegawa, Kishino, and Yano 1985](https://doi.org/10.1007/BF02101694) [[4](#ref-4)])

Combines K80's transition/transversion distinction with F81's unequal base frequencies. Four free parameters (kappa + three independent frequencies). Before normalization, `Q_ij = kappa * pi_i` for transitions and `pi_i` for transversions (column convention). Closed-form P(t) with three distinct exponential terms; eigenvalues involve kappa and purine/pyrimidine frequency sums (pi_R = pi_A + pi_G, pi_Y = pi_C + pi_T).

`hky85()` (`#hky85`) at [`packages/treetime/src/gtr/get_gtr.rs#L520-L538`](../../packages/treetime/src/gtr/get_gtr.rs#L520-L538). Accepts optional `pi` parameter.

### T92 (<a id="cite-9"></a>[Tamura 1992](https://doi.org/10.1093/oxfordjournals.molbev.a040059) [[9](#ref-9)])

GC-content parameterization: a simplification of HKY85 enforcing Chargaff's second parity rule (pi_A = pi_T, pi_C = pi_G). Parameterized by a single GC-content value theta = pi_G + pi_C, reducing three frequency parameters to one.

`t92()` (`#t92`) at [`packages/treetime/src/gtr/get_gtr.rs#L555-L577`](../../packages/treetime/src/gtr/get_gtr.rs#L555-L577).

### TN93 (<a id="cite-5"></a>[Tamura and Nei 1993](https://doi.org/10.1093/oxfordjournals.molbev.a040023) [[5](#ref-5)])

Distinguishes the two transition types: purine transitions (A<->G) and pyrimidine transitions (C<->T). Five free parameters. An analytical eigendecomposition exists. v1 keeps the parameters of v0 `TN93()`: the A<->G exchangeability is 1, `kappa1` is the exchangeability of the four transversions, and `kappa2` that of C<->T, so `kappa1` is not the purine transition rate of the paper.

`tn93()` (`#tn93`) at [`packages/treetime/src/gtr/get_gtr.rs#L650-L679`](../../packages/treetime/src/gtr/get_gtr.rs#L650-L679).

### JTT92 (<a id="cite-6"></a>[Jones, Taylor, and Thornton 1992](https://doi.org/10.1093/bioinformatics/8.3.275) [[6](#ref-6)])

Empirical 20x20 amino acid substitution matrix derived from SWISS-PROT protein sequence alignments. The 190 symmetric exchangeabilities come from PAML `dat/jones.dat` and the normalized equilibrium frequencies from IQ-TREE 3 `model/modelprotein.cpp`, mapped from PAML residue order `ARNDCQEGHILKMFPSTWYV` to `AaNoStop` indices by residue label. This avoids two v0 defects documented in [kb/v0-errata/jtt92-residue-order.md](../v0-errata/jtt92-residue-order.md) and [kb/v0-errata/jtt92-exchangeabilities-extra-frequency-factor.md](../v0-errata/jtt92-exchangeabilities-extra-frequency-factor.md).

`jtt92()` (`#jtt92`) at [`packages/treetime/src/gtr/get_gtr.rs#L594-L629`](../../packages/treetime/src/gtr/get_gtr.rs#L594-L629).

---

## Matrix Exponentiation

Computing P(t) = exp(Qt) for the general time-reversible model (<a id="cite-7"></a>[Felsenstein 2003](https://openlibrary.org/books/OL8127124M/Inferring_Phylogenies) [[7](#ref-7)]; <a id="cite-8"></a>[Moler and Van Loan 2003](https://doi.org/10.1137/S00361445024180) [[8](#ref-8)]) requires eigendecomposition of the rate matrix. Analytical closed-form expressions exist for the simpler models (JC69 through TN93), but v1 builds every model, presets included, through the same numerical eigendecomposition.

### Symmetrization trick

Eigenvectors of a general matrix are numerically difficult. Detailed balance reduces the problem to a symmetric matrix. With the diagonal matrix $\mathbf{D} = \mathrm{diag}(\sqrt{\pi})$ and the column convention $Q_{ij} = \pi_i W_{ij}$:

$$\tilde{\mathbf{Q}} = \mathbf{D}^{-1} \mathbf{Q} \mathbf{D}, \qquad \tilde{Q}_{ij} = \sqrt{\pi_i}\, W_{ij} \sqrt{\pi_j} \quad (i \neq j), \qquad \tilde{Q}_{ii} = Q_{ii}$$

$\tilde{\mathbf{Q}}$ is real and symmetric, so `eigh` gives real eigenvalues $\lambda_k$ and orthonormal eigenvectors $w^k$. Because $\mathbf{Q}\mathbf{D}w^k = \mathbf{D}\tilde{\mathbf{Q}}w^k = \lambda_k \mathbf{D}w^k$, the right eigenvectors of $\mathbf{Q}$ are $\mathbf{D}w^k$ and the left eigenvectors are $\mathbf{D}^{-1}w^k$. The two sets are biorthonormal, and

$$P(t) = \mathbf{D}\, \mathbf{V} \,\mathrm{diag}\!\left(e^{\mu \lambda_k t}\right) \mathbf{V}^T \mathbf{D}^{-1}$$

where the columns of $\mathbf{V}$ are the $w^k$. In the row convention used by most textbooks the same matrix is written $\Pi^{1/2} Q \Pi^{-1/2}$.

`eig_single_site()` stores the right eigenvectors in `v`, scaled to unit L1 norm, and the left eigenvectors in `v_inv`, scaled by the inverse factor so that `v * v_inv = I`. `expQt()` computes `v * diag(exp(mu * lambda * t)) * v_inv` and clamps negative round-off to 0.

The eigendecomposition is computed once per model. Per branch, $P(t)$ needs only the diagonal exponentials and the stored eigenvector matrices, O(k^3) for the product instead of a matrix exponential; `propagate_profile()` and `evolve()` avoid the product for profiles with fewer rows than states (see above).

v1: `eig_single_site()` (`#eig_single_site`) at [`packages/treetime/src/gtr/gtr.rs#L249-L271`](../../packages/treetime/src/gtr/gtr.rs#L249-L271), `expQt()` (`#expQt`) at [`packages/treetime/src/gtr/gtr.rs#L155-L157`](../../packages/treetime/src/gtr/gtr.rs#L155-L157).

One eigenvalue is always 0. Its right eigenvector is the stationary distribution $\pi$, and its left eigenvector is the all-ones vector, because every column of $\mathbf{Q}$ sums to zero. Biorthogonality then implies that every other right eigenvector sums to zero. For an irreducible model the remaining k-1 eigenvalues are negative, guaranteeing convergence to equilibrium frequencies as t -> infinity.

The symmetric eigensolver returns the zero eigenvalue with a round-off of about $10^{-16}$, of either sign. $e^{\mu \lambda t}$ then drifts away from 1 at $\mu t \gtrsim 10^8$ and overflows at $10^{20}$, so $P(t)$ leaves π and likelihoods exceed 1 at large rates. The rate search of `ancestral` evaluates μ up to $10^{20}$ times its start, where such likelihoods chose wrong rates. `fn rate_matrix_eigenvalues()` ([`packages/treetime/src/gtr/gtr.rs#L273-L277`](../../packages/treetime/src/gtr/gtr.rs#L273-L277)) therefore sets every eigenvalue above $-k \varepsilon \max_j |\lambda_j|$ to 0, the round-off bound of a backward-stable symmetric eigensolver for $k$ states.

### Single decay rate certificate

When all off-diagonal exchangeabilities are positive and equal, $W_{ij} = w$ for $i \neq j$ (the F81 family: binary models, JC69, F81, K80 and HKY85 with kappa 1, TN93 with its default `kappa1 = kappa2 = 1`, and custom, inferred, or mugration models with equal exchangeabilities), the rate matrix is $\mathbf{Q} = w(\pi \mathbf{1}^T - \mathbf{I})$ with eigenvalues $0$ and $-w$ ($k-1$ times), for any $\pi$ and any number of states. With the normalized $W$, $w = 1/(1 - \sum_i \pi_i^2)$. The branch log likelihood of an edge is then

$$\ell(t) = F(x) = \sum_s m_s \log(A_s + B_s x), \qquad x = e^{-a t}, \quad a = \mu w$$

$F$ is concave in $x$, and $x$ falls from 1 as $t$ grows, so $\ell'(0) < 0$ implies $\ell(t) \le \ell(0)$ for all $t \ge 0$: the optimal branch length is 0.

`GTR::from_parts()` decides the certificate from the structure of $W$ after symmetrization and before the eigendecomposition, with exact equality and no tolerance (`fn has_equal_positive_exchangeabilities()` [`packages/treetime/src/gtr/gtr.rs#L222-L227`](../../packages/treetime/src/gtr/gtr.rs#L222-L227)). `certified_decay_rate()` returns $a$ for certified models and `None` otherwise [`packages/treetime/src/gtr/gtr.rs#L104-L106`](../../packages/treetime/src/gtr/gtr.rs#L104-L106). The optimizer takes the zero branch length shortcut only when all contributions of an edge share one certified decay rate [`packages/treetime/src/optimize/zero_boundary.rs#L160-L167`](../../packages/treetime/src/optimize/zero_boundary.rs#L160-L167). Contributions with different decay rates are not covered by the argument: $L(t) = (1 + 0.96 e^{-10t})(1 - 0.8 e^{-t})$, a product of two binary models, has $\ell'(0) \approx -0.898$ but $L(0) = 0.392 < L(0.5) \approx 0.518$.

The structural test certifies every model whose exchangeabilities are equal, whatever its name. TN93 with its default `kappa1 = kappa2 = 1` is therefore certified, while K80, HKY85, and T92 with their default kappa 0.1 are not; `--model-params` with `kappa=1` (or `kappa1` and `kappa2` other than 1) changes the certification. Certifying TN93 lets the optimizer take the zero branch length shortcut for TN93 edges.

> [!IMPORTANT]
> **Investigation required.** Compare TN93 outputs with and without the shortcut to measure its effect.

---

## GTR Inference

### Iterative Coordinate Descent

Infers GTR model parameters (exchangeability matrix W, equilibrium frequencies pi, rate mu) from observed substitution patterns on the tree. The algorithm iterates: update W from transition counts, normalize, update pi from state occupancy, update mu from total rate. The solver stops when the change in π falls below `dp` (default `1e-5`) or it reaches `max_iter` (default 40). It warns if the change still exceeds `dp`.

The `MutationCounts` (`#MutationCounts`) struct holds the sufficient statistics: `nij` (directed substitution counts, `nij[i][j]` counts changes from state j to state i), `Ti` (time-in-state vector), and `root_state` (root state counts). Both sparse and dense inference paths produce `MutationCounts`, then share the same `infer_gtr_from_counts()` solver.

The updates are the approximate maximum-likelihood updates of <a id="cite-10"></a>[Puller et al. 2020](https://doi.org/10.1093/ve/veaa066) [[10](#ref-10)], restricted to one $\pi$ and one $\mu$ for all sites. The paper derives them for site-specific $\pi^a$ and $\mu^a$ with a shared $W$; see [kb/reports/auto-partitioning.md](../reports/auto-partitioning.md) for the site-specific form.

v1: `infer_gtr_from_counts()` (`#infer_gtr_from_counts`) at [`packages/treetime/src/gtr/infer_gtr/common.rs#L17-L25`](../../packages/treetime/src/gtr/infer_gtr/common.rs#L17-L25) fits one partition. It calls `fn infer_gtr_group()` [`packages/treetime/src/gtr/infer_gtr/common.rs#L27-L161`](../../packages/treetime/src/gtr/infer_gtr/common.rs#L27-L161), which also fits the partitions of a share group together, with a shared $W$, a shared $\pi$, or both ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md)).
v0: [`packages/legacy/treetime/treetime/gtr.py#L491-L599`](../../packages/legacy/treetime/treetime/gtr.py#L491-L599).

### Fitch GTR Inference

Counts mutations from Fitch reconstruction: integer substitution counts for `nij`, branch-length-weighted composition for `Ti`, the composition of the Fitch root sequence for `root_state`. Fast because Fitch reconstruction gives hard assignments (no probabilistic profiles to integrate over). Dense and sparse partitions both start from this fit (`fn build_marginal_partitions()` [`packages/treetime/src/partition/create.rs#L53`](../../packages/treetime/src/partition/create.rs#L53)).

`infer_gtr_fitch()` (`#infer_gtr_fitch`) and `get_mutation_counts_fitch()` at [`packages/treetime/src/partition/fitch/gtr_inference.rs`](../../packages/treetime/src/partition/fitch/gtr_inference.rs).

### Dense GTR Inference

Counts mutations from fractional expected counts derived from branch joint distributions. Requires two marginal reconstruction passes to populate profiles before GTR inference can run (the profiles are the input).

Key functions:

- `get_branch_mutation_matrix()` (`#get_branch_mutation_matrix`) at [`packages/treetime/src/gtr/infer_gtr/common.rs#L249-L282`](../../packages/treetime/src/gtr/infer_gtr/common.rs#L249-L282): computes posterior `P(child=i, parent=j | site)` from edge messages and transition matrix.
- `accumulate_mutation_counts()` (`#accumulate_mutation_counts`) at [`packages/treetime/src/gtr/infer_gtr/common.rs#L339-L370`](../../packages/treetime/src/gtr/infer_gtr/common.rs#L339-L370): sums `nij` and `Ti` from branch joint distributions.
- `count_transitions_dense()` (`#count_transitions_dense`) at [`packages/treetime/src/partition/marginal/shared/data.rs#L13-L35`](../../packages/treetime/src/partition/marginal/shared/data.rs#L13-L35): iterates edges to build `MutationCounts` with `SUPERTINY_NUMBER` floor on expQt and the effective branch length of each edge.
- Sites where the child's subtree of an edge has no data add nothing for that edge, unlike v0: [kb/decisions/gtr-transition-counts-skip-subtrees-without-data.md](../decisions/gtr-transition-counts-skip-subtrees-without-data.md).

### GTR Refinement

Refits the GTR to expected transition counts of the marginal reconstruction, starting from an initial model. Mugration refines, as v0 does, and `timetree` fits W and π of its `infer` partitions again from the expected counts in each refinement round, on the clock branch lengths of the round ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)). The other sequence commands fit the GTR once, from the Fitch counts, and `ancestral` and `homoplasy` then estimate μ by maximum likelihood ([Rate estimation in ancestral and homoplasy](#rate-estimation-in-ancestral-and-homoplasy)). `fn refine_gtr()` at [`packages/treetime/src/gtr/refinement.rs#L44-L105`](../../packages/treetime/src/gtr/refinement.rs#L44-L105) runs a marginal update under the start model, then the fits and rate steps, for any partition that implements `trait TransitionCounts` ([`packages/treetime/src/partition/marginal/shared/update.rs#L79`](../../packages/treetime/src/partition/marginal/shared/update.rs#L79)). The indexed partitions (dense sequences and discrete traits) implement it through their shared passes, and the sparse partition through its own counter ([`packages/treetime/src/partition/marginal/sparse/transition_counts.rs`](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs)), which counts each variable site with its profiles and each shared profile once with its site count, and gives the counts of the dense counter on the expanded messages. `PartitionSet::transition_counts()` ([`packages/treetime/src/partition/set.rs`](../../packages/treetime/src/partition/set.rs)) gives the counts of each partition to the model update of `timetree`. `struct GtrRefinement { iterations, inference, sampling_bias_correction }` ([`packages/treetime/src/gtr/refinement.rs#L108-L112`](../../packages/treetime/src/gtr/refinement.rs#L108-L112)) holds the iteration count, the `InferGtrOptions` of each fit, and the optional sampling-bias scale. Each fit runs `count_transitions()` and `infer_gtr_from_counts()`; a final marginal update under the refined model ends the run.

The order is the v0 order of `reconstruct_discrete_traits()`, with a rate step after each fit and the sampling-bias scale before the final update; the step list is in [kb/algo/mugration.md](mugration.md#gtr-model-construction).

### Rate step

The rate step finds the rate μ of one model that maximizes the likelihood with the branch lengths fixed. `fn search_rate()` ([`packages/treetime/src/gtr/refinement.rs#L192-L239`](../../packages/treetime/src/gtr/refinement.rs#L192-L239)) evaluates only the negative log-likelihood of each candidate rate and keeps no messages of a candidate, so a search needs the memory of one likelihood evaluation. The callers compute the messages once, at the chosen rate: `fn rate_step()` ([`#L114-L128`](../../packages/treetime/src/gtr/refinement.rs#L114-L128)), the step of `fn refine_gtr()`, with one backward pass, and `with_estimated_rate()` of the dense and sparse reconstructions ([`packages/treetime/src/partition/marginal/reconstruction.rs#L82`](../../packages/treetime/src/partition/marginal/reconstruction.rs#L82)) through the marginal update that their callers run next. `fn estimate_gtr_rate()` evaluates a backward pass per candidate.

The range-edge rule `enum RateRangeEdge` ([`#L273-L277`](../../packages/treetime/src/gtr/refinement.rs#L273-L277)) selects the search:

- **`KeepStart` and `LowerCostEnd`** search $\sqrt{\mu}$ on the range from $0.01\sqrt{\mu_0}$ to $100\sqrt{\mu_0}$ around the start $\mu_0$ (`fn search_sqrt_rate()`). When the start has the lowest cost of the three points, `BrentBracketed` ([`packages/treetime/src/gtr/brent_bracketed.rs`](../../packages/treetime/src/gtr/brent_bracketed.rs)) minimizes in that bracket and receives the cost of the start, so it does not evaluate it again. Without a bracket, `KeepStart` keeps the start rate, and `fn refine_gtr()` computes its messages at exactly the start rate (mugration, [kb/decisions/mugration-rate-step-without-bracket-keeps-start-messages.md](../decisions/mugration-rate-step-without-bracket-keeps-start-messages.md)); `LowerCostEnd` takes the end of the range with the lower cost (the relative-rate step of optimize and timetree with several partitions, [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md))
- **`Expand`** (ancestral and homoplasy) searches $\ln \mu$ with `fn minimize_with_expanding_bracket()` ([`packages/treetime/src/gtr/expanding_bracket.rs#L11`](../../packages/treetime/src/gtr/expanding_bracket.rs#L11)). The helper takes a first step of 0.1 on both sides of the start, grows the step by the golden ratio toward lower cost until the cost rises again, and minimizes in that bracket with `BrentBracketed` to an absolute tolerance of $10^{-5}$ in $\ln \mu$. Brent's method stops within about twice its tolerance of the optimum, so two searches of the same likelihood from different starts (a tree and the same tree scaled, a split alignment and one of its partitions alone) agree within about $4 \cdot 10^{-5}$ in $\ln \mu$, below the precision $10^{-4}$ at which the tests compare them and far below the statistical error of μ ([Rate estimation in ancestral and homoplasy](#rate-estimation-in-ancestral-and-homoplasy)). The number of evaluations grows with the distance of the optimum from the start in $\ln \mu$, not with the width of the range. The range is $10^{-20}$ to $10^{20}$ times the center of `Expand { center }`, built by `fn ln_rate_range()` ([`packages/treetime/src/gtr/refinement.rs#L279-L292`](../../packages/treetime/src/gtr/refinement.rs#L279-L292)): a named model starts at 1, and the slowest bundled genomes (about $10^{-7}$ substitutions per site per year in `data/tb`) give about $3 \cdot 10^{-15}$ per second on a tree in seconds. A search centers the range on its start
- **Flat regions and range ends under `Expand`** (`fn continuation()` and `fn leave_plateau()` in [`packages/treetime/src/gtr/refinement.rs#L399-L478`](../../packages/treetime/src/gtr/refinement.rs#L399-L478)): the likelihood of an alignment without changes rises as μ falls, and that of a saturated alignment rises as μ grows. Both reach their limit within floating-point rounding long before the range ends, so the expansion can close a bracket in a flat part of the curve. A named model starts at μ = 1, so on a time tree every branch is saturated at the start, and the search starts on the flat upper plateau with equal costs on both sides. Data with changes can also have a finite cost at the lower range end that lies below the cost of that plateau. A minimum on a plateau has at least one flat bracket side, so the step checks the range ends only after other minima:
  - **Curved minimum** (`fn is_curved()`): when both outer points of the bracket cost more than the interior minimum by more than $\max(10^{-3}, 10^{-4} |c_{min}|)$, the step accepts the minimum without evaluating the range ends, which saves 2 evaluations per search. The threshold scales with the cost because the sparse cost of a large alignment moves in small steps: a site whose profile is close to a shared profile joins it, and the set of joined sites changes with μ. With an absolute fold limit of $10^{-4}$, the cost of `data/dengue/2000` (sparse) jumped by up to $2 \cdot 10^{-3}$ between points $10^{-4}$ apart in $\ln \mu$, and by up to 3.7 ($9 \cdot 10^{-6}$ of the cost) between points 0.02 apart; the Flu20 costs and the dense costs were smooth to rounding. The present fold limits are much tighter ([kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)), and the jumps under them were not measured. A threshold that is too high costs only the 2 evaluations; one that is too low could accept a minimum on a noisy plateau. A second, lower minimum beyond a curved one is not searched for, as without the range-end checks
  - **Other minima and range ends**: the step compares the range ends with the minimum (both ends after an interior minimum, the reached end after a search that ended at a range end), with a flat tolerance of a relative $10^{-12}$:
    - An end whose cost lies below the minimum beyond the flat tolerance shows that the minimum is not global. The search starts again from the first point toward that end whose cost leaves the plateau lower, found with the expanding steps of the bracket, else from the end itself
    - An end within the flat tolerance of the minimum: the step probes the opposite direction with the same steps. It starts the search again from a point there whose cost leaves the plateau lower, and else takes the end
  - The growing steps can jump over an optimum that lies between two of them, and the step then takes a range end: [kb/issues/H-gtr-rate-search-skips-the-optimum-beyond-a-saturated-plateau.md](../issues/H-gtr-rate-search-skips-the-optimum-beyond-a-saturated-plateau.md)
  - The step runs at most 3 searches, and each repeated search follows the same rules. When it takes a range end, the ancestral step warns that the data do not bound the rate of the partition
- **Failed evaluations**: the rate search counts a failed evaluation as an infinite cost and logs a warning, so one failure among finite costs does not stop it. When the chosen rate has an infinite cost, the search returns an error that carries the first failure. A cancelled evaluation is no failure of the likelihood: the search stops at once and returns the cancellation, so a run that the user cancels evaluates no further rates and keeps the error type that marks it as cancelled

### Rate estimation in ancestral and homoplasy

`ancestral` keeps the input branch lengths, and $P(t) = e^{\mu Q t}$ depends only on the product of μ and the branch length ([Felsenstein 1981](https://doi.org/10.1007/BF01734359)), so with the branch lengths fixed μ is identifiable from the data. `homoplasy` runs the same reconstruction on its rescaled tree. Every partition whose `mu` is not given gets its maximum-likelihood μ on the input branch lengths before the reconstruction passes: `RateRule::Estimated` ([`packages/treetime/src/partition/rate_rule.rs`](../../packages/treetime/src/partition/rate_rule.rs)) estimates the rate of `infer` and of a named model without `mu`, and a partition with a given `mu` keeps it. `fn estimate_rates()` ([`packages/treetime/src/ancestral/rates.rs#L12`](../../packages/treetime/src/ancestral/rates.rs#L12)) runs the rate step with `Expand`, starting from the μ of the Fitch fit for `infer` and from 1 for a named model. Each partition keeps its own μ, without scaling to a mean of 1: with the tree fixed, the likelihood is a product over the partitions, so the maximum of each partition alone is also the joint maximum.

> [!IMPORTANT]
> **Investigation required.** Check the reported costs, rate recovery and substitution counts on the current implementation. Measure the cost changes on the sparse likelihood curve with the current fold limits.

**Cost**: each evaluation of a rate search is one full backward pass. Measured with release builds on `data/dengue/2000` (`ancestral --tree tree.nwk --alignment aln.fasta.xz`, two runs each, interleaved with the same command on the commit before the rate step), as CPU time because the host load varied:

| Case                           | Evaluations                                                         | CPU without the step | CPU with the step | Peak memory without and with the step |
| ------------------------------ | ------------------------------------------------------------------- | -------------------- | ----------------- | ------------------------------------- |
| sparse                         | 8                                                                   | 1.7 to 2.2 s         | 4.4 to 5.5 s      | 264 to 266 MiB, 307 to 318 MiB        |
| dense                          | 11                                                                  | 28 to 32 s           | 140 to 148 s      | 5.23 to 5.25 GiB, 5.25 to 5.28 GiB    |

A rate search from a start near the optimum needs 8 to 11 evaluations: 3 to close the bracket and 5 to 8 for Brent's method to its tolerance. The run with the step therefore costs about 2.5 times (sparse) and 5 times (dense) the run without it. In the dense case, a profile of the step attributes about 15% of its CPU time to page faults of the newly stored messages of every node, about 8% to copies and zeroing, and the rest to the arithmetic of the pass, so a backward pass that computes only the cost would save at most about a quarter of the step.

The estimated μ has the unit 1 / (unit of the input branch length): about 1 on a divergence tree, a rate per year on a time tree in years. The model document (`--output-model`) reports `mu` in that unit and names the unit in `branch_length_unit`, from `--branch-length-unit` (default `substitutions-per-site`). The commands that estimate branch lengths (`optimize`, `timetree`, `prune`) keep their rate rules, because there μ and the branch lengths have one free common scale.

**Why not the Fitch μ**: the Fitch fit sets μ from parsimony substitution counts against branch-length-weighted dwell times ([`packages/treetime/src/gtr/infer_gtr/common.rs#L131-L138`](../../packages/treetime/src/gtr/infer_gtr/common.rs#L131-L138)). Parsimony misses multiple changes on long branches, so this μ falls below the truth as divergence grows. A simulation shows the effect: 40 tips under a constant coalescent with Tc = 5, a random GTR, 2000 sites and 20 seeds, with the setup of `fn ancestral_case()` in [`packages/treetime/src/ancestral/__tests__/test_sim_ancestral_calibration.rs#L124`](../../packages/treetime/src/ancestral/__tests__/test_sim_ancestral_calibration.rs#L124). The table shows the sparse runs on the true time tree; the same runs on exact divergence lengths, and in dense mode, gave the same values:

| Simulated μ per year | Fitch μ error | ML μ error      | Wrong internal states: μ = 1 | Fitch μ | ML μ    | True μ  |
| -------------------- | ------------- | --------------- | ---------------------------- | ------- | ------- | ------- |
| 0.005                | -3% (sd 4%)   | -0.9% (sd 3.7%) | 1.142%                       | 0.070%  | 0.070%  | 0.069%  |
| 0.05                 | -19% (sd 12%) | -0.4% (sd 1.8%) | 4.215%                       | 1.191%  | 1.189%  | 1.189%  |
| 0.4                  | -55% (sd 22%) | -1.2% (sd 2.0%) | 11.658%                      | 11.121% | 10.856% | 10.855% |

The μ error is exp(mean log ratio of estimate to truth) - 1. "True μ" is the run at μ = 1 on exact divergence lengths, where 1 is the true rate. On the time trees of `timetree` runs with seed 42 (`data/ebola/362` through its `pipeline-nextstrain.yaml`, `data/dengue/20` with `--clock-filter 0`), μ = 1 reconstructs 3779 and 38621 substitutions, against 1228 and 4268 on their divergence trees. The estimated μ, 9.36e-4 and 5.62e-4 per year, reconstructs 1228 and 4265 substitutions on the time trees.

**Rate recovery test**: `test_sim_ancestral_rate_recovers_the_simulated_rate` ([`packages/treetime/src/ancestral/__tests__/test_sim_ancestral_rate_recovery.rs`](../../packages/treetime/src/ancestral/__tests__/test_sim_ancestral_rate_recovery.rs), slow tier, `just test-slow-rs`) simulates μ = 0.05 and 0.4 per year with this setup and runs `ancestral` on the time tree (true μ = the simulated rate) and on exact divergence lengths (true μ = 1), sparse and dense. It passes when the `1 - 2 alpha` confidence interval of the mean log ratio of estimated to true μ lies within ±0.05 for each of the 8 checks, with `alpha = 1e-3 / 8` per check (two one-sided t-tests, z = 3.662). The replicate count follows from the table above, as in the "Rate recovery" bullet of [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md#verification):

- **Standard deviation bound**: 0.0274 = 0.02 * sqrt(19 / 10.117), the 95% chi-square upper bound from the larger standard deviation of the two tested rates over 20 seeds (2.0%; 10.117 is the 5% quantile of the chi-square distribution with 19 degrees of freedom)
- **Mean error bound**: 0.0209 = 0.012 + 2 * 0.02 / sqrt(20), the larger mean error of the two tested rates (1.2%) plus two standard errors
- **Count**: n = ((2 * 3.662) * 0.0274 / (0.05 - 0.0209))² = 47.7, so the test runs 48 replicates, and an estimator within these bounds fails with a probability of at most about `1e-3`

---

## GTR Output

The model document (`--output-model`, `.model.json` by default) is `struct ModelOutput { branch_length_unit, clock, alignments, models, shared_params }` in [`packages/treetime/src/gtr/get_gtr.rs`](../../packages/treetime/src/gtr/get_gtr.rs). `branch_length_unit` (`substitutions-per-site` or `years`) names the unit of branch length in which `mu` (expected substitutions per site per unit of branch length) and `indel_rate` (expected indel events per alignment file per unit of branch length) apply; mugration leaves it out. `clock` (timetree only) holds the final clock rate of the run (`rate`, expected substitutions per site per year) and whether the run used `--relax` (`relaxed`); the rate of a partition per year is `clock.rate * mu`. `alignments` lists the alignment files of the run (`struct AlignmentModel`: alignment number, path, number of sites, and the indel rate of the file); mugration leaves it out. `shared_params` lists the share groups of the run (`struct ShareGroupOutput`: the numbers of the member partitions and the parameters that they share); mugration leaves it out. `models` holds one entry per partition with a model, tagged `kind`: a `sequence` entry (`struct SequenceModel`: `partition`, `name`, `alignment` (the alignment number), `sites`, `site_ranges` (the 1-based columns of the partition in the ranges `a`, `a-b` and `a-b\k`), `states`) or a `trait` entry (`struct TraitModel`: `attribute`, `states`), each with the parameters of `struct GtrOutput` (model type, model name, mu, pi, W, number of states) flattened into it. `states` lists the characters of the states in the order of `pi` and `W`: the canonical characters of the partition's alphabet (`fn model_states()`) or the trait states. The commands build the document with `fn partition_models()` and `fn trait_model()` and write it with `fn write_gtr_output()` ([`packages/app-commands/src/commands/shared/gtr_output.rs`](../../packages/app-commands/src/commands/shared/gtr_output.rs)). Parameters are logged at info level via `log_gtr()` (`#log_gtr`).

**Reader**: `fn read_model_document()` ([`packages/treetime/src/gtr/model_document.rs`](../../packages/treetime/src/gtr/model_document.rs)) parses a document into partition models for `ancestral --model-file`. It checks the document as a whole (unit, clock rate, numbering of the alignments and partitions, `sites` against `site_ranges`, the share groups, no trait entry) and each model (states of the alphabet, square symmetric W with a zero diagonal, μ), and builds each GTR with `GTR::from_normalized()` ([`packages/treetime/src/gtr/gtr.rs`](../../packages/treetime/src/gtr/gtr.rs)), which keeps a normalized W, π and μ as given, so a written model reads back bit-equal. The rules, the conversion of a time tree with `clock.rate`, and the use of the models without a fit: [kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md).

---

## Unimplemented

See [unimplemented](unimplemented.md) for full details:

- Site-specific GTR ([kb/issues/M-gtr-site-specific-model-not-implemented.md](../issues/M-gtr-site-specific-model-not-implemented.md))
- A counterpart of `GTR.random()` in the inference library. The simulation crate generates random nucleotide models with `SubstitutionModel::random()` ([`packages/treetime-simulation/src/substitution_model.rs#L86-L93`](../../packages/treetime-simulation/src/substitution_model.rs#L86-L93))
- File-based GTR loading in the v0 text format; `ancestral --model-file` reads the JSON model document of v1

Not tracked in [unimplemented](unimplemented.md), because v0 has neither:

- Closed-form propagation for JC69 (see the JC69 section above), which would replace the matrix-vector product per site with $n$ numbers
- Substitution models that change along the tree. v1 has one model per partition, and every edge of the partition uses it

---

## References

- <a id="ref-1"></a>Jukes, Thomas H., and Charles R. Cantor. 1969. "Evolution of Protein Molecules." In _Mammalian Protein Metabolism,_ vol. 3, edited by H. N. Munro, 21-132. Academic Press. https://doi.org/10.1016/B978-1-4832-3211-9.50009-7 [↩](#cite-1)
- <a id="ref-2"></a>Kimura, Motoo. 1980. "A Simple Method for Estimating Evolutionary Rates of Base Substitutions Through Comparative Studies of Nucleotide Sequences." _Journal of Molecular Evolution_ 16(2):111-120. https://doi.org/10.1007/BF01731581 [↩](#cite-2)
- <a id="ref-3"></a>Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359 [↩](#cite-3)
- <a id="ref-4"></a>Hasegawa, Masami, Hirohisa Kishino, and Taka-aki Yano. 1985. "Dating of the Human-Ape Splitting by a Molecular Clock of Mitochondrial DNA." _Journal of Molecular Evolution_ 22(2):160-174. https://doi.org/10.1007/BF02101694 [↩](#cite-4)
- <a id="ref-5"></a>Tamura, Koichiro, and Masatoshi Nei. 1993. "Estimation of the Number of Nucleotide Substitutions in the Control Region of Mitochondrial DNA in Humans and Chimpanzees." _Molecular Biology and Evolution_ 10(3):512-526. https://doi.org/10.1093/oxfordjournals.molbev.a040023 [↩](#cite-5)
- <a id="ref-6"></a>Jones, David T., William R. Taylor, and Janet M. Thornton. 1992. "The Rapid Generation of Mutation Data Matrices from Protein Sequences." _Computer Applications in the Biosciences_ 8(3):275-282. https://doi.org/10.1093/bioinformatics/8.3.275 [↩](#cite-6)
- <a id="ref-7"></a>Felsenstein, Joseph. 2003. _Inferring Phylogenies._ Sinauer Associates. ISBN 978-0-87893-177-4. https://openlibrary.org/books/OL8127124M/Inferring_Phylogenies [↩](#cite-7)
- <a id="ref-8"></a>Moler, Cleve, and Charles Van Loan. 2003. "Nineteen Dubious Ways to Compute the Exponential of a Matrix, Twenty-Five Years Later." _SIAM Review_ 45(1):3-49. https://doi.org/10.1137/S00361445024180 [↩](#cite-8)
- <a id="ref-9"></a>Tamura, Koichiro. 1992. "Estimation of the Number of Nucleotide Substitutions When There Are Strong Transition-Transversion and G+C-Content Biases." _Molecular Biology and Evolution_ 9(4):678-687. https://doi.org/10.1093/oxfordjournals.molbev.a040059 [↩](#cite-9)
- <a id="ref-10"></a>Puller, Vadim, Pavel Sagulenko, and Richard A. Neher. 2020. "Efficient Inference, Potential, and Limitations of Site-Specific Substitution Models." _Virus Evolution_ 6(2):veaa066. https://doi.org/10.1093/ve/veaa066 [↩](#cite-10)

---

## File Index

| File                                                                                                                       | Algorithms                                                              |
| -------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------- |
| [`packages/treetime/src/gtr/gtr.rs`](../../packages/treetime/src/gtr/gtr.rs)                                               | GTR core, eigendecomposition, `expQt()` (`#expQt`)                      |
| [`packages/treetime/src/gtr/get_gtr.rs`](../../packages/treetime/src/gtr/get_gtr.rs)                                       | JC69, K80, F81, HKY85, T92, TN93, JTT92, GTR output JSON                |
| [`packages/treetime/src/gtr/model_document.rs`](../../packages/treetime/src/gtr/model_document.rs)                         | Model document reader `read_model_document()`                           |
| [`packages/treetime/src/optimize/partition_models.rs`](../../packages/treetime/src/optimize/partition_models.rs)           | Model update of the timetree rounds `update_partition_models()`         |
| [`packages/treetime/src/optimize/constrained_rates.rs`](../../packages/treetime/src/optimize/constrained_rates.rs) | Rates of the timetree rounds at the maximum under a site-weighted mean of 1 `fit_rates_at_unit_mean()` |
| [`packages/treetime/src/gtr/infer_gtr/common.rs`](../../packages/treetime/src/gtr/infer_gtr/common.rs)                     | `MutationCounts`, `InferGtrOptions`, `infer_gtr_from_counts()`          |
| [`packages/treetime/src/partition/fitch/gtr_inference.rs`](../../packages/treetime/src/partition/fitch/gtr_inference.rs)   | Fitch GTR inference from parsimony mutation counts (dense and sparse)   |
| [`packages/treetime/src/partition/marginal/shared/data.rs`](../../packages/treetime/src/partition/marginal/shared/data.rs) | Dense and discrete transition counts from branch joint distributions    |
| [`packages/treetime/src/gtr/refinement.rs`](../../packages/treetime/src/gtr/refinement.rs)                                 | GTR refinement `refine_gtr()`, rate step `rate_step()`, `search_rate()` |
| [`packages/treetime/src/gtr/brent_bracketed.rs`](../../packages/treetime/src/gtr/brent_bracketed.rs)                       | Bracketed Brent minimizer of the rate step                              |
| [`packages/treetime/src/gtr/expanding_bracket.rs`](../../packages/treetime/src/gtr/expanding_bracket.rs)                   | Expanding bracket search of the `Expand` rate step                      |
| [`packages/treetime/src/ancestral/rates.rs`](../../packages/treetime/src/ancestral/rates.rs)                               | Rate estimation of `ancestral` and `homoplasy`                          |
