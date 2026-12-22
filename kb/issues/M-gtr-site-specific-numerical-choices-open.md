# Site-specific GTR convergence and transition accuracy are open

[M-gtr-site-specific-model-not-implemented.md](M-gtr-site-specific-model-not-implemented.md) tracks the model. The reference is `packages/legacy/treetime/treetime/gtr_site_specific.py`.

> [!IMPORTANT]
> **Decision required.** Keep the full-array L2 stopping criterion of `GTR_site_specific.infer` alone or also offer RMS? At the same cutoff, RMS permits an L2 change larger by the square root of the number of entries. See [kb/proposals/gtr-inference-convergence-norm.md](../proposals/gtr-inference-convergence-norm.md).

> [!IMPORTANT]
> **Decision required.** For approximate transitions, retain the mean-rate grid of `_make_expQt_interpolator` or change the grid? Scaling by the maximum rate narrows cells but shortens the interpolation interval. Neither rate establishes an error bound against direct evaluation. See [kb/proposals/gtr-site-specific-interpolation-grid.md](../proposals/gtr-site-specific-interpolation-grid.md).
