# Chapter 1: Introduction

Next: [Chapter 2: Branch length optimization](2-branch-length-optimization.md)

## Scope

This book covers the numerical optimization algorithms used throughout TreeTime v1 (Rust). It complements the iterative tree refinement book ([iterative-tree-refinement/1-introduction.md](../iterative-tree-refinement/1-introduction.md)), which describes the pipeline architecture. Here we focus on the algorithms themselves: what they optimize, how they converge, and how they compare to implementations in other phylogenetic tools.

## Classification of optimization problems

TreeTime solves several distinct optimization problems, each with different structure:

**1D scalar optimization (derivative-based)**

- Per-edge branch length: maximize log-likelihood `L(t) = sum_i log(sum_c k_{ic} exp(lambda_c t))` with analytical first and second derivatives. The innermost and most frequently called optimization in the pipeline.
- This is where Newton-Raphson, Brent, and cubic Hermite spline methods apply.

**1D scalar optimization and root finding (derivative-free)**

- Per-edge branch length with the default optimizer: Brent's method in `sqrt(t)`.
- Overall rate of a substitution model: Brent's method in the square root or the logarithm of the rate, inside a bracket around the current rate.
- Density level of the maximum posterior region, and the end of the input branch-length grid: Brent's root finder.
- These use solvers of the argmin crate or the `Solver` trait of argmin.

**Multi-dimensional optimization**

- Skyline coalescent: minimize the penalized negative log-likelihood over `log(Tc)` of n segments (20 by default). The objective is convex with a tridiagonal Hessian, so v1 solves it with Newton's method.

**Fixed-point iteration**

- GTR model parameters: alternating closed-form updates of rate matrix W, frequencies pi, and rate mu until convergence. Not a standard optimization problem.

**Analytical (closed-form)**

- Clock rate estimation: least squares via sufficient statistics. Single-pass, no iteration.
- Root-split position: the clock regression score is a quadratic function of the position along an edge, so three evaluations give the minimum.
- Constant coalescent Tc: the one-segment skyline, `Tc = I / M` (pair integral over number of mergers).
- Relaxed clock gamma: quadratic penalty minimization via two-pass tree traversal. O(n), no iteration within a single step.

**Pipeline iteration (EM-like)**

- Outer optimize loop: alternates marginal reconstruction and branch length optimization, with optional damping.
- Timetree refinement loop: iterates over coalescent re-optimization, polytomy resolution, ancestral reconstruction, time estimation, and the clock rate.

## Relationship to the iterative tree refinement book

The iterative tree refinement book ([iterative-tree-refinement/1-introduction.md](../iterative-tree-refinement/1-introduction.md)) describes what each optimization does in the pipeline and how they interact. This book describes the algorithms themselves: convergence properties, computational cost, failure modes, and how competing tools solve the same problems. The two books share a reference list with significant overlap.

Cross-references between the books use the pattern `../iterative-tree-refinement/<chapter>.md`.

## The argmin crate

TreeTime v1 uses the [argmin](https://docs.rs/argmin/0.11.0/argmin/) Rust crate for its derivative-free 1D solvers. argmin provides an extensible `Solver` trait, an `Executor` for running solvers with observers and convergence criteria, and built-in solvers including `BrentOpt`, `BrentRoot`, `GoldenSectionSearch`, `NelderMead`, `LBFGS`, and `Newton`. Chapter 6 covers argmin's architecture and how to write custom solvers.
