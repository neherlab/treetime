# Chapter 6: The argmin crate

Previous: [Chapter 5: Supporting optimizations](5-supporting-optimizations.md) | Next: [Glossary](glossary.md)

TreeTime v1 uses [argmin](https://docs.rs/argmin/0.11.0/argmin/) for its derivative-free 1D solvers. This chapter documents argmin's architecture, how to write custom solvers, and practical patterns for this project.

## Solver inventory

v1 uses three solvers of the `Solver` trait, all for 1D problems with `f64` parameters:

| Solver | Origin | Use in v1 |
| :-- | :-- | :-- |
| `BrentOpt` | argmin | Branch length in `sqrt(t)` ([packages/treetime/src/optimize/method_brent.rs](../../../packages/treetime/src/optimize/method_brent.rs)) |
| `BrentRoot` | argmin | Density level of the maximum posterior region ([packages/treetime/src/timetree/max_posterior_region.rs](../../../packages/treetime/src/timetree/max_posterior_region.rs)), end of the input branch-length grid ([packages/treetime/src/timetree/inference/input_branch_length.rs](../../../packages/treetime/src/timetree/inference/input_branch_length.rs)) |
| `BrentBracketed` | v1 | Overall rate of a substitution model from a three-point bracket ([packages/treetime/src/gtr/brent_bracketed.rs](../../../packages/treetime/src/gtr/brent_bracketed.rs)) |

argmin also provides `GoldenSectionSearch`, `NelderMead`, `Newton`, `BFGS`, `LBFGS`, `SteepestDescent`, `GaussNewton`, `SimulatedAnnealing`, and `ParticleSwarm`, which v1 does not use.

## Core traits

For 1D problems, use `f64` directly as the parameter type:

```rust
impl CostFunction for MyProblem {
    type Param = f64;
    type Output = f64;
    fn cost(&self, x: &Self::Param) -> Result<Self::Output, Error> { ... }
}

impl Gradient for MyProblem {
    type Param = f64;
    type Gradient = f64;
    fn gradient(&self, x: &Self::Param) -> Result<Self::Gradient, Error> { ... }
}

impl Hessian for MyProblem {
    type Param = f64;
    type Hessian = f64;
    fn hessian(&self, x: &Self::Param) -> Result<Self::Hessian, Error> { ... }
}
```

`BrentOpt` and `BrentRoot` need only `CostFunction`. `LBFGS` needs `CostFunction + Gradient`. `Newton` needs all three.

`CostFunction::cost(&self)` is immutable by design. Use `RefCell` for mutable internal state.

## Custom solvers

The `Solver` trait lets a project run its own algorithm in argmin's `Executor`, with the iteration limit and the termination status of the framework. `struct BrentBracketed` ([packages/treetime/src/gtr/brent_bracketed.rs](../../../packages/treetime/src/gtr/brent_bracketed.rs)) is the example in v1. argmin's `BrentOpt` takes an interval and starts at a golden-section point. `BrentBracketed` takes a three-point bracket, starts at the middle point, and can reuse its known cost, as SciPy's Brent does. It implements `name()`, `init()`, and `next_iter()`, and ends with `terminate_with(TerminationReason::SolverConverged)`.

The safeguarded Newton method for branch lengths ([packages/treetime/src/optimize/method_newton.rs](../../../packages/treetime/src/optimize/method_newton.rs)) is a plain function without argmin.

## BrentRoot vs BrentOpt

| Aspect         | `BrentRoot`                                | `BrentOpt`                               |
| :------------- | :----------------------------------------- | :--------------------------------------- |
| Purpose        | Find x where f(x) = 0                      | Find x that minimizes f(x)               |
| Algorithm      | Bisection + secant + IQI                   | Parabolic interpolation + golden-section |
| Bracket        | Must bracket the root (f(min)\*f(max) < 0) | Must bracket the minimum                 |
| Required trait | `CostFunction`                             | `CostFunction`                           |

Both are derivative-free and work with `f64` parameters.

## Observer system

The `Observe<I>` trait has three optional methods: `observe_init`, `observe_iter`, `observe_final`. Attach via `.add_observer(observer, ObserverMode::Every(10))`.

v1 attaches no observers.

## Practical notes

- Solvers with ndarray parameters need the feature of `argmin-math` for the exact ndarray version. `argmin-math` 0.5.1 supports ndarray up to 0.16, while the workspace uses 0.17, so only solvers with `f64` or `Vec` parameters fit
- `Executor::new()` of argmin 0.11.0 leaves the timer off: call `.timer(true)` for run times
- Ctrl+C handling needs the `ctrlc` feature, which the workspace does not enable. With it, disable the handling (`.ctrlc(false)`) for nested executors

> [!IMPORTANT]
> **Investigation required.** Before using these solvers, reproduce the reported `ParticleSwarm` panic with scalar `Param = f64` and identify an input on which `NelderMead` fails to terminate. Neither report has a reproducer for the pinned version.

## Alternatives

| Crate               | Algorithms | Constraints     | 1D solvers                  | Build deps       |
| :------------------ | :--------- | :-------------- | :-------------------------- | :--------------- |
| argmin              | ~20        | External only   | BrentOpt, BrentRoot, Golden | None (pure Rust) |
| nlopt               | ~43        | Full (eq+ineq)  | None                        | cmake + C        |
| cobyla              | 1          | Inequality      | No                          | libc only        |
| optimization-engine | 3          | Projection sets | No                          | None             |

argmin fits this project: it is pure Rust, it has the 1D solvers that v1 needs, and the `Solver` trait enables custom algorithms.
