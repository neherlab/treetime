#[cfg(test)]
mod __tests__;

pub(super) mod branch_length;
pub(crate) mod constrained_rates;
pub(super) mod dense_eval;
pub(crate) mod dispatch;
pub(super) mod eval;
pub(crate) mod gather;
pub mod indel;
pub(crate) mod iteration;
pub mod likelihood;
pub(crate) mod loop_history;
pub(super) mod method_brent;
pub(super) mod method_newton;
pub mod params;
pub(crate) mod partition_models;
pub mod partition_rates;
pub mod pipeline;
pub(super) mod run_loop;
pub(crate) mod solver_outcome;
pub(super) mod sparse_eval;
pub(crate) mod topology;
pub mod trace;
pub(super) mod zero_boundary;
