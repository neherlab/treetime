use crate::gtr::infer_gtr::common::{CountSums, MutationCounts};
use crate::partition::marginal::mixture::dense::DenseCategory;
use crate::partition::marginal::mixture::site_log_lh::SparseMixture;
use crate::partition::marginal::mixture::sparse::SparseCategory;
use crate::partition::marginal::shared::data::{DenseInputs, dense_mutation_stack, dense_root_state};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::transition_counts::{
  SiteWeights, SparseMessages, add_sparse_edge_counts, sparse_root_state,
};
use crate::partition::storage::dense::DenseNodeState;
use crate::partition::storage::sparse::SparseNodeState;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, Axis};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::make_internal_error;

pub(crate) struct DenseMixtureCounts<'a> {
  pub(crate) inputs: &'a DenseInputs,
  pub(crate) categories: &'a [DenseCategory],
  pub(crate) posterior: &'a Array2<f64>,
  pub(crate) rates: &'a Array1<f64>,
  pub(crate) node_states: &'a NodeMap<DenseNodeState>,
}

pub(crate) fn count_dense_mixture_transitions(
  counts: &DenseMixtureCounts<'_>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
) -> Result<MutationCounts, Report> {
  let DenseMixtureCounts {
    inputs,
    categories,
    posterior,
    rates,
    node_states,
  } = counts;
  check_categories(categories.len(), rates.len(), posterior.ncols())?;
  let Some(n_states) = categories.first().map(|category| category.gtr.pi().len()) else {
    return make_internal_error!("A rate mixture needs at least one category");
  };
  let mut sums = CountSums::new(n_states);
  for (category, &rate, weights) in izip!(*categories, *rates, posterior.axis_iter(Axis(1))) {
    for edge_key in graph.get_edges().map(|edge| edge.key()) {
      if !inputs.inheritance.carries(edge_key) {
        continue;
      }
      let branch_length = inputs.effective_branch_length(branch_lengths[&edge_key]);
      let stack = dense_mutation_stack(
        &category.gtr,
        branch_length,
        &category.backward[&edge_key],
        &category.forward[&edge_key],
      );
      sums.add_weighted_stack(&stack, &weights, rate * branch_length);
    }
  }
  Ok(sums.finish(dense_root_state(inputs, graph, node_states, n_states)?))
}

pub(crate) struct SparseMixtureCounts<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) categories: &'a [SparseCategory],
  pub(crate) mixture: &'a SparseMixture,
  pub(crate) rates: &'a Array1<f64>,
  pub(crate) node_states: &'a NodeMap<SparseNodeState>,
  pub(crate) root_sequence: &'a Seq,
}

pub(crate) fn count_sparse_mixture_transitions(
  counts: &SparseMixtureCounts<'_>,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
) -> Result<MutationCounts, Report> {
  let SparseMixtureCounts {
    partition,
    categories,
    mixture,
    rates,
    node_states,
    root_sequence,
  } = counts;
  check_categories(categories.len(), rates.len(), rates.len())?;
  let n_states = partition.alphabet.n_canonical();
  let mut sums = CountSums::new(n_states);
  for (k, (category, &rate)) in izip!(*categories, *rates).enumerate() {
    let messages = SparseMessages {
      node_states: &category.node_states,
      backward: &category.edges.backward,
      forward: &category.edges.forward,
    };
    let weights = CategoryWeights {
      mixture,
      root_sequence,
      category: k,
    };
    add_sparse_edge_counts(
      &mut sums,
      partition,
      &category.gtr,
      graph,
      branch_lengths,
      &messages,
      &weights,
      rate,
    )?;
  }
  Ok(sums.finish(sparse_root_state(partition, graph, node_states, n_states)?))
}

struct CategoryWeights<'a> {
  mixture: &'a SparseMixture,
  root_sequence: &'a Seq,
  category: usize,
}

impl SiteWeights for CategoryWeights<'_> {
  fn site(&self, pos: usize) -> f64 {
    self.mixture.posterior(pos, self.root_sequence[pos])[self.category]
  }

  fn fixed_groups(&self, groups: &[(AsciiChar, usize)], group_of: &mut dyn FnMut(usize) -> Option<usize>) -> Vec<f64> {
    let unlisted = groups
      .iter()
      .map(|&(state, _)| self.mixture.unlisted_posterior(state)[self.category])
      .collect_vec();
    let mut weights = izip!(groups, &unlisted)
      .map(|(&(_, count), &posterior)| count.to_f64_exact() * posterior)
      .collect_vec();
    for (pos, _, site) in self.mixture.listed() {
      if let Some(group) = group_of(pos) {
        weights[group] += site.posterior[self.category] - unlisted[group];
      }
    }
    weights
  }
}

fn check_categories(categories: usize, rates: usize, posteriors: usize) -> Result<(), Report> {
  if categories == rates && rates == posteriors {
    Ok(())
  } else {
    make_internal_error!(
      "A rate mixture of {categories} categories has {rates} rates and posteriors over {posteriors} categories"
    )
  }
}
