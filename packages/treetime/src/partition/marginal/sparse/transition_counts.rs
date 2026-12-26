use crate::constants::SUPERTINY_NUMBER;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{CountSums, MutationCounts, is_profile_informative};
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::TransitionCounts;
use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward, SparseNodeState};
use eyre::Report;
use ndarray::{Array1, aview1};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_error;

impl TransitionCounts for PartitionMarginalSparse {
  fn count_transitions(
    &self,
    gtr: &GTR,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    node_states: &NodeMap<SparseNodeState>,
    backward: &EdgeMap<SparseEdgeBackward>,
    forward: &EdgeMap<SparseEdgeForward>,
  ) -> Result<MutationCounts, Report> {
    let n_states = gtr.pi().len();
    let mut sums = CountSums::new(n_states);
    for edge in graph.get_edges() {
      let key = edge.key();
      if !self.inheritance.carries(key) {
        continue;
      }
      let length = fix_branch_length(self.total_length, branch_lengths[&key]);
      let exp_qt = gtr.expQt(length) + SUPERTINY_NUMBER;
      let back = &backward[&key];
      let observed = visit_edge_profiles(back, &forward[&key], |pair| {
        sums.add_site(pair.count.to_f64_exact(), pair.outside, pair.subtree, &exp_qt, length);
      })?;
      let expected = self.edge_effective_length(graph, key)?;
      if observed != expected {
        return make_internal_error!("Edge {key} covers {observed} sites, expected {expected}");
      }
    }
    let schedule = GraphSchedule::new(graph)?;
    let mut root_state = Array1::zeros(n_states);
    for (key, node) in node_states {
      let origins = self
        .inheritance
        .parent(&schedule, key)
        .map(|(_, _, edge)| &backward[&edge].origins);
      if origins.is_some_and(Vec::is_empty) {
        continue;
      }
      let starts_here = |pos| origins.is_none_or(|ranges| range_contains(ranges, pos));
      for (&pos, posterior) in &node.profile.variable {
        if starts_here(pos) {
          add_root_profile(&mut root_state, posterior.dis, 1.0);
        }
      }
      // Insertion boundaries are retained in the forward layout even when
      // the posterior happens to equal the default profile.
      let groups = node
        .profile
        .partial
        .iter()
        .filter(|group| starts_here(group.ranges[0].0));
      for fixed in node
        .profile
        .fixed
        .iter()
        .filter(|_| origins.is_none())
        .chain(groups.flat_map(|g| g.fixed.iter()))
      {
        add_root_profile(&mut root_state, &fixed.dis, fixed.count.to_f64_exact());
      }
    }
    Ok(sums.finish(root_state))
  }
}

fn add_root_profile(root_state: &mut Array1<f64>, profile: &[f64], weight: f64) {
  let profile = aview1(profile);
  if is_profile_informative(profile, root_state.len())
    && let Some(index) = most_likely_state(&profile)
  {
    root_state[index] += weight;
  }
}
