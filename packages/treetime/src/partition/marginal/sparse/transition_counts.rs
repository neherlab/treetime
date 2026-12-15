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
      let observed = visit_edge_profiles(back, &forward[&key], &self.obs_edges[&key], |pair| {
        sums.add_site(pair.count.to_f64_exact(), pair.outside, pair.subtree, &exp_qt, length);
      })?;
      let missing: usize = back.child_no_data.iter().map(|&(start, end)| end - start).sum();
      if observed + missing != self.length {
        return make_internal_error!(
          "Edge {key} covers {observed} observed and {missing} missing sites of {}",
          self.length
        );
      }
    }
    let schedule = GraphSchedule::new(graph)?;
    let mut root_state = Array1::zeros(n_states);
    for root_key in self.inheritance.roots(&schedule) {
      let root = &node_states[&root_key];
      // Outside profiles at a root are the prior at completely unobserved sites.
      for (_, posterior) in &root.profile.variable {
        add_root_profile(&mut root_state, posterior.dis, 1.0);
      }
      for fixed in root
        .profile
        .fixed
        .iter()
        .chain(root.profile.partial.iter().flat_map(|group| group.fixed.iter()))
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
