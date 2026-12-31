use crate::constants::SUPERTINY_NUMBER;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{CountSums, MutationCounts, is_profile_informative};
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::TransitionCounts;
use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::storage::composition_index::CompositionMode;
use crate::partition::storage::sparse::{SharedProfiles, SparseEdgeBackward, SparseEdgeForward, SparseNodeState};
use eyre::Report;
use ndarray::{Array1, aview1};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range_difference::range_difference;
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
    let schedule = GraphSchedule::new(graph)?;
    let composition = self.composition_index(&schedule)?;
    let n_states = gtr.pi().len();
    let mut sums = CountSums::new(n_states);
    for edge in graph.get_edges() {
      let key = edge.key();
      if !self.inheritance().carries(key) {
        continue;
      }
      let (parent, child) = graph.edge_endpoints(key)?;
      let length = fix_branch_length(self.total_length, branch_lengths[&key]);
      let exp_qt = gtr.expQt(length) + SUPERTINY_NUMBER;
      let back = &backward[&key];
      let observed = visit_edge_profiles(
        &composition,
        &self.alphabet,
        self.length,
        parent,
        child,
        back,
        &forward[&key],
        &self.obs_edges()[&key],
        gtr.pi(),
        |pair| {
          sums.add_site(pair.count.to_f64_exact(), &pair.outside, pair.subtree, &exp_qt, length);
        },
      )?;
      let missing: usize = back.child_no_data.iter().map(|&(start, end)| end - start).sum();
      if observed + missing != self.length {
        return make_internal_error!(
          "Edge {key} covers {observed} observed and {missing} missing sites of {}",
          self.length
        );
      }
    }
    let mut root_state = Array1::zeros(n_states);
    for root_key in self.inheritance().roots(&schedule) {
      let root = &node_states[&root_key];
      let mut listed = Vec::with_capacity(root.profile.variable.len());
      for (&pos, posterior) in &root.profile.variable {
        listed.push(pos);
        add_root_profile(&mut root_state, posterior.dis, 1.0);
      }
      let domain = if self.length == 0 {
        vec![]
      } else {
        range_difference(&[(0, self.length)], &root.no_data)
      };
      let (default_ranges, table_ranges) = root.profile.shared.ranged.partition_domain(&domain);
      let mut add_piece = |ranges: &[(usize, usize)], profiles: &SharedProfiles| -> Result<(), Report> {
        if ranges.is_empty() {
          return Ok(());
        }
        let counts = composition.count_ranges_clamped(root_key, CompositionMode::Ancestral, ranges, &listed)?;
        for (state, count) in self.alphabet.canonical().zip(counts) {
          if count > 0
            && let Some(fixed) = profiles.get(state)
          {
            add_root_profile(&mut root_state, &fixed.dis, count.to_f64_exact());
          }
        }
        Ok(())
      };
      add_piece(&default_ranges, &root.profile.shared.default)?;
      for (id, ranges) in &table_ranges {
        add_piece(ranges, root.profile.shared.ranged.profile(*id))?;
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
