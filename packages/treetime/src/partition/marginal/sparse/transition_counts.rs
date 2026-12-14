use crate::alphabet::alphabet::Alphabet;
use crate::constants::SUPERTINY_NUMBER;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{CountSums, MutationCounts, is_profile_informative};
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::posterior_states::most_likely_state;
use crate::partition::marginal::shared::update::TransitionCounts;
use crate::partition::marginal::sparse::globally_missing::SitePosterior;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::sequences::fitch_sequence;
use crate::partition::storage::sparse::{
  SparseEdgeBackward, SparseEdgeForward, SparseNodeState, SparseSeqDistribution,
};
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, aview1};
use std::collections::BTreeMap;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::{make_internal_error, make_internal_report};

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
    let messages = SparseMessages {
      node_states,
      backward,
      forward,
    };
    add_sparse_edge_counts(
      &mut sums,
      self,
      gtr,
      graph,
      branch_lengths,
      &messages,
      &UnitWeights,
      1.0,
    )?;
    Ok(sums.finish(sparse_root_state(self, graph, node_states, n_states)?))
  }
}

struct UnitWeights;

impl SiteWeights for UnitWeights {
  fn site(&self, _pos: usize) -> f64 {
    1.0
  }

  fn fixed_groups(&self, groups: &[(AsciiChar, usize)], _group_of: &mut dyn FnMut(usize) -> Option<usize>) -> Vec<f64> {
    groups.iter().map(|&(_, count)| count.to_f64_exact()).collect()
  }
}

#[expect(
  clippy::too_many_arguments,
  reason = "the counter needs the model, the tree, the messages and the weights"
)]
pub(crate) fn add_sparse_edge_counts(
  sums: &mut CountSums,
  partition: &PartitionMarginalSparse,
  gtr: &GTR,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  messages: &SparseMessages<'_>,
  weights: &dyn SiteWeights,
  dwell_rate: f64,
) -> Result<(), Report> {
  let schedule = GraphSchedule::new(graph)?;
  for edge in graph.get_edges() {
    let edge_key = edge.key();
    if !partition.inheritance.carries(edge_key) {
      continue;
    }
    let branch_length = fix_branch_length(partition.total_length, branch_lengths[&edge_key]);
    let parent_sequence = fitch_sequence(partition, &schedule, messages.node_states, edge.source())?;
    let child_sequence = fitch_sequence(partition, &schedule, messages.node_states, edge.target())?;
    let edge_sites = EdgeSites {
      alphabet: &partition.alphabet,
      parent: &messages.node_states[&edge.source()],
      parent_sequence: &parent_sequence,
      child_sequence: &child_sequence,
      backward: &messages.backward[&edge_key],
      forward: &messages.forward[&edge_key],
      exp_qt: gtr.expQt(branch_length) + SUPERTINY_NUMBER,
      dwell_length: dwell_rate * branch_length,
      weights,
    };
    let n_sites = edge_sites.accumulate(sums)?;
    if n_sites != partition.length {
      return make_internal_error!(
        "The transition counts of edge {edge_key} covered {n_sites} of the {} sites of the partition",
        partition.length
      );
    }
  }
  Ok(())
}

pub(crate) struct SparseMessages<'a> {
  pub(crate) node_states: &'a NodeMap<SparseNodeState>,
  pub(crate) backward: &'a EdgeMap<SparseEdgeBackward>,
  pub(crate) forward: &'a EdgeMap<SparseEdgeForward>,
}

pub(crate) fn sparse_root_state(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  node_states: &NodeMap<SparseNodeState>,
  n_states: usize,
) -> Result<Array1<f64>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let mut root_state = Array1::zeros(n_states);
  for root_key in partition.inheritance.roots(&schedule) {
    let root = &node_states[&root_key];
    let missing = &root.globally_missing;
    for (_, posterior) in missing.merge_into(root.profile.variable.iter().map(|(&pos, var)| (pos, var))) {
      let profile = match posterior {
        SitePosterior::Explicit(site) => site.dis,
        SitePosterior::Equilibrium => missing.profile(),
      };
      add_root_profile(&mut root_state, profile, 1.0);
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
  Ok(root_state)
}

struct EdgeSites<'a> {
  alphabet: &'a Alphabet,
  parent: &'a SparseNodeState,
  parent_sequence: &'a Seq,
  child_sequence: &'a Seq,
  backward: &'a SparseEdgeBackward,
  forward: &'a SparseEdgeForward,
  exp_qt: Array2<f64>,
  dwell_length: f64,
  weights: &'a dyn SiteWeights,
}

impl EdgeSites<'_> {
  fn accumulate(&self, sums: &mut CountSums) -> Result<usize, Report> {
    let msg_to_child = &self.forward.msg_to_child;
    let msg_to_parent = &self.backward.msg_to_parent;
    let no_data = &self.backward.child_no_data;
    let uniform = vec![1.0; sums.n_states()];

    let variable = msg_to_child
      .variable
      .keys()
      .chain(msg_to_parent.variable.keys())
      .copied()
      .sorted_unstable()
      .dedup()
      .collect_vec();
    for &pos in &variable {
      let parent = match msg_to_child.variable.get(pos) {
        Some(site) => site.dis,
        None if range_contains(no_data, pos) => self.parent_posterior(pos)?,
        None => fixed_dis(msg_to_child, pos, self.canonical_state(self.parent_sequence, pos)?)?,
      };
      let child = match msg_to_parent.variable.get(pos) {
        Some(site) => site.dis,
        None if range_contains(no_data, pos) => &uniform,
        None => fixed_dis(msg_to_parent, pos, self.canonical_state(self.child_sequence, pos)?)?,
      };
      self.add(sums, self.weights.site(pos), parent, child);
    }

    let pairs = msg_to_child.fixed_pairs(msg_to_parent, |pos, _| self.child_sequence[pos]);
    let pairs = pairs.into_iter().filter(|pair| pair.count > 0).collect_vec();
    if let Some(fixed) = msg_to_child
      .fixed
      .iter()
      .find(|fixed| msg_to_parent.fixed.get(fixed.state).is_none())
    {
      return make_internal_error!(
        "The message to the parent has no fixed profile of state {}, which fixed sites of the message to the child hold",
        fixed.state
      );
    }
    let groups = pairs.iter().map(|pair| (pair.state, pair.count)).collect_vec();
    let mut no_data_cursor = RangeCursor::new(no_data);
    let group_weights = self.weights.fixed_groups(&groups, &mut |pos| {
      if variable.binary_search(&pos).is_ok() || no_data_cursor.contains(pos) {
        return None;
      }
      let state = self.parent_sequence[pos];
      SparseSeqDistribution::pair_of(&pairs, msg_to_child, msg_to_parent, pos, state)
    });
    for (pair, weight) in izip!(&pairs, group_weights) {
      self.add(sums, weight, pair.outside, pair.subtree);
    }
    let fixed_sites: usize = groups.iter().map(|&(_, count)| count).sum();

    let mut no_data_sites = 0;
    let mut missing_weight = 0.0;
    let mut fixed_posteriors = BTreeMap::<AsciiChar, f64>::new();
    for pos in no_data.iter().flat_map(|&(start, end)| start..end) {
      if variable.binary_search(&pos).is_ok() {
        continue;
      }
      no_data_sites += 1;
      let weight = self.weights.site(pos);
      if self.parent.globally_missing.contains(pos) {
        missing_weight += weight;
      } else if let Some(site) = self.parent.profile.variable.get(pos) {
        self.add(sums, weight, site.dis, &uniform);
      } else if let Some(posterior) = self.parent.outside_at(pos, self.parent_sequence[pos]) {
        self.add(sums, weight, posterior, &uniform);
      } else if let Some(group) = self.parent.profile.group_at(pos) {
        let state = self.canonical_state(self.parent_sequence, pos)?;
        let posterior = self.parent.profile.partial[group].fixed.get(state).ok_or_else(|| {
          make_internal_report!("The posterior has no profile of state {state} in the group of site {pos}")
        })?;
        self.add(sums, weight, &posterior.dis, &uniform);
      } else {
        *fixed_posteriors
          .entry(self.canonical_state(self.parent_sequence, pos)?)
          .or_default() += weight;
      }
    }
    if missing_weight > 0.0 {
      self.add(sums, missing_weight, self.parent.globally_missing.profile(), &uniform);
    }
    for (state, weight) in fixed_posteriors {
      self.add(sums, weight, &self.parent.profile.fixed[state].dis, &uniform);
    }

    Ok(variable.len() + fixed_sites + no_data_sites)
  }

  fn parent_posterior(&self, pos: usize) -> Result<&[f64], Report> {
    if self.parent.globally_missing.contains(pos) {
      return Ok(self.parent.globally_missing.profile());
    }
    if let Some(posterior) = self.parent.outside_at(pos, self.parent_sequence[pos]) {
      return Ok(posterior);
    }
    match self.parent.profile.variable.get(pos) {
      Some(site) => Ok(site.dis),
      None => fixed_dis(
        &self.parent.profile,
        pos,
        self.canonical_state(self.parent_sequence, pos)?,
      ),
    }
  }

  fn canonical_state(&self, sequence: &Seq, pos: usize) -> Result<AsciiChar, Report> {
    let state = sequence[pos];
    if self.alphabet.is_canonical(state) {
      Ok(state)
    } else {
      make_internal_error!("Site {pos} has neither a variable profile nor a canonical state, but '{state}'")
    }
  }

  fn add(&self, sums: &mut CountSums, weight: f64, parent: &[f64], child: &[f64]) {
    sums.add_site(weight, parent, child, &self.exp_qt, self.dwell_length);
  }
}

pub(crate) trait SiteWeights {
  fn site(&self, pos: usize) -> f64;

  fn fixed_groups(&self, groups: &[(AsciiChar, usize)], group_of: &mut dyn FnMut(usize) -> Option<usize>) -> Vec<f64>;
}

struct RangeCursor<'a> {
  ranges: &'a [(usize, usize)],
  index: usize,
}

impl<'a> RangeCursor<'a> {
  fn new(ranges: &'a [(usize, usize)]) -> Self {
    Self { ranges, index: 0 }
  }

  fn contains(&mut self, pos: usize) -> bool {
    while self.ranges.get(self.index).is_some_and(|&(_, end)| end <= pos) {
      self.index += 1;
    }
    self.ranges.get(self.index).is_some_and(|&(start, _)| start <= pos)
  }
}

fn fixed_dis(message: &SparseSeqDistribution, pos: usize, state: AsciiChar) -> Result<&[f64], Report> {
  message
    .fixed_at(pos, state)
    .map(|fixed| fixed.dis.as_slice())
    .ok_or_else(|| make_internal_report!("Site {pos} of state {state} has no shared profile"))
}

fn add_root_profile(root_state: &mut Array1<f64>, profile: &[f64], weight: f64) {
  let profile = aview1(profile);
  if is_profile_informative(profile, root_state.len())
    && let Some(index) = most_likely_state(&profile)
  {
    root_state[index] += weight;
  }
}
