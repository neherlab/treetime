use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates};
use crate::partition::marginal::sparse::reconstruct::{LeafDowns, imputed_mode, leaf_posterior};
use crate::partition::storage::sparse::SparseNodeState;
use crate::seq::mutation::{EdgeCalls, Mutation, MutationTrack, Sub};
use eyre::Report;
use itertools::Itertools;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_union::range_union;

pub(crate) fn sparse_edge_mutations(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  downs: LeafDowns<'_>,
  impute: bool,
  report_unknown: bool,
  track: &MutationTrack,
) -> Result<EdgeMap<Vec<Mutation>>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = &partition.inheritance;
  inheritance.require_one_parent(&schedule)?;
  let states = PathStates::new(partition, &schedule)?;
  let alphabet = &partition.alphabet;
  let edges = schedule
    .preorder()
    .iter()
    .filter_map(|&key| {
      inheritance
        .parent(&schedule, key)
        .map(|(_, parent_key, edge_key)| (key, (parent_key, edge_key)))
    })
    .collect_vec();
  edges
    .into_par_iter()
    .map(|(child_key, (parent_key, edge_key))| {
      let parent = &downs.node_states[&parent_key];
      let child = &downs.node_states[&child_key];
      let obs = &partition.obs_nodes[&child_key];
      let edge = &partition.obs_edges[&edge_key];
      let leaf = graph.get_node(child_key).is_some_and(|node| node.is_leaf());

      // Only edge events and posterior overrides can separate the two sequences.
      // Insertions and deletions are reported independently of substitutions.
      let mut ranges = edge.fitch_subs().iter().map(|s| (s.pos(), s.pos() + 1)).collect_vec();
      append_overrides(parent, &mut ranges, alphabet);
      if leaf {
        ranges.extend(obs.fitch.variable.keys().map(|&pos| (pos, pos + 1)));
        if report_unknown || impute {
          ranges.extend_from_slice(&obs.unknown);
        }
      } else {
        append_overrides(child, &mut ranges, alphabet);
      }
      let ranges = range_union(&[ranges]);
      let mut calls = EdgeCalls::new(track, leaf.then(|| alphabet.unknown()));
      let mut status = Ok(());
      states
        .inherited(parent_key)
        .for_each_state(&ranges, &mut |pos, reference| {
          if reference == alphabet.gap() {
            return;
          }
          let state = states.child_state(edge_key, pos, reference);
          if state == alphabet.gap() {
            return;
          }
          let from = parent.map_state(pos, reference, alphabet);
          let to = if leaf {
            let ambiguous = obs.fitch.variable.get(&pos);
            let unknown = range_contains(&obs.unknown, pos);
            let observed = ambiguous.map_or_else(
              || if unknown { alphabet.unknown() } else { state },
              |&set| alphabet.set_to_char(set),
            );
            if impute && (unknown || ambiguous.is_some()) {
              let down = &downs.forward[&edge_key].msg_from_parent;
              imputed_mode(
                observed,
                leaf_posterior(observed, pos, (down, child), reference, alphabet),
                alphabet,
              )
            } else {
              observed
            }
          } else {
            child.map_state(pos, state, alphabet)
          };
          if from != to && !(leaf && !report_unknown && to == alphabet.unknown()) {
            match Sub::new(from, pos, to) {
              Ok(sub) => calls.push(sub),
              Err(err) => status = Err(err),
            }
          }
        });
      status?;
      let mutations = calls.finish(&edge.indels)?;
      Ok((edge_key, mutations))
    })
    .collect()
}

fn append_overrides(
  node: &SparseNodeState,
  ranges: &mut Vec<(usize, usize)>,
  alphabet: &crate::alphabet::alphabet::Alphabet,
) {
  ranges.extend(
    node
      .profile
      .variable
      .keys()
      .chain(node.outside.variable.keys())
      .map(|&pos| (pos, pos + 1)),
  );
  ranges.extend(node.map_changes.iter().map(|s| (s.pos(), s.pos() + 1)));
  for group in node.outside.groups.iter() {
    if group.fixed.iter().any(|p| p.mode(alphabet) != p.state) {
      ranges.extend_from_slice(&group.ranges);
    }
  }
}
