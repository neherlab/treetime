use crate::alphabet::alphabet::Alphabet;
use crate::build::query::Query;
use crate::build::samples::Samples;
use crate::cancel::Cancel;
use crate::make_internal_report;
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::fitch::passes::{BackwardRanges, backward_ranges, create_fitch_partition};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{
  FitchNodeData, FitchSeqDistribution, FitchSeqInfo, SparseEdgeObs, SparseNodeObs,
};
use crate::seq::alignment::NodeSeqInput;
use crate::seq::composition::Composition;
use crate::seq::indel::resolve_indels_forward;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::Itertools;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq, seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;

pub(crate) fn fitch_partition(
  samples: &Samples,
  subset: Option<&[usize]>,
  graph: &Graph,
  nodes: &NodeMap<NodeSeqInput>,
  cancel: &dyn Cancel,
) -> Result<PartitionFitch, Report> {
  let alphabet: &Alphabet = &samples.alphabet;
  let schedule = GraphSchedule::new(graph)?;
  let leaves = samples
    .leaf_samples(graph, nodes)?
    .into_iter()
    .map(|(leaf, sample)| (leaf, &samples.queries[sample]))
    .collect::<NodeMap<&Query>>();

  let orig_len = samples.reference.len();
  let (reference, orig_columns, proj_columns) = if let Some(part_cols) = subset {
    let mut orig_to_proj = vec![usize::MAX; orig_len];
    let mut prev: Option<usize> = None;
    for (proj_idx, &orig_col) in part_cols.iter().enumerate() {
      if orig_col >= orig_len {
        return Err(make_internal_report!(
          "Subset column {orig_col} exceeds alignment length {orig_len}"
        ));
      }
      if prev.is_some_and(|p| orig_col <= p) {
        return Err(make_internal_report!(
          "Subset columns must be strictly ascending, but saw {orig_col} after {:?}",
          prev
        ));
      }
      prev = Some(orig_col);
      orig_to_proj[orig_col] = proj_idx;
    }
    let proj_ref: Seq = part_cols.iter().map(|&c| samples.reference[c]).collect();
    let orig_var = leaves
      .values()
      .flat_map(|query| query.entries().iter().map(|&(pos, _)| pos))
      .filter(|&pos| orig_to_proj[pos] != usize::MAX)
      .sorted_unstable()
      .dedup()
      .collect_vec();
    let proj_var = orig_var.iter().map(|&orig| orig_to_proj[orig]).collect_vec();
    (Cow::Owned(proj_ref), orig_var, proj_var)
  } else {
    let orig_var = leaves
      .values()
      .flat_map(|query| query.entries().iter().map(|&(pos, _)| pos))
      .sorted_unstable()
      .dedup()
      .collect_vec();
    (Cow::Borrowed(&samples.reference), orig_var.clone(), orig_var)
  };

  let compressed = compressed_fitch(graph, &leaves, &orig_columns, &samples.reference, alphabet, cancel)?;
  let walk = PartitionWalk {
    schedule: &schedule,
    alphabet,
    reference: &reference,
    columns: &proj_columns,
    subset,
    compressed: &compressed,
    cancel,
  };
  let nodes = walk.backward(&leaves)?;
  let (nodes, edges) = walk.forward(nodes)?;
  Ok(PartitionFitch {
    alphabet: alphabet.clone(),
    length: reference.len(),
    nodes,
    edges,
    inheritance: Inheritance::ALL,
  })
}

fn project_ranges(ranges: &[(usize, usize)], part_cols: &[usize]) -> Vec<(usize, usize)> {
  let mut out: Vec<(usize, usize)> = Vec::new();
  for &(start, end) in ranges {
    let p_start = part_cols.partition_point(|&c| c < start);
    let p_end = part_cols.partition_point(|&c| c < end);
    if p_start >= p_end {
      continue;
    }
    if let Some(last) = out.last_mut()
      && last.1 == p_start
    {
      last.1 = p_end;
    } else {
      out.push((p_start, p_end));
    }
  }
  out
}

fn compressed_fitch(
  graph: &Graph,
  leaves: &NodeMap<&Query>,
  columns: &[usize],
  reference: &Seq,
  alphabet: &Alphabet,
  cancel: &dyn Cancel,
) -> Result<PartitionFitch, Report> {
  let inputs = leaves
    .iter()
    .map(|(leaf, query)| {
      let seq = columns
        .iter()
        .map(|&pos| match query.states(pos, reference) {
          Some(states) => alphabet.ambiguity_char(states),
          None if range_contains(query.gaps(), pos) => alphabet.gap(),
          None => alphabet.unknown(),
        })
        .collect();
      let input = NodeSeqInput {
        name: leaf.to_string(),
        seq: Some(seq),
      };
      (leaf, input)
    })
    .collect();
  create_fitch_partition(graph, alphabet.clone(), inputs, cancel)
}

struct PartitionWalk<'a> {
  schedule: &'a GraphSchedule<'a>,
  alphabet: &'a Alphabet,
  reference: &'a Seq,
  columns: &'a [usize],
  subset: Option<&'a [usize]>,
  compressed: &'a PartitionFitch,
  cancel: &'a dyn Cancel,
}

impl PartitionWalk<'_> {
  fn backward(&self, leaves: &NodeMap<&Query>) -> Result<NodeMap<FitchNodeData>, Report> {
    let length = self.reference.len();
    let mut nodes: NodeMap<FitchNodeData> = NodeMap::new();
    for &key in self.schedule.preorder().iter().rev() {
      self.cancel.check()?;
      let seq = if let Some(query) = leaves.get(key) {
        let (unknown, gaps) = match self.subset {
          Some(part_cols) => {
            let missing = project_ranges(query.missing(), part_cols);
            let gaps = project_ranges(query.gaps(), part_cols);
            (range_difference(&missing, &gaps), gaps)
          },
          None => (range_difference(query.missing(), query.gaps()), query.gaps().to_vec()),
        };
        FitchSeqInfo {
          obs: SparseNodeObs {
            ranges: ObservationRanges::new(unknown, gaps),
            composition: Composition::new(self.alphabet),
            fitch: FitchSeqDistribution {
              variable: self.expand(&self.compressed_node(key)?.obs.fitch.variable),
              ..Default::default()
            },
          },
          variable_indel: BTreeSet::default(),
          sequence: seq![],
        }
      } else {
        let children = self
          .schedule
          .children(key)
          .iter()
          .map(|&(child, _)| &nodes[&child].seq)
          .collect_vec();
        let BackwardRanges { ranges, variable_indel } = backward_ranges(&children, length);
        FitchSeqInfo {
          obs: SparseNodeObs {
            ranges,
            ..SparseNodeObs::empty(self.alphabet)
          },
          sequence: seq![],
          variable_indel,
        }
      };
      nodes.insert(key, FitchNodeData { seq });
    }
    Ok(nodes)
  }

  fn forward(
    &self,
    mut nodes: NodeMap<FitchNodeData>,
  ) -> Result<(NodeMap<FitchNodeData>, EdgeMap<SparseEdgeObs>), Report> {
    enum Step {
      Enter(GraphNodeKey, Option<(GraphNodeKey, GraphEdgeKey)>),
      Leave(Vec<(usize, AsciiChar)>),
    }
    let mut edges = EdgeMap::new();
    let mut states = self.reference.clone();
    let mut steps = self
      .schedule
      .preorder()
      .iter()
      .filter(|&&key| self.schedule.parents(key).is_empty())
      .map(|&root| Step::Enter(root, None))
      .collect_vec();
    while let Some(step) = steps.pop() {
      let (key, parent) = match step {
        Step::Enter(key, parent) => (key, parent),
        Step::Leave(written) => {
          for (pos, state) in written.into_iter().rev() {
            states[pos] = state;
          }
          continue;
        },
      };
      self.cancel.check()?;
      let mut node = nodes
        .remove(key)
        .ok_or_else(|| make_internal_report!("Fitch forward walk found no node {key}"))?;
      let children = self.schedule.children(key);
      if children.is_empty() {
        node.seq.obs.fitch.chosen_state = self.expand(&self.compressed_node(key)?.obs.fitch.chosen_state);
      }
      let written = match parent {
        None => {
          self.enter_root(key, &mut node.seq, &mut states)?;
          vec![]
        },
        Some((parent_key, edge_key)) => {
          let parent = &nodes
            .get(parent_key)
            .ok_or_else(|| make_internal_report!("Fitch forward walk reached node {key} before its parent"))?
            .seq;
          let (written, edge) =
            self.enter_child(key, edge_key, &mut node.seq, parent, &mut states, !children.is_empty())?;
          edges.insert(edge_key, edge);
          written
        },
      };
      node.seq.variable_indel.clear();
      nodes.insert(key, node);
      steps.push(Step::Leave(written));
      for &(child, edge) in children.iter().rev() {
        steps.push(Step::Enter(child, Some((key, edge))));
      }
    }
    Ok((nodes, edges))
  }

  fn enter_root(&self, key: GraphNodeKey, seq: &mut FitchSeqInfo, states: &mut Seq) -> Result<(), Report> {
    states.clone_from(self.reference);
    for (&pos, &state) in self.columns.iter().zip(self.compressed_node(key)?.sequence.iter()) {
      states[pos] = state;
    }
    for &(start, end) in &seq.obs.ranges.gaps {
      states[start..end].fill(self.alphabet.gap());
    }
    for &(start, end) in &seq.obs.ranges.unknown {
      states[start..end].fill(self.alphabet.unknown());
    }
    seq.obs.composition = Composition::with_seq(states.as_slice(), self.alphabet);
    seq.sequence = states.clone();
    Ok(())
  }

  fn enter_child(
    &self,
    key: GraphNodeKey,
    edge_key: GraphEdgeKey,
    seq: &mut FitchSeqInfo,
    parent: &FitchSeqInfo,
    states: &mut Seq,
    fill: bool,
  ) -> Result<(Vec<(usize, AsciiChar)>, SparseEdgeObs), Report> {
    let mut written = vec![];
    let mut write = |states: &mut Seq, pos: usize, state: AsciiChar| {
      if states[pos] != state {
        written.push((pos, states[pos]));
        states[pos] = state;
      }
    };

    let own = &self.compressed_node(key)?.sequence;
    for (&pos, &state) in self.columns.iter().zip(own.iter()) {
      if !range_contains(&seq.obs.ranges.non_char, pos) {
        write(states, pos, state);
      }
    }
    for (start, end) in range_difference(&parent.obs.ranges.gaps, &seq.obs.ranges.non_char) {
      for pos in start..end {
        if self.columns.binary_search(&pos).is_err() {
          write(states, pos, self.reference[pos]);
        }
      }
    }

    let subs = self
      .compressed
      .edges
      .get(edge_key)
      .ok_or_else(|| make_internal_report!("Compressed Fitch partition has no edge {edge_key}"))?
      .fitch_subs()
      .iter()
      .map(|sub| Sub::new(sub.reff(), self.columns[sub.pos()], sub.qry()))
      .collect::<Result<Vec<_>, Report>>()?;
    seq.obs.composition = parent.obs.composition.clone();
    for sub in &subs {
      seq.obs.composition.add_sub(sub);
    }

    let (indels, gaps) = resolve_indels_forward(
      &seq.variable_indel,
      &seq.obs.ranges.gaps,
      &seq.obs.ranges.non_char,
      &parent.obs.ranges.gaps,
      states,
      states,
    );
    seq.obs.ranges.set_gaps(gaps);
    for indel in &indels {
      seq.obs.composition.add_indel(indel);
    }
    for &(start, end) in &seq.obs.ranges.unknown {
      for pos in start..end {
        seq.obs.composition.adjust_count(states[pos], -1);
      }
      seq
        .obs
        .composition
        .adjust_count(self.alphabet.unknown(), isize::try_from(end - start)?);
    }

    if fill {
      for &(start, end) in &seq.obs.ranges.gaps {
        for pos in start..end {
          write(states, pos, self.alphabet.gap());
        }
      }
      for &(start, end) in &seq.obs.ranges.unknown {
        for pos in start..end {
          write(states, pos, self.alphabet.unknown());
        }
      }
    }

    let mut edge = SparseEdgeObs::default();
    edge.set_fitch_subs(subs);
    edge.indels = indels;
    Ok((written, edge))
  }

  fn compressed_node(&self, key: GraphNodeKey) -> Result<&FitchSeqInfo, Report> {
    Ok(
      &self
        .compressed
        .nodes
        .get(key)
        .ok_or_else(|| make_internal_report!("Compressed Fitch partition has no node {key}"))?
        .seq,
    )
  }

  fn expand<T: Copy>(&self, compressed: &BTreeMap<usize, T>) -> BTreeMap<usize, T> {
    compressed
      .iter()
      .map(|(&column, &value)| (self.columns[column], value))
      .collect()
  }
}
