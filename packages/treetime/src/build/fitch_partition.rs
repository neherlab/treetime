use crate::alphabet::alphabet::Alphabet;
use crate::build::query::Query;
use crate::build::samples::Samples;
use crate::cancel::Cancel;
use crate::make_internal_report;
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::fitch::passes::{BackwardRanges, backward_ranges, create_fitch_partition};
use crate::partition::storage::sparse::{FitchNodeData, FitchSeqDistribution, FitchSeqInfo, SparseEdgeObs};
use crate::seq::alignment::NodeSeqInput;
use crate::seq::composition::Composition;
use crate::seq::indel::resolve_indels_forward;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::Itertools;
use maplit::btreemap;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq, seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

/// The Fitch partition of `graph`, a tree whose leaves `names` names after `samples`, with every node sequence empty
/// but the root's: the partition the Fitch passes build from the alignment, without its node sequences.
///
/// Fitch decides the substitutions and the gap state of each column on its own, so the passes run on the columns
/// where a sample differs from the reference only. At every other column the observed leaves share the reference
/// state, and no substitution falls there. The ranges of the nodes come from the backward pass over the ranges of
/// the samples, and the compositions and indels from a depth-first walk with one sequence, the final states of the
/// node it is at.
pub fn fitch_partition(
  samples: &Samples,
  graph: &Graph,
  names: &NodeNames,
  alphabet: &Alphabet,
  cancel: &dyn Cancel,
) -> Result<PartitionFitch, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let by_name: BTreeMap<&str, usize> = samples
    .names
    .iter()
    .enumerate()
    .map(|(sample, name)| (name.as_str(), sample))
    .collect();
  let leaves = schedule
    .leaves()
    .iter()
    .map(|&leaf| {
      let name = &names[leaf];
      let sample = by_name
        .get(name)
        .ok_or_else(|| make_internal_report!("Leaf {leaf} has the name '{name}' of no sample"))?;
      Ok((leaf, &samples.queries[*sample]))
    })
    .collect::<Result<NodeMap<&Query>, Report>>()?;
  let columns = leaves
    .values()
    .flat_map(|query| query.entries().iter().map(|&(pos, _)| pos))
    .sorted_unstable()
    .dedup()
    .collect_vec();
  let compressed = compressed_fitch(graph, &leaves, &columns, &samples.reference, alphabet, cancel)?;
  let walk = PartitionWalk {
    schedule: &schedule,
    alphabet,
    reference: &samples.reference,
    columns: &columns,
    compressed: &compressed,
    cancel,
  };
  let nodes = walk.backward(&leaves)?;
  let (nodes, edges) = walk.forward(nodes)?;
  Ok(PartitionFitch {
    alphabet: alphabet.clone(),
    length: samples.reference.len(),
    nodes,
    edges,
    inheritance: Inheritance::ALL,
  })
}

/// The Fitch partition of `graph` over `columns` alone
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
  compressed: &'a PartitionFitch,
  cancel: &'a dyn Cancel,
}

impl PartitionWalk<'_> {
  /// The ranges of every node: those of its sample at a leaf, and those the Fitch backward pass gives an internal node
  fn backward(&self, leaves: &NodeMap<&Query>) -> Result<NodeMap<FitchNodeData>, Report> {
    let length = self.reference.len();
    let mut nodes: NodeMap<FitchNodeData> = NodeMap::new();
    for &key in self.schedule.preorder().iter().rev() {
      self.cancel.check()?;
      let seq = if let Some(query) = leaves.get(key) {
        FitchSeqInfo {
          unknown: range_difference(query.missing(), query.gaps()),
          gaps: query.gaps().to_vec(),
          non_char: query.missing().to_vec(),
          composition: Composition::new(self.alphabet),
          sequence: seq![],
          fitch: FitchSeqDistribution {
            variable: self.expand(&self.compressed_node(key)?.fitch.variable),
            variable_indel: BTreeSet::default(),
            chosen_state: btreemap! {},
          },
        }
      } else {
        let children = self
          .schedule
          .children(key)
          .iter()
          .map(|&(child, _)| &nodes[&child].seq)
          .collect_vec();
        let BackwardRanges {
          unknown,
          gaps,
          non_char,
          variable_indel,
        } = backward_ranges(&children, length);
        FitchSeqInfo {
          unknown,
          gaps,
          non_char,
          composition: Composition::new(self.alphabet),
          sequence: seq![],
          fitch: FitchSeqDistribution {
            variable: btreemap! {},
            variable_indel,
            chosen_state: btreemap! {},
          },
        }
      };
      nodes.insert(key, FitchNodeData { seq });
    }
    Ok(nodes)
  }

  /// The forward pass, depth first with one sequence: entering a node writes the states in which it differs from its
  /// parent, and leaving it restores them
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
      node.seq.fitch.chosen_state = self.expand(&self.compressed_node(key)?.fitch.chosen_state);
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
    for &(start, end) in &seq.gaps {
      states[start..end].fill(self.alphabet.gap());
    }
    for &(start, end) in &seq.unknown {
      states[start..end].fill(self.alphabet.unknown());
    }
    seq.composition = Composition::with_seq(states.as_slice(), self.alphabet);
    seq.sequence = states.clone();
    Ok(())
  }

  /// Turn `states` from the final states of the parent into those of the node, and return the states it overwrote and
  /// the substitutions and indels of the edge above the node. The gaps and unknown states of the node are written only
  /// if `fill`.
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
      if !range_contains(&seq.non_char, pos) {
        write(states, pos, state);
      }
    }
    for (start, end) in range_difference(&parent.gaps, &seq.non_char) {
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
    seq.composition = parent.composition.clone();
    for sub in &subs {
      seq.composition.add_sub(sub);
    }

    // Outside its own gaps the node holds its own states and inside them its parent's, so one sequence serves as both
    let (indels, gaps) = resolve_indels_forward(
      &seq.fitch.variable_indel,
      &seq.gaps,
      &seq.non_char,
      &parent.gaps,
      states,
      states,
    );
    seq.gaps = gaps;
    seq.non_char = range_union(&[seq.non_char.clone(), seq.gaps.clone()]);
    for indel in &indels {
      seq.composition.add_indel(indel);
    }
    for &(start, end) in &seq.unknown {
      for pos in start..end {
        seq.composition.adjust_count(states[pos], -1);
      }
      seq
        .composition
        .adjust_count(self.alphabet.unknown(), isize::try_from(end - start)?);
    }

    if fill {
      for &(start, end) in &seq.gaps {
        for pos in start..end {
          write(states, pos, self.alphabet.gap());
        }
      }
      for &(start, end) in &seq.unknown {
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

  /// A map over compressed columns, keyed by alignment positions instead
  fn expand<T: Copy>(&self, compressed: &BTreeMap<usize, T>) -> BTreeMap<usize, T> {
    compressed
      .iter()
      .map(|(&column, &value)| (self.columns[column], value))
      .collect()
  }
}
