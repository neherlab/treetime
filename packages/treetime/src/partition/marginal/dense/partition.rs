use crate::alphabet::alphabet::Alphabet;
use crate::constants::MIN_BRANCH_LENGTH_FRACTION;
use crate::make_report;
use crate::partition::marginal::posterior_states::{AmbiguityThreshold, most_likely_state};
use crate::partition::marginal::sample::{Resolve, SampleMode, resolve_profile};
use crate::partition::marginal::sequences::{inherit_calls, sample_internal_sequences};
use crate::partition::marginal::shared::data::DenseInputs;
use crate::partition::marginal::shared::pass::{IndexedKind, IndexedPartition};
use crate::partition::marginal::shared::update::MarginalEdges;
use crate::partition::storage::dense::{
  DenseEdgeBackward, DenseEdgeEstimate, DenseEdgeForward, DenseLeafObs, DenseNodeState,
};
use crate::seq::alignment::{NodeSeqInput, get_common_length_of_node_inputs};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::{Itertools, izip};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{Seq, seq};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_union::range_union;

#[derive(Clone, Debug)]
pub struct PartitionMarginalDense {
  pub(crate) inputs: DenseInputs,
  pub(crate) alphabet: Alphabet,
  pub(crate) length: usize,
  pub(crate) obs_leaves: NodeMap<DenseLeafObs>,
}

impl PartitionMarginalDense {
  pub(crate) fn new(alphabet: Alphabet, graph: &Graph, node_inputs: &NodeMap<NodeSeqInput>) -> Result<Self, Report> {
    let length = get_common_length_of_node_inputs(node_inputs)?;
    let obs_leaves = graph
      .get_leaves()
      .map(|leaf| {
        let leaf_key = leaf.key();
        let node = &node_inputs[&leaf_key];
        let seq = node
          .seq
          .as_ref()
          .ok_or_else(|| make_report!("Leaf sequence not found: '{}'", node.name))?;
        Ok((leaf_key, DenseLeafObs::new(seq, &alphabet)))
      })
      .collect::<Result<NodeMap<_>, Report>>()?;
    let min_branch_length = MIN_BRANCH_LENGTH_FRACTION / length.to_f64_exact();
    Ok(Self {
      inputs: DenseInputs {
        min_branch_length,
        filter_uninformative_root: true,
        inheritance: Inheritance::ALL,
      },
      alphabet,
      length,
      obs_leaves,
    })
  }

  #[must_use]
  pub(crate) fn with_inheritance(self, inheritance: Inheritance) -> Self {
    Self {
      inputs: DenseInputs {
        inheritance,
        ..self.inputs
      },
      ..self
    }
  }

  #[must_use]
  pub(crate) fn with_total_length(self, total_length: usize) -> Self {
    Self {
      inputs: DenseInputs {
        min_branch_length: MIN_BRANCH_LENGTH_FRACTION / total_length.to_f64_exact(),
        ..self.inputs
      },
      ..self
    }
  }

  pub(crate) fn edge_subs(
    &self,
    node_states: &NodeMap<DenseNodeState>,
    graph: &Graph,
    edge_key: GraphEdgeKey,
  ) -> Result<Vec<Sub>, Report> {
    let (parent_key, child_key) = graph.edge_endpoints(edge_key)?;
    let parent_non_char = &node_states[&parent_key].seq.ranges.non_char;
    let child_non_char = &node_states[&child_key].seq.ranges.non_char;

    let parent_profile = &node_states[&parent_key].profile.dis;
    let child_profile = &node_states[&child_key].profile.dis;
    let mut subs = Vec::new();

    for (pos, parent, child) in izip!(0..parent_profile.nrows(), parent_profile.rows(), child_profile.rows()) {
      let parent_state = self.alphabet.char(most_likely_state(&parent).unwrap_or(0));
      let child_state = self.alphabet.char(most_likely_state(&child).unwrap_or(0));
      if parent_state == child_state {
        continue;
      }
      if !self.alphabet.is_canonical(parent_state) || !self.alphabet.is_canonical(child_state) {
        continue;
      }
      if range_contains(parent_non_char, pos) || range_contains(child_non_char, pos) {
        continue;
      }

      subs.push(Sub::new(parent_state, pos, child_state)?);
    }

    Ok(subs)
  }

  pub(crate) fn edge_indels(&self, estimates: &EdgeMap<DenseEdgeEstimate>, edge_key: GraphEdgeKey) -> Vec<InDel> {
    estimates[&edge_key].indels.clone()
  }

  pub(crate) fn root_sequence(&self, node_states: &NodeMap<DenseNodeState>, graph: &Graph) -> Result<Seq, Report> {
    let schedule = GraphSchedule::new(graph)?;
    let root_key = self.inputs.inheritance.root(&schedule)?;
    self.node_sequence(graph, node_states, true, root_key)
  }

  pub(crate) fn edge_effective_length(
    &self,
    node_states: &NodeMap<DenseNodeState>,
    graph: &Graph,
    edge_key: GraphEdgeKey,
  ) -> Result<usize, Report> {
    let (parent_key, child_key) = graph.edge_endpoints(edge_key)?;
    let parent_non_char = &node_states[&parent_key].seq.ranges.non_char;
    let child_non_char = &node_states[&child_key].seq.ranges.non_char;

    let non_char_positions: usize = range_union(&[parent_non_char.clone(), child_non_char.clone()])
      .iter()
      .map(|(start, end)| end - start)
      .sum();

    Ok(self.length.saturating_sub(non_char_positions))
  }

  pub(crate) fn edge_indel_count(&self, estimates: &EdgeMap<DenseEdgeEstimate>, edge_key: GraphEdgeKey) -> usize {
    estimates[&edge_key].indels.len()
  }

  pub(crate) fn extract_ancestral_sequence(
    &self,
    node_states: &NodeMap<DenseNodeState>,
    node_key: GraphNodeKey,
  ) -> SeqOverlay {
    SeqOverlay::from(
      node_states
        .get(node_key)
        .map_or_else(|| seq! {}, |seq_info| seq_info.seq.sequence.clone()),
    )
  }

  pub(crate) fn node_sequence(
    &self,
    graph: &Graph,
    node_states: &NodeMap<DenseNodeState>,
    impute: bool,
    node_key: GraphNodeKey,
  ) -> Result<Seq, Report> {
    let node = &node_states[&node_key];
    let mut seq = node.seq.sequence.clone();
    if !impute || !graph.is_leaf(node_key) {
      return Ok(seq);
    }
    // The stored tip sequence is the observation. Restore the resolved
    // history only on the output copy, leaving the next pass unchanged.
    if !node.seq.ranges.unknown.is_empty() {
      let parent = self
        .inputs
        .inheritance
        .sole_parent(&GraphSchedule::new(graph)?, node_key)?
        .map(|(p, _)| &node_states[&p].seq.sequence);
      inherit_calls(&mut seq, parent, &node.seq.ranges.unknown, self.alphabet.unknown());
    }
    for &(start, end) in &node.seq.ranges.gaps {
      seq[start..end].fill(self.alphabet.gap());
    }
    for pos in self.imputed_positions(node) {
      if let Some(idx) = most_likely_state(&node.profile.dis.row(pos)) {
        seq[pos] = self.alphabet.char(idx);
      }
    }
    Ok(seq)
  }

  pub(crate) fn sample_sequences(
    &self,
    graph: &Graph,
    node_states: &NodeMap<DenseNodeState>,
    sample_mode: SampleMode,
    rng: &mut dyn rand::Rng,
  ) -> Result<NodeMap<Seq>, Report> {
    sample_internal_sequences(graph, &self.inputs.inheritance, sample_mode, |key, parent| {
      Ok(assign_sequence_sampled(
        &node_states[&key],
        &self.alphabet,
        &mut Resolve::Sample(&mut *rng),
        parent,
      ))
    })
  }

  pub(crate) fn node_ambiguity(
    &self,
    graph: &Graph,
    node_states: &NodeMap<DenseNodeState>,
    impute: bool,
    node_key: GraphNodeKey,
    threshold: AmbiguityThreshold,
  ) -> Result<AmbiguousSites, Report> {
    let node = &node_states[&node_key];
    let code = |pos| {
      threshold
        .ambiguity_char(&node.profile.dis.row(pos), &self.alphabet)
        .map(|c| (pos, c))
    };
    Ok(if !graph.is_leaf(node_key) {
      (0..node.profile.dis.nrows())
        .filter(|&pos| !range_contains(&node.seq.ranges.non_char, pos))
        .filter_map(code)
        .collect()
    } else if impute {
      self.imputed_positions(node).filter_map(code).collect()
    } else {
      AmbiguousSites::new()
    })
  }

  fn imputed_positions<'a>(&'a self, node: &'a DenseNodeState) -> impl Iterator<Item = usize> + 'a {
    node
      .seq
      .sequence
      .iter()
      .positions(|&ch| !self.alphabet.is_canonical(ch))
      .filter(|&pos| !range_contains(&node.seq.ranges.non_char, pos))
  }
}

impl IndexedPartition for PartitionMarginalDense {
  fn inputs(&self) -> &DenseInputs {
    &self.inputs
  }

  fn indexed_kind(&self) -> IndexedKind<'_> {
    IndexedKind::Dense {
      alphabet: &self.alphabet,
      length: self.length,
      leaves: &self.obs_leaves,
    }
  }
}

pub(crate) fn assign_sequence(node: &DenseNodeState, alphabet: &Alphabet, parent: Option<&Seq>) -> Seq {
  assign_sequence_sampled(node, alphabet, &mut Resolve::Argmax, parent)
}

fn assign_sequence_sampled(
  node: &DenseNodeState,
  alphabet: &Alphabet,
  resolve: &mut Resolve,
  parent: Option<&Seq>,
) -> Seq {
  let mut seq = seq! {};
  for (pos, row) in node.profile.dis.rows().into_iter().enumerate() {
    seq.push(if range_contains(&node.seq.ranges.non_char, pos) {
      alphabet.gap()
    } else {
      alphabet.char(resolve_profile(row, resolve))
    });
  }
  inherit_calls(&mut seq, parent, &node.seq.ranges.unknown, alphabet.unknown());
  seq
}

pub type DenseMarginalEdges = MarginalEdges<DenseEdgeBackward, DenseEdgeForward, DenseEdgeEstimate>;
