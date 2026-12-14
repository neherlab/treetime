use crate::annotated_graph::{AnnotatedTreeView, TreeSequences};
use crate::tree_build_record::tree_build_value;
use eyre::Report;
use itertools::Itertools;
use maplit::btreemap;
use std::collections::BTreeMap;
use std::path::Path;
use treetime::ancestral::mask::mask_to_string;
use treetime::build::build_tree::TreeBuildProvenance;
use treetime::seq::mutation::{MutationEvent, PositionBase, mutation_strings, site_mutations};
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::io::json::{JsonPretty, json_write_file};
use treetime_utils::{make_internal_error, make_internal_report};
use util_augur_node_data_json::{
  AugurNodeDataJsonAncestral, AugurNodeDataJsonAncestralMeta, AugurNodeDataJsonAncestralNode,
  AugurNodeDataJsonAnnotationEntry, AugurNodeDataJsonAnnotations, AugurNodeDataJsonGeneratedBy,
};

pub fn write_augur_node_data_ancestral(
  tree: &AnnotatedTreeView<'_>,
  sequences: AncestralNodeSequences<'_>,
  path: &Path,
) -> Result<(), Report> {
  json_write_file(
    path,
    &build_augur_node_data_ancestral(tree, sequences)?,
    JsonPretty(true),
  )
}

pub fn build_augur_node_data_ancestral(
  tree: &AnnotatedTreeView<'_>,
  sequences: AncestralNodeSequences<'_>,
) -> Result<AugurNodeDataJsonAncestral, Report> {
  let graph = tree.graph();
  let facts = graph
    .sequences
    .as_ref()
    .ok_or_else(|| make_internal_report!("Ancestral node data requires reconstructed sequences"))?;
  let AncestralNodeSequences {
    mut node_sequences,
    alignment_length,
    ambiguous_char,
    mask,
    tree_build,
  } = sequences;
  let masked_positions = mask.iter().positions(|&masked| masked).collect_vec();
  let amino_acids = facts.amino_acids.as_ref();

  let mut nodes = BTreeMap::new();
  for node in graph.graph.get_nodes() {
    let key = node.key();
    let sequence = node_sequences
      .as_mut()
      .map(|node_sequences| {
        let Some(mut sequence) = node_sequences.remove(key) else {
          return make_internal_error!("Augur node data: no sequence for node {key}");
        };
        let length = sequence.len();
        for &pos in masked_positions.iter().take_while(|&&pos| pos < length) {
          sequence[pos] = ambiguous_char;
        }
        Ok(sequence.into_string())
      })
      .transpose()?;
    let aa_muts = amino_acids
      .and_then(|amino_acids| amino_acids.node_data.node_aa_mutations.get(key))
      .map(aa_mutation_strings)
      .transpose()?;
    let aa_sequences = (key == tree.tree().root())
      .then(|| amino_acids.map(|amino_acids| amino_acids.node_data.root_aa_sequences.clone()))
      .flatten()
      .filter(|sequences| !sequences.is_empty());
    nodes.insert(
      graph.names[key].to_owned(),
      AugurNodeDataJsonAncestralNode {
        muts: nucleotide_mutation_strings(tree, facts, mask, key)?,
        sequence,
        aa_muts,
        aa_sequences,
        other: BTreeMap::new(),
      },
    );
  }

  let mut annotations = AugurNodeDataJsonAnnotations {
    nuc: Some(AugurNodeDataJsonAnnotationEntry {
      start: Some(1),
      end: Some(i64::try_from(alignment_length)?),
      strand: Some("+".to_owned()),
      entry_type: Some("source".to_owned()),
      gene: None,
      segments: None,
      other: BTreeMap::new(),
    }),
    other: BTreeMap::new(),
  };
  let mut reference = btreemap! { "nuc".to_owned() => facts.root_sequence.as_str().to_owned() };
  if let Some(amino_acids) = amino_acids {
    annotations.other.extend(amino_acids.cdses.clone());
    reference.extend(amino_acids.node_data.reference.clone());
  }

  Ok(AugurNodeDataJsonAncestral {
    generated_by: Some(AugurNodeDataJsonGeneratedBy {
      program: "treetime".to_owned(),
      version: env!("CARGO_PKG_VERSION").to_owned(),
    }),
    tree_build: tree_build_value(tree_build)?,
    metadata: AugurNodeDataJsonAncestralMeta {
      annotations: Some(annotations),
      reference: Some(reference),
      mask: Some(mask_to_string(mask)),
      other: BTreeMap::new(),
    },
    nodes,
  })
}

pub struct AncestralNodeSequences<'a> {
  pub node_sequences: Option<NodeMap<Seq>>,
  pub alignment_length: usize,
  pub ambiguous_char: AsciiChar,
  pub mask: &'a [bool],
  pub tree_build: Option<&'a TreeBuildProvenance>,
}

fn nucleotide_mutation_strings(
  tree: &AnnotatedTreeView<'_>,
  facts: &TreeSequences<'_>,
  mask: &[bool],
  key: GraphNodeKey,
) -> Result<Vec<String>, Report> {
  let Some((_, edge_key)) = tree.tree().parent(key) else {
    return Ok(vec![]);
  };
  site_mutations(facts.edge_mutations[&edge_key].iter().map(|mutation| &mutation.event))
    .iter()
    .filter(|site| !mask[site.pos()])
    .map(|site| site.label(PositionBase::One))
    .collect()
}

fn aa_mutation_strings(tracks: &BTreeMap<String, Vec<MutationEvent>>) -> Result<BTreeMap<String, Vec<String>>, Report> {
  tracks
    .iter()
    .map(|(cds, events)| Ok((cds.clone(), mutation_strings(events, PositionBase::One)?)))
    .collect()
}
