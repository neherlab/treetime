use crate::alphabet::alphabet::Alphabet;
use crate::build::fitch_partition::fitch_partition;
use crate::build::samples::Samples;
use crate::cancel::Cancel;
use crate::error::input_error;
use crate::gtr::get_gtr::{GtrModel, GtrModelName};
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::fitch::passes::create_inherited_fitch_partition;
use crate::partition::resolve::{
  AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RuleResolution, RunDefaults, resolve_rules,
};
use crate::partition::share::ShareGroup;
use crate::seq::alignment::{NodeSeqInput, SequenceSource};
use eyre::Report;
use itertools::{Itertools, izip};
use std::iter::repeat_with;
use std::path::PathBuf;
use std::sync::Arc;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::scope::Inheritance;
use treetime_utils::fmt::string::counted;
use treetime_utils::{make_internal_error, make_internal_report};

#[derive(Clone, Debug)]
pub struct SequenceInput {
  pub alignments: Vec<SequenceSource>,
  pub partitions: Vec<PartitionPlan>,
  pub share_groups: Vec<ShareGroup>,
}

impl SequenceInput {
  pub fn whole_alignments(alignments: Vec<SequenceSource>, model: &GtrModel) -> Result<Self, Report> {
    let items = izip!(1.., &alignments)
      .map(|(number, alignment)| AlignmentRules {
        alignment: AlignmentLabel { number, name: None },
        length: alignment.length,
        coding: None,
        rules: None,
      })
      .collect_vec();
    let RuleResolution { partitions, .. } = resolve_rules(
      &items,
      &RunDefaults {
        model: model.clone(),
        alphabet: alignments.first().map(|alignment| alignment.alphabet.name()),
      },
    )?;
    Ok(Self {
      alignments,
      partitions,
      share_groups: vec![],
    })
  }

  pub fn is_empty(&self) -> bool {
    self.alignments.is_empty()
  }

  pub fn total_length(&self) -> usize {
    self.alignments.iter().map(|alignment| alignment.length).sum()
  }

  pub(crate) fn has_inferred_model(&self) -> bool {
    self.partitions.iter().any(|plan| plan.model.is_infer())
  }

  pub(crate) fn split(self) -> Result<SplitInput, Report> {
    let (layouts, models): (Vec<_>, Vec<_>) = self
      .partitions
      .into_iter()
      .map(|PartitionPlan { layout, model }| (layout, model))
      .unzip();
    let SplitAlignments { alignments, partitions } = split_alignments(self.alignments, layouts)?;
    let partitions = izip!(partitions, models)
      .map(|(data, model)| SplitPartition { data, model })
      .collect();
    Ok(SplitInput {
      alignments,
      partitions,
      share_groups: self.share_groups,
    })
  }
}

pub(crate) fn split_alignments(
  alignments: Vec<SequenceSource>,
  layouts: Vec<PartitionLayout>,
) -> Result<SplitAlignments, Report> {
  let n_partitions = layouts.len();
  let mut groups = alignments.iter().map(|_| vec![]).collect_vec();
  for (index, layout) in layouts.into_iter().enumerate() {
    let Some(group) = layout.alignment.checked_sub(1).and_then(|i| groups.get_mut(i)) else {
      return make_internal_error!(
        "{} belongs to alignment {}, but the run has {}",
        layout.label(),
        layout.alignment,
        counted(alignments.len(), "alignment")
      );
    };
    group.push((index, layout));
  }
  let mut partitions = repeat_with(|| None).take(n_partitions).collect_vec();
  let alignments = izip!(1.., alignments, groups)
    .map(|(number, source, group)| {
      let SequenceSource {
        path,
        alphabet,
        length,
        nodes,
        mask,
        samples,
      } = source;
      let leaves = leaf_input(&alphabet, length, nodes, samples)?;
      for (index, data) in split_alignment(&alphabet, length, leaves, group)? {
        partitions[index] = Some(data);
      }
      Ok(AlignmentInfo {
        number,
        path,
        alphabet,
        length,
        mask,
      })
    })
    .collect::<Result<Vec<_>, Report>>()?;
  let partitions = partitions
    .into_iter()
    .map(|data| data.ok_or_else(|| make_internal_report!("A partition layout was not split from its alignment")))
    .try_collect()?;
  Ok(SplitAlignments { alignments, partitions })
}

pub(crate) struct SplitInput {
  pub(crate) alignments: Vec<AlignmentInfo>,
  pub(crate) partitions: Vec<SplitPartition>,
  pub(crate) share_groups: Vec<ShareGroup>,
}

impl SplitInput {
  pub(crate) fn model_names(&self) -> Vec<GtrModelName> {
    self.partitions.iter().map(|partition| partition.model.name()).collect()
  }
}

pub(crate) struct SplitPartition {
  pub(crate) data: PartitionData,
  pub(crate) model: GtrModel,
}

pub(crate) struct SplitAlignments {
  pub(crate) alignments: Vec<AlignmentInfo>,
  pub(crate) partitions: Vec<PartitionData>,
}

#[derive(Clone, Debug)]
pub(crate) struct AlignmentInfo {
  pub(crate) number: usize,
  pub(crate) path: PathBuf,
  pub(crate) alphabet: Alphabet,
  pub(crate) length: usize,
  pub(crate) mask: Vec<bool>,
}

fn leaf_input(
  alphabet: &Alphabet,
  length: usize,
  nodes: NodeMap<NodeSeqInput>,
  samples: Option<Arc<Samples>>,
) -> Result<LeafInput, Report> {
  let Some(samples) = samples else {
    return Ok(LeafInput::Sequences(nodes));
  };
  if let Some(node) = nodes.values().find(|node| node.seq.is_some()) {
    return Err(input_error(format!(
      "The alignment gives both encoded samples and the sequence of '{}': give each leaf one source",
      node.name
    )));
  }
  if samples.alphabet.name() != alphabet.name() || samples.length() != length {
    return Err(input_error(format!(
      "The encoded samples have {} of alphabet '{}', but their alignment has {} of alphabet '{}'",
      counted(samples.length(), "site"),
      samples.alphabet.name(),
      counted(length, "site"),
      alphabet.name()
    )));
  }
  Ok(LeafInput::Samples(EncodedLeaves {
    nodes,
    samples,
    columns: None,
  }))
}

fn split_alignment(
  alphabet: &Alphabet,
  length: usize,
  leaves: LeafInput,
  mut group: Vec<(usize, PartitionLayout)>,
) -> Result<Vec<(usize, PartitionData)>, Report> {
  if let Some(layout) = group
    .iter()
    .map(|(_, layout)| layout)
    .find(|layout| layout.columns.iter().any(|&column| column >= length))
  {
    return make_internal_error!(
      "{} has a column outside its alignment of {}",
      layout.label(),
      counted(length, "site")
    );
  }
  if let [(_, layout)] = group.as_slice()
    && layout.covers(length)
  {
    let (index, layout) = group.remove(0);
    let alphabet = alphabet.clone();
    return Ok(vec![(
      index,
      PartitionData {
        layout,
        alphabet,
        leaves,
      },
    )]);
  }
  let nodes = match leaves {
    LeafInput::Sequences(nodes) => nodes,
    LeafInput::Samples(EncodedLeaves { nodes, samples, .. }) => {
      return Ok(
        group
          .into_iter()
          .map(|(index, layout)| {
            let leaves = LeafInput::Samples(EncodedLeaves {
              nodes: nodes.clone(),
              samples: Arc::clone(&samples),
              columns: Some(layout.columns.clone()),
            });
            let alphabet = alphabet.clone();
            (
              index,
              PartitionData {
                layout,
                alphabet,
                leaves,
              },
            )
          })
          .collect(),
      );
    },
  };
  let mut parts = group
    .into_iter()
    .map(|(index, layout)| (index, layout, NodeMap::new()))
    .collect_vec();
  for (key, NodeSeqInput { name, seq }) in nodes {
    if let Some(seq) = &seq
      && seq.len() != length
    {
      return make_internal_error!(
        "The sequence of '{name}' has {}, but its alignment has {}",
        counted(seq.len(), "site"),
        counted(length, "site")
      );
    }
    for (_, layout, part_nodes) in &mut parts {
      let seq = seq
        .as_ref()
        .map(|seq| layout.columns.iter().map(|&column| seq[column]).collect());
      part_nodes.insert(
        key,
        NodeSeqInput {
          name: name.clone(),
          seq,
        },
      );
    }
  }
  Ok(
    parts
      .into_iter()
      .map(|(index, layout, nodes)| {
        let alphabet = alphabet.clone();
        (
          index,
          PartitionData {
            layout,
            alphabet,
            leaves: LeafInput::Sequences(nodes),
          },
        )
      })
      .collect(),
  )
}

pub(crate) struct PartitionData {
  pub(crate) layout: PartitionLayout,
  pub(crate) alphabet: Alphabet,
  pub(crate) leaves: LeafInput,
}

pub(crate) enum LeafInput {
  Sequences(NodeMap<NodeSeqInput>),
  Samples(EncodedLeaves),
}

impl LeafInput {
  pub(crate) fn sequences(self, graph: &Graph) -> Result<NodeMap<NodeSeqInput>, Report> {
    match self {
      Self::Sequences(nodes) => Ok(nodes),
      Self::Samples(EncodedLeaves {
        nodes,
        samples,
        columns,
      }) => samples.leaf_sequences(graph, nodes, columns.as_deref()),
    }
  }

  pub(crate) fn fitch(
    self,
    graph: &Graph,
    inheritance: Inheritance,
    alphabet: Alphabet,
    cancel: &dyn Cancel,
  ) -> Result<PartitionFitch, Report> {
    match self {
      Self::Samples(EncodedLeaves {
        nodes,
        samples,
        columns,
      }) if inheritance.is_all() => fitch_partition(&samples, columns.as_deref(), graph, &nodes, cancel),
      leaves @ (Self::Sequences(_) | Self::Samples(_)) => {
        let nodes = leaves.sequences(graph)?;
        create_inherited_fitch_partition(graph, inheritance, alphabet, nodes, cancel)
      },
    }
  }
}

pub(crate) struct EncodedLeaves {
  nodes: NodeMap<NodeSeqInput>,
  samples: Arc<Samples>,
  columns: Option<Vec<usize>>,
}
