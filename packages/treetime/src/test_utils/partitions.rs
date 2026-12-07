use crate::gtr::gamma::NO_RATE_VARIATION;
use crate::gtr::get_gtr::GtrModel;
use crate::partition::create::Representation;
use crate::partition::resolve::{PartitionEntry, resolve_partitions};
use crate::partition::set::{PartitionSet, build_partition_set};
use crate::partition::sites::SiteRange;
use crate::partition::split::{SequenceInput, SplitInput};
use crate::progress::NoopProgress;
use crate::seq::alignment::SequenceSource;
use eyre::Report;
use itertools::Itertools;
use std::num::NonZeroUsize;
use std::str::FromStr;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_utils::make_internal_error;

pub(crate) fn codon_positions_input(
  alignments: Vec<SequenceSource>,
  model: &GtrModel,
) -> Result<SequenceInput, Report> {
  let [alignment] = alignments.as_slice() else {
    return make_internal_error!(
      "Codon positions split one alignment, but the input has {}",
      alignments.len()
    );
  };
  let length = alignment.length;
  if length % 3 != 0 {
    return make_internal_error!("Codon positions need a length divisible by 3, but the alignment has {length} sites");
  }
  let entries: Vec<PartitionEntry> = (1..=3)
    .map(|position| {
      Ok(PartitionEntry {
        name: None,
        alignment: Some(1),
        sites: Some(vec![SiteRange::from_str(&format!("{position}-{length}\\3"))?]),
        model: model.clone(),
        codon_positions: None,
      })
    })
    .try_collect::<_, _, Report>()?;
  let lengths = [length];
  let partitions = resolve_partitions(
    &entries,
    &lengths,
    model,
    Some(alignment.alphabet.name()),
    NO_RATE_VARIATION,
  )?
  .plans;
  Ok(SequenceInput {
    alignments,
    partitions,
    share_groups: vec![],
  })
}

pub(crate) fn codon_partition_set(
  representation: Representation,
  model: &GtrModel,
  graph: &Graph,
  sources: Vec<SequenceSource>,
  branch_lengths: &EdgeMap<f64>,
) -> Result<PartitionSet, Report> {
  let SplitInput {
    partitions,
    share_groups,
    ..
  } = codon_positions_input(sources, model)?.split()?;
  build_partition_set(
    representation,
    graph,
    partitions,
    &share_groups,
    branch_lengths,
    &NoopProgress,
  )
}

pub(crate) fn ranged_partition_set(
  representation: Representation,
  model: &GtrModel,
  graph: &Graph,
  source: SequenceSource,
  ranges: &[&str],
  gamma_categories: NonZeroUsize,
  branch_lengths: &EdgeMap<f64>,
) -> Result<PartitionSet, Report> {
  let entries: Vec<PartitionEntry> = ranges
    .iter()
    .map(|range| {
      Ok(PartitionEntry {
        name: None,
        alignment: Some(1),
        sites: Some(vec![SiteRange::from_str(range)?]),
        model: model.clone(),
        codon_positions: None,
      })
    })
    .try_collect::<_, _, Report>()?;
  let lengths = [source.length];
  let partitions = resolve_partitions(
    &entries,
    &lengths,
    model,
    Some(source.alphabet.name()),
    gamma_categories,
  )?
  .plans;
  let input = SequenceInput {
    alignments: vec![source],
    partitions,
    share_groups: vec![],
  };
  let SplitInput {
    partitions,
    share_groups,
    ..
  } = input.split()?;
  build_partition_set(
    representation,
    graph,
    partitions,
    &share_groups,
    branch_lengths,
    &NoopProgress,
  )
}
