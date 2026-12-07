use crate::commands::shared::alignment::AlignmentItem;
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::partition_rules::{PartitionPreset, PartitionRule, PartitionRules};
#[cfg(feature = "clap")]
use crate::yaml::yaml_read_str;
#[cfg(feature = "clap")]
use clap::ValueHint;
use eyre::Report;
use itertools::Itertools;
use std::path::PathBuf;
#[cfg(feature = "clap")]
use strum::IntoEnumIterator;
#[cfg(feature = "clap")]
use treetime_utils::error::report_to_string;

const ITEM_FORM: &str = "-a '{path: aln.fasta, annotation: annotation.gff3, partitions: cds}'";

#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct AlignmentShorthandArgs {
  /// Genome annotation (GFF3) of the single alignment: the `annotation` key of its `--alignment` item
  ///
  /// A shorthand for `-a '{path: aln.fasta, annotation: annotation.gff3}'` in a run with one `--alignment`. With two
  /// or more alignments, or when the item sets `annotation` or `reading_frame`, give the annotation in the item. A path
  /// that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      value_hint = ValueHint::FilePath,
      display_order = 2,
      hide_short_help = true,
      help_heading = "Input data"
    )
  )]
  pub annotation: Option<PathBuf>,

  /// Partitions of the single alignment: the `partitions` key of its `--alignment` item
  ///
  /// A preset (`cds`, `codon-positions`) alone, or one partition rule per flag as a YAML or JSON map, for example
  /// `--partitions '{cds: [ORF1a, ORF1b], codon_positions: [[1, 2], [3]]}' --partitions '{cds: rest}'`. A shorthand for
  /// the `partitions` key of the item in a run with one `--alignment`. With two or more alignments, or when the item
  /// sets `partitions`, give the partitions in the item.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      value_name = "PRESET|RULE",
      value_parser = parse_partitions_value,
      display_order = 3,
      hide_short_help = true,
      help_heading = "Input data"
    )
  )]
  pub partitions: Vec<PartitionsValue>,
}

impl AlignmentShorthandArgs {
  pub fn fold_into(self, items: &mut [AlignmentItem]) -> Result<(), Report> {
    let Self { annotation, partitions } = self;
    let partitions = partition_rules(partitions)?;
    let flags = [
      annotation.is_some().then_some("--annotation"),
      partitions.is_some().then_some("--partitions"),
    ]
    .into_iter()
    .flatten()
    .collect_vec();
    if flags.is_empty() {
      return Ok(());
    }
    let flags = flags.join(" and ");
    let [item] = items else {
      return Err(argument_error(
        &["alignment"],
        format!(
          "with {flags}, the run needs one --alignment item, but it has {}: give the keys in each item instead, such \
           as {ITEM_FORM}",
          items.len()
        ),
      ));
    };
    if annotation.is_some() && item.reading_frame.is_some() {
      return Err(argument_error(
        &["alignment"],
        "--annotation conflicts with the `reading_frame` of the --alignment item: the annotation gives the reading \
         frame of each CDS, so give one of them",
      ));
    }
    let repeated = [
      ("annotation", annotation.is_some() && item.annotation.is_some()),
      ("partitions", partitions.is_some() && item.partitions.is_some()),
    ]
    .into_iter()
    .filter_map(|(key, repeated)| repeated.then_some(key))
    .collect_vec();
    if !repeated.is_empty() {
      return Err(argument_error(
        &["alignment"],
        format!(
          "the --alignment item already sets {}, which {} also {}: give each key once, either with the flag or in \
           the item, such as {ITEM_FORM}",
          repeated.iter().map(|key| format!("`{key}`")).join(" and "),
          repeated.iter().map(|key| format!("--{key}")).join(" and "),
          if repeated.len() == 1 { "sets" } else { "set" },
        ),
      ));
    }
    if annotation.is_some() {
      item.annotation = annotation;
    }
    if partitions.is_some() {
      item.partitions = partitions;
    }
    Ok(())
  }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PartitionsValue {
  Preset(PartitionPreset),
  Rule(PartitionRule),
}

#[cfg(feature = "clap")]
pub fn parse_partitions_value(text: &str) -> Result<PartitionsValue, String> {
  if text.trim_start().starts_with('{') {
    return yaml_read_str(text)
      .map(PartitionsValue::Rule)
      .map_err(|report| report_to_string(&report));
  }
  PartitionPreset::iter()
    .find(|preset| preset.to_string() == text.trim())
    .map(PartitionsValue::Preset)
    .ok_or_else(|| {
      format!(
        "'{text}' is not a preset ({}): give a preset name, or one partition rule as a YAML or JSON map that starts \
         with '{{'",
        PartitionPreset::iter().join(", ")
      )
    })
}

fn partition_rules(values: Vec<PartitionsValue>) -> Result<Option<PartitionRules>, Report> {
  match values.as_slice() {
    [] => Ok(None),
    [PartitionsValue::Preset(preset)] => Ok(Some(PartitionRules::Preset(*preset))),
    _ => values
      .into_iter()
      .map(|value| match value {
        PartitionsValue::Rule(rule) => Ok(rule),
        PartitionsValue::Preset(preset) => Err(argument_error(
          &["alignment"],
          format!(
            "--partitions {preset} is a preset, which stands alone: give it as the only --partitions, or write its \
             rules as maps beside the other rules"
          ),
        )),
      })
      .try_collect()
      .map(|rules| Some(PartitionRules::Rules(rules))),
  }
}
