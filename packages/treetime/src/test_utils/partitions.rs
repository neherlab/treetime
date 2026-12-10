use crate::alphabet::alphabet::AlphabetName;
use crate::cancel::NoopCancel;
use crate::gtr::gamma::NO_RATE_VARIATION;
use crate::gtr::get_gtr::GtrModel;
use crate::partition::create::Representation;
use crate::partition::resolve::{
  AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RuleResolution, RunDefaults, resolve_rules,
};
use crate::partition::rules::{RuleName, RuleSelection, RuleSpec};
use crate::partition::set::{PartitionSet, build_partition_set};
use crate::partition::sites::SiteRange;
use crate::partition::split::{SequenceInput, SplitInput};
use crate::progress::NoopProgress;
use crate::seq::alignment::SequenceSource;
use eyre::Report;
use itertools::{Itertools, izip};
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
  let ranges = (1..=3).map(|position| format!("{position}-{length}\\3")).collect_vec();
  let partitions = site_rule_plans(&ranges, length, model, alignment.alphabet.name(), NO_RATE_VARIATION)?;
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
    &NoopCancel,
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
  let partitions = site_rule_plans(ranges, source.length, model, source.alphabet.name(), gamma_categories)?;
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
    &NoopCancel,
    &NoopProgress,
  )
}

fn site_rule_plans(
  ranges: &[impl AsRef<str>],
  length: usize,
  model: &GtrModel,
  alphabet: AlphabetName,
  gamma_categories: NonZeroUsize,
) -> Result<Vec<PartitionPlan>, Report> {
  let entries: Vec<SiteEntry> = ranges
    .iter()
    .map(|range| {
      Ok(SiteEntry::new(
        1,
        Some(vec![SiteRange::from_str(range.as_ref())?]),
        model.clone(),
      ))
    })
    .try_collect::<_, _, Report>()?;
  site_entry_plans(&entries, &[length], model, Some(alphabet), gamma_categories)
}

pub(crate) fn site_entry_plans(
  entries: &[SiteEntry],
  lengths: &[usize],
  model: &GtrModel,
  alphabet: Option<AlphabetName>,
  gamma_categories: NonZeroUsize,
) -> Result<Vec<PartitionPlan>, Report> {
  let (entries, model) = match (entries, lengths) {
    ([entry], [_]) => (&[][..], &entry.model),
    _ => (entries, model),
  };
  let rules: Vec<Option<Vec<RuleSpec>>> = (1..=lengths.len())
    .map(|alignment| {
      let rules: Vec<RuleSpec> = entries
        .iter()
        .filter(|entry| entry.alignment == alignment)
        .map(SiteEntry::rule)
        .try_collect()?;
      Ok::<_, Report>((!rules.is_empty()).then_some(rules))
    })
    .try_collect()?;
  let items = izip!(1.., lengths, &rules)
    .map(|(number, &length, rules)| AlignmentRules {
      alignment: AlignmentLabel { number, name: None },
      length,
      coding: None,
      rules: rules.as_deref(),
    })
    .collect_vec();
  let RuleResolution { partitions, .. } = resolve_rules(
    &items,
    &RunDefaults {
      model: model.clone(),
      gamma_categories,
      alphabet,
    },
  )?;
  Ok(partitions)
}

#[derive(Clone, Debug)]
pub(crate) struct SiteEntry {
  pub(crate) name: Option<String>,
  pub(crate) alignment: usize,
  pub(crate) sites: Option<Vec<SiteRange>>,
  pub(crate) model: GtrModel,
}

impl SiteEntry {
  pub(crate) const fn new(alignment: usize, sites: Option<Vec<SiteRange>>, model: GtrModel) -> Self {
    Self {
      name: None,
      alignment,
      sites,
      model,
    }
  }

  fn rule(&self) -> Result<RuleSpec, Report> {
    Ok(RuleSpec {
      name: self.name.clone().map(RuleName::try_from).transpose()?,
      selection: self.sites.clone().map_or(RuleSelection::Fallback, RuleSelection::Sites),
      model: Some(self.model.clone()),
      gamma_categories: None,
    })
  }
}

pub(crate) fn whole_layouts(lengths: &[usize]) -> Result<Vec<PartitionLayout>, Report> {
  Ok(
    site_entry_plans(&[], lengths, &GtrModel::Infer, None, NO_RATE_VARIATION)?
      .into_iter()
      .map(|plan| plan.layout)
      .collect(),
  )
}
