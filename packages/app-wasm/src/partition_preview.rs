use crate::check_inputs::{AlignmentFacts, InputFacts};
use crate::run_checks::{CheckFix, SettingPatch};
use app_commands::commands::shared::alignment::AlignmentItem;
use app_commands::commands::shared::argument_error::ArgumentError;
use app_commands::commands::shared::partition::{ConfigPartitions, resolve_argument_error};
use app_commands::commands::shared::partition_rules::{AxisValue, PartitionRule, PartitionRules};
use app_commands::input_kind::InputKind;
use app_commands::json_value::JsonValue;
use deser::Serialize;
use eyre::Report;
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::iter;
use treetime::gtr::shared_params::SharedParam;
use treetime::partition::coding::CodingView;
use treetime::partition::resolve::{PartitionPlan, RuleResolution};
use treetime::partition::resolve_error::{LabelAxis, ResolveError, ResolveFix};
use treetime::partition::rules::{CodonPosition, RuleName};
use treetime::partition::share::ShareGroup;
use treetime::progress::RunWarning;
use treetime_io::annotation::model::Annotation;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::error::ReportChain;
use treetime_utils::io::json::{from_json_value, to_json_value};
use treetime_utils::make_report;

const CODON_STEP: usize = 3;
const MODEL_FILE_SETTING: &str = "model_file";

pub fn partition_preview(config: &Map<String, Value>, facts: Option<&InputFacts>) -> Option<PartitionPreview> {
  if config.get(MODEL_FILE_SETTING).is_some_and(|value| !value.is_null()) {
    return Some(PartitionPreview {
      unavailable: Some(
        "The run takes the partitions from the model document, which the preview does not read".to_owned(),
      ),
      ..PartitionPreview::default()
    });
  }
  let lengths = alignment_lengths(config, facts)?;
  preview(config, facts, &lengths).unwrap_or_else(|report| Some(PartitionPreview::failed(PartitionError::of(&report))))
}

pub fn alignment_lengths(config: &Map<String, Value>, facts: Option<&InputFacts>) -> Option<Vec<usize>> {
  let n_items = config
    .get(InputKind::Alignment.setting())
    .and_then(Value::as_array)
    .map_or(0, Vec::len);
  (1..=n_items)
    .map(|number| {
      alignment_facts(facts, number)
        .filter(|alignment| alignment.min_length == alignment.max_length)
        .map(|alignment| alignment.min_length)
    })
    .collect()
}

fn preview(
  config: &Map<String, Value>,
  facts: Option<&InputFacts>,
  lengths: &[usize],
) -> Result<Option<PartitionPreview>, Report> {
  let partitions = match ConfigPartitions::from_config(config) {
    Ok(partitions) => partitions,
    Err(report) => return Ok(Some(PartitionPreview::failed(PartitionError::of(&report)))),
  };
  let annotations: Vec<Option<Annotation>> = (1..=lengths.len())
    .map(|number| {
      facts?
        .annotations
        .iter()
        .find(|annotation| annotation.alignment == number)
        .map(|annotation| annotation.annotation.clone())
    })
    .collect();
  let views = match partitions.coding_views(lengths, &annotations) {
    Ok(None) => return Ok(None),
    Ok(Some(views)) => views,
    Err(report) => {
      return Ok(Some(PartitionPreview::failed(PartitionError::resolved(
        &report, config,
      )?)));
    },
  };
  let alignments = izip!(1.., lengths, &views)
    .map(|(alignment, &length, view)| AlignmentPartitions {
      alignment,
      length,
      coverage: view.as_ref().map(|view| coverage(view, length)),
      partitions: vec![],
    })
    .collect_vec();
  let RuleResolution {
    partitions: plans,
    warnings,
  } = match partitions.resolve(lengths, &views) {
    Ok(resolution) => resolution,
    Err(report) => {
      return Ok(Some(PartitionPreview {
        alignments,
        error: Some(PartitionError::resolved(&report, config)?),
        ..PartitionPreview::default()
      }));
    },
  };
  let groups = match partitions.share_groups(&plans) {
    Ok(groups) => groups,
    Err(report) => {
      return Ok(Some(PartitionPreview {
        alignments,
        warnings,
        error: Some(PartitionError::of(&report)),
        ..PartitionPreview::default()
      }));
    },
  };
  let alignments = alignments
    .into_iter()
    .map(|alignment| AlignmentPartitions {
      partitions: izip!(0.., &plans)
        .filter(|(_, plan)| plan.layout.alignment == alignment.alignment)
        .map(|(index, plan)| partition_facts(index, plan, &groups, alignment_facts(facts, alignment.alignment)))
        .collect(),
      ..alignment
    })
    .collect();
  Ok(Some(PartitionPreview {
    alignments,
    share_groups: izip!(1.., &groups)
      .map(|(number, group)| ShareGroupFacts {
        number,
        partitions: group
          .members
          .iter()
          .map(|&member| plans[member].layout.number)
          .collect(),
        params: group.params.params(),
        reason: group.reason.text(),
      })
      .collect(),
    warnings,
    error: None,
    unavailable: None,
  }))
}

/// Partitions of the alignments, as a run resolves them from the alignment items, the run's model settings and the
/// input files.
#[derive(Clone, Debug, Default, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct PartitionPreview {
  /// One entry per alignment item, in the order of the alignment setting; empty when the settings cannot be read, an
  /// annotation does not fit its alignment, or the preview is unavailable.
  pub alignments: Vec<AlignmentPartitions>,
  /// Groups of partitions that share model parameters, by the defaults or by `shared_params`.
  pub share_groups: Vec<ShareGroupFacts>,
  /// Warnings of the resolution, for example a CDS that owns no site.
  pub warnings: Vec<RunWarning>,
  /// The first error of the resolution; the run stops with it.
  pub error: Option<PartitionError>,
  /// Why the preview shows no partitions although the run makes them: the run takes them from a file that the check
  /// does not read.
  pub unavailable: Option<String>,
}

impl PartitionPreview {
  pub(crate) fn failed(error: PartitionError) -> Self {
    Self {
      error: Some(error),
      ..Self::default()
    }
  }
}

/// Partitions and site coverage of one alignment item.
#[derive(Clone, Debug, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct AlignmentPartitions {
  /// Number of the alignment item: its position in the alignment setting, from 1.
  pub alignment: usize,
  /// Number of sites of the alignment.
  pub length: usize,
  /// Coding and non-coding sites, for an item with an annotation or a reading frame and partition rules.
  pub coverage: Option<SiteCoverage>,
  /// Partitions of the item, in run order; empty when the rules do not resolve.
  pub partitions: Vec<PartitionFacts>,
}

/// Partitions that share model parameters.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct ShareGroupFacts {
  /// Number of the group, from 1.
  pub number: usize,
  /// Numbers of the member partitions.
  pub partitions: Vec<usize>,
  /// Parameters that the members share.
  pub params: Vec<SharedParam>,
  /// Why the members share them, for example `default: codon position 3 of alignment 'sc2'`.
  pub reason: String,
}

/// An error of the partition settings, as the run reports it.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct PartitionError {
  /// The error, as the CLI prints it.
  pub message: String,
  /// Keys of the settings the error concerns.
  pub settings: Vec<String>,
  /// Number of the alignment item the error concerns, from 1.
  pub alignment: Option<usize>,
  /// Number of the partition rule the error concerns, within its alignment item, from 1.
  pub rule: Option<usize>,
  /// Change of the `alignment` setting that resolves the error, when there is one.
  pub fix: Option<CheckFix>,
}

impl PartitionError {
  fn of(report: &Report) -> Self {
    let ReportChain { message, causes } = ReportChain::of(report);
    Self {
      message: iter::once(message).chain(causes).join(": "),
      settings: settings_of(report),
      alignment: None,
      rule: None,
      fix: None,
    }
  }

  fn resolved(report: &Report, config: &Map<String, Value>) -> Result<Self, Report> {
    let Some(error) = report.downcast_ref::<ResolveError>() else {
      return Ok(Self::of(report));
    };
    Ok(Self {
      message: error.message.clone(),
      settings: settings_of(&resolve_argument_error(Report::new(error.clone()))),
      alignment: Some(error.alignment),
      rule: error.rule,
      fix: error
        .fix
        .as_ref()
        .map(|fix| resolve_fix(config, error, fix))
        .transpose()?,
    })
  }
}

fn settings_of(report: &Report) -> Vec<String> {
  report
    .downcast_ref::<ArgumentError>()
    .map(|error| error.settings.clone())
    .unwrap_or_default()
}

fn alignment_facts(facts: Option<&InputFacts>, number: usize) -> Option<&AlignmentFacts> {
  facts?.alignments.iter().find(|alignment| alignment.number == number)
}

fn coverage(view: &CodingView, length: usize) -> SiteCoverage {
  let coding = view.sites().iter().filter(|site| site.is_some()).count();
  SiteCoverage {
    coding,
    noncoding: length - coding,
  }
}

/// Sites of an alignment by whether a CDS owns them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct SiteCoverage {
  /// Sites that a CDS owns, or that the reading frame codes.
  pub coding: usize,
  /// Sites outside every CDS.
  pub noncoding: usize,
}

fn partition_facts(
  index: usize,
  plan: &PartitionPlan,
  groups: &[ShareGroup],
  alignment: Option<&AlignmentFacts>,
) -> PartitionFacts {
  let layout = &plan.layout;
  let origin = &layout.origin;
  PartitionFacts {
    number: layout.number,
    name: layout.name.clone().unwrap_or_else(|| layout.number.to_string()),
    rule: origin.rule.as_ref().map(|rule| rule.number),
    rule_name: origin.rule.as_ref().and_then(|rule| rule.name.clone()),
    cds: origin.cds.clone(),
    peptides: origin
      .peptides
      .iter()
      .map(|peptide| PeptideFacts {
        cds: peptide.cds.clone(),
        peptide: peptide.peptide.clone(),
      })
      .collect(),
    codon_positions: origin
      .codon_positions
      .as_ref()
      .map(|positions| positions.iter().copied().collect()),
    sites: layout.columns.len(),
    variable_sites: alignment
      .and_then(|alignment| alignment.variable_sites.as_deref())
      .map(|variable| {
        layout
          .columns
          .iter()
          .filter(|&&column| variable.binary_search(&(column + 1)).is_ok())
          .count()
      }),
    share_group: izip!(1.., groups)
      .find(|(_, group)| group.contains(index))
      .map(|(number, _)| number),
    runs: site_runs(&layout.columns),
  }
}

/// One partition of a run.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct PartitionFacts {
  /// Number of the partition in the run, from 1.
  pub number: usize,
  /// Full name of the partition, which outputs and `shared_params` use; the number for a partition without a name.
  pub name: String,
  /// Number of the partition rule that made the partition, within its alignment item, from 1; absent for a whole
  /// alignment and for the automatic `noncoding` partition.
  pub rule: Option<usize>,
  /// Name of that rule, when it has one.
  pub rule_name: Option<String>,
  /// Labels of the CDSs with sites in the partition.
  pub cds: Vec<String>,
  /// Mature peptides with sites in the partition.
  pub peptides: Vec<PeptideFacts>,
  /// Codon positions of the partition's codon block, from 1; absent for partitions without a codon block.
  #[schemars(with = "Option<Vec<u8>>")]
  pub codon_positions: Option<Vec<CodonPosition>>,
  /// Number of sites of the partition.
  pub sites: usize,
  /// Number of variable sites of the partition among the tree's tips; present when the alignment and the tree were
  /// read.
  pub variable_sites: Option<usize>,
  /// Number of the share group the partition belongs to, from 1, in the order of `share_groups`.
  pub share_group: Option<usize>,
  /// Sites of the partition as runs, which the site map draws as the partition's lane.
  pub runs: Vec<SiteRun>,
}

/// A mature peptide of a CDS.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct PeptideFacts {
  /// Label of the CDS.
  pub cds: String,
  /// Label of the peptide within the CDS.
  pub peptide: String,
}

fn site_runs(columns: &[usize]) -> Vec<SiteRun> {
  let (ranges, short): (Vec<SiteRun>, Vec<SiteRun>) = spaced_runs(columns.iter().map(|column| column + 1).sorted(), 1)
    .into_iter()
    .partition(|run| run.end - run.start + 1 >= CODON_STEP);
  let codon_runs = short
    .iter()
    .flat_map(|run| run.start..=run.end)
    .into_group_map_by(|site| site % CODON_STEP)
    .into_values()
    .flat_map(|sites| spaced_runs(sites, CODON_STEP));
  ranges
    .into_iter()
    .chain(codon_runs)
    .sorted_by_key(|run| run.start)
    .collect()
}

fn spaced_runs(sites: impl IntoIterator<Item = usize>, step: usize) -> Vec<SiteRun> {
  let mut runs: Vec<SiteRun> = vec![];
  for site in sites {
    match runs.last_mut() {
      Some(run) if site == run.end + step => {
        run.end = site;
        run.step = step;
      },
      _ => runs.push(SiteRun {
        start: site,
        end: site,
        step: 1,
      }),
    }
  }
  runs
}

/// Sites from `start` to `end`, both included and numbered from 1, at every `step`-th site.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct SiteRun {
  /// First site.
  pub start: usize,
  /// Last site.
  pub end: usize,
  /// Distance between consecutive sites of the run: 1 for a contiguous range, 3 for one codon position of a CDS.
  pub step: usize,
}

fn resolve_fix(config: &Map<String, Value>, error: &ResolveError, fix: &ResolveFix) -> Result<CheckFix, Report> {
  let setting = InputKind::Alignment.setting();
  let value = config.get(setting).ok_or_else(|| {
    make_report!(
      "the resolver reported an error of alignment {}, but the config has no `{setting}`",
      error.alignment
    )
  })?;
  let mut items: Vec<AlignmentItem> = from_json_value(value)?;
  let item = error
    .alignment
    .checked_sub(1)
    .and_then(|index| items.get_mut(index))
    .ok_or_else(|| make_report!("the config has no alignment item {}", error.alignment))?;
  let mut rules = item
    .partitions
    .as_ref()
    .map(|partitions| partitions.rules().into_owned())
    .ok_or_else(|| make_report!("alignment item {} has no partition rules", error.alignment))?;
  let label = fixed_rules(&mut rules, error, fix)?;
  item.partitions = Some(PartitionRules::Rules(rules));
  Ok(CheckFix {
    label,
    patch: vec![SettingPatch {
      key: setting.to_owned(),
      value: Some(JsonValue(to_json_value(&items)?)),
    }],
  })
}

fn fixed_rules(rules: &mut Vec<PartitionRule>, error: &ResolveError, fix: &ResolveFix) -> Result<String, Report> {
  match fix {
    ResolveFix::AddCdsRest => {
      rules.push(PartitionRule {
        cds: Some(AxisValue::Rest),
        ..PartitionRule::default()
      });
      Ok("Add a rule for the other CDSs (`cds: rest`)".to_owned())
    },
    ResolveFix::NameRule => {
      let number = error
        .rule
        .ok_or_else(|| make_report!("the resolver asks to name a rule, but names no rule"))?;
      let taken = rules
        .iter()
        .filter_map(|rule| rule.name.as_ref().map(|name| name.as_str().to_owned()))
        .collect_vec();
      let name = (1..=taken.len() + 1)
        .map(|count| match count {
          1 => format!("rule{number}"),
          _ => format!("rule{number}-{count}"),
        })
        .find(|name| !taken.contains(name))
        .ok_or_else(|| make_report!("no free name for rule {number}"))?;
      let rule = number
        .checked_sub(1)
        .and_then(|index| rules.get_mut(index))
        .ok_or_else(|| make_report!("the alignment item has no partition rule {number}"))?;
      rule.name = Some(RuleName::try_from(name.clone())?);
      Ok(format!("Name rule {number} '{name}'"))
    },
    ResolveFix::ReplaceLabel {
      axis,
      label,
      suggestion,
    } => {
      let selected = |number: usize| error.rule.is_none_or(|rule| rule == number);
      for (_, rule) in izip!(1.., rules.iter_mut()).filter(|(number, _)| selected(*number)) {
        let value = match axis {
          LabelAxis::Cds => &mut rule.cds,
          LabelAxis::Peptides => &mut rule.peptides,
        };
        if let Some(value) = value {
          replace_label(value, label, suggestion);
        }
      }
      Ok(format!("Use '{suggestion}'"))
    },
  }
}

fn replace_label(axis: &mut AxisValue<String>, label: &str, suggestion: &str) {
  let blocks = match axis {
    AxisValue::Block(labels) => vec![labels],
    AxisValue::Blocks(blocks) => blocks.iter_mut().collect_vec(),
    AxisValue::All | AxisValue::Each | AxisValue::Rest | AxisValue::EachRest => vec![],
  };
  let listed = blocks
    .iter()
    .flat_map(|block| block.iter())
    .any(|name| name == suggestion);
  for block in blocks {
    if listed {
      block.retain(|name| name != label);
    } else {
      for name in block.iter_mut().filter(|name| *name == label) {
        suggestion.clone_into(name);
      }
    }
  }
  if let AxisValue::Blocks(blocks) = axis {
    blocks.retain(|block| !block.is_empty());
  }
}
