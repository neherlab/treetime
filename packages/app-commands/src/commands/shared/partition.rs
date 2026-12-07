use crate::commands::shared::alignment::{AlignmentItem, ReadingFrame};
use crate::commands::shared::alphabet::AlphabetNameCli;
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::model::{GtrModelNameCli, ModelArgs, resolve_model};
use deser::Deserialize;
use eyre::Report;
use itertools::{Itertools, izip};
use serde_json::{Map, Value};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use treetime::gtr::gamma::NO_RATE_VARIATION;
use treetime::partition::coding::{CodingView, coding_view, reading_frame_view};
use treetime::partition::resolve::{
  AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RuleResolution, RunDefaults, resolve_rules,
};
use treetime::partition::resolve_error::{ResolveError, ResolveErrorKind};
use treetime::partition::rules::RuleSpec;
use treetime::partition::share::ShareGroup;
use treetime::progress::LogSink;
use treetime::{progress_debug, progress_info};
use treetime_io::annotation::model::Annotation;
use treetime_io::annotation::read::annotation_read_file;
use treetime_utils::error::report_to_string;
use treetime_utils::fmt::string::counted;
use treetime_utils::io::json::from_json_value;

pub(crate) fn partition_items(items: &[AlignmentItem], run: &ModelArgs) -> Result<Vec<PartitionItem>, Report> {
  izip!(items, 1..)
    .map(|(item, number)| {
      let label = AlignmentLabel {
        number,
        name: item.name.as_ref().map(|name| name.as_str().to_owned()),
      };
      let rules = item
        .partitions
        .as_ref()
        .map(|partitions| partitions.rule_specs(&label, run))
        .transpose()
        .map_err(|error| resolve_argument_error(Report::new(error)))?;
      let coding = match (&item.annotation, item.reading_frame) {
        (Some(path), _) => Some(CodingSource::Annotation(path.clone())),
        (None, Some(frame)) => Some(CodingSource::ReadingFrame(frame)),
        (None, None) => None,
      };
      Ok(PartitionItem { label, coding, rules })
    })
    .collect()
}

pub(crate) fn resolve_items(
  items: &[PartitionItem],
  lengths: &[usize],
  run: &RunDefaults,
  log: &dyn LogSink,
) -> Result<Vec<PartitionPlan>, Report> {
  let annotations: Vec<Option<Annotation>> = items.iter().map(PartitionItem::read_annotation).try_collect()?;
  let RuleResolution { partitions, warnings } = resolve_with_annotations(items, lengths, &annotations, run)?;
  for warning in &warnings {
    log.warning(warning);
  }
  Ok(partitions)
}

pub(crate) fn log_partitions(plans: &[PartitionPlan], share_groups: &[ShareGroup], log: &dyn LogSink) {
  for PartitionPlan { layout, model, .. } in plans {
    progress_debug!(
      log,
      "{}: {}, model {}",
      layout.label(),
      layout_summary(layout),
      model.name().to_string().to_lowercase()
    );
  }
  for group in share_groups {
    progress_info!(log, "{}", group.description(plans));
  }
}

pub(crate) fn log_partition_layouts(layouts: &[PartitionLayout], log: &dyn LogSink) {
  for layout in layouts {
    progress_debug!(log, "{}: {}", layout.label(), layout_summary(layout));
  }
}

pub fn resolve_argument_error(report: Report) -> Report {
  let Some(ResolveError { kind, message, .. }) = report.downcast_ref::<ResolveError>() else {
    return report;
  };
  let settings: &[&str] = match kind {
    ResolveErrorKind::RunModelAlphabet => &["model", "model_params", "alphabet"],
    ResolveErrorKind::RuleModelAlphabet => &["alignment", "alphabet"],
    ResolveErrorKind::Annotation
    | ResolveErrorKind::EmptyAlignment
    | ResolveErrorKind::RuleForm
    | ResolveErrorKind::RuleModel
    | ResolveErrorKind::UnknownLabel
    | ResolveErrorKind::RejectedCds
    | ResolveErrorKind::PartialRest
    | ResolveErrorKind::UncoveredSites
    | ResolveErrorKind::Overlap
    | ResolveErrorKind::CdsWithoutSites
    | ResolveErrorKind::EmptyRule
    | ResolveErrorKind::UnnamedBlock
    | ResolveErrorKind::InvalidName
    | ResolveErrorKind::RepeatedRuleName
    | ResolveErrorKind::RepeatedName
    | ResolveErrorKind::TooFewPartitions => &["alignment"],
  };
  argument_error(settings, message.clone())
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PartitionItem {
  pub(crate) label: AlignmentLabel,
  pub(crate) coding: Option<CodingSource>,
  pub(crate) rules: Option<Vec<RuleSpec>>,
}

impl PartitionItem {
  fn annotation_path(&self) -> Option<&PathBuf> {
    match (&self.rules, &self.coding) {
      (Some(_), Some(CodingSource::Annotation(path))) => Some(path),
      _ => None,
    }
  }

  fn read_annotation(&self) -> Result<Option<Annotation>, Report> {
    self
      .annotation_path()
      .map(|path| {
        annotation_read_file(path).map_err(|report| {
          argument_error(
            &["alignment"],
            format!(
              "{}: annotation '{}': {}",
              self.label.subject(),
              path.display(),
              report_to_string(&report)
            ),
          )
        })
      })
      .transpose()
  }

  fn coding_view(&self, length: usize, annotation: Option<&Annotation>) -> Result<Option<CodingView>, Report> {
    if self.rules.is_none() {
      return Ok(None);
    }
    match (&self.coding, annotation) {
      (Some(CodingSource::Annotation(path)), Some(annotation)) => {
        coding_view(annotation, &path.display().to_string(), length, &self.label)
          .map(Some)
          .map_err(|error| resolve_argument_error(Report::new(error)))
      },
      (Some(CodingSource::ReadingFrame(frame)), _) => Ok(Some(reading_frame_view(frame.first_site(), length))),
      (Some(CodingSource::Annotation(_)) | None, _) => Ok(None),
    }
  }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum CodingSource {
  Annotation(PathBuf),
  ReadingFrame(ReadingFrame),
}

pub struct ConfigPartitions {
  items: Vec<PartitionItem>,
  run: RunDefaults,
}

impl ConfigPartitions {
  pub fn from_config(config: &Map<String, Value>) -> Result<Self, Report> {
    let settings = PartitionSettings::KEYS
      .into_iter()
      .filter_map(|key| config.get(key).map(|value| (key.to_owned(), value.clone())))
      .collect();
    let PartitionSettings {
      alignment,
      model,
      model_params,
      alphabet,
      gamma_categories,
    } = from_json_value(&Value::Object(settings))?;
    let run = ModelArgs { model, model_params };
    Ok(Self {
      items: partition_items(&alignment, &run)?,
      run: RunDefaults {
        model: resolve_model(run.model, &run.model_params)?,
        gamma_categories: gamma_categories.unwrap_or(NO_RATE_VARIATION),
        alphabet: alphabet.map(Into::into),
      },
    })
  }

  pub fn resolve(
    &self,
    lengths: &[usize],
    annotations: &[Option<Annotation>],
  ) -> Result<Option<Vec<PartitionPlan>>, Report> {
    let available = izip!(0.., &self.items)
      .all(|(index, item)| item.annotation_path().is_none() || annotations.get(index).is_some_and(Option::is_some));
    if !available {
      return Ok(None);
    }
    resolve_with_annotations(&self.items, lengths, annotations, &self.run)
      .map(|RuleResolution { partitions, .. }| Some(partitions))
  }
}

fn resolve_with_annotations(
  items: &[PartitionItem],
  lengths: &[usize],
  annotations: &[Option<Annotation>],
  run: &RunDefaults,
) -> Result<RuleResolution, Report> {
  let views: Vec<Option<CodingView>> = izip!(0.., items, lengths)
    .map(|(index, item, &length)| item.coding_view(length, annotations.get(index).and_then(Option::as_ref)))
    .try_collect()?;
  let rules = izip!(items, lengths, &views)
    .map(|(item, &length, view)| AlignmentRules {
      alignment: item.label.clone(),
      length,
      coding: view.as_ref(),
      rules: item.rules.as_deref(),
    })
    .collect_vec();
  resolve_rules(&rules, run).map_err(resolve_argument_error)
}

#[derive(Default, Deserialize)]
#[deser(default, deny_unknown_fields)]
struct PartitionSettings {
  alignment: Vec<AlignmentItem>,
  model: Option<GtrModelNameCli>,
  model_params: Vec<String>,
  alphabet: Option<AlphabetNameCli>,
  gamma_categories: Option<NonZeroUsize>,
}

impl PartitionSettings {
  const KEYS: [&str; 5] = ["alignment", "model", "model_params", "alphabet", "gamma_categories"];
}

fn layout_summary(layout: &PartitionLayout) -> String {
  format!(
    "{}, {}",
    layout.alignment_label().subject(),
    counted(layout.columns.len(), "site")
  )
}
