use crate::commands::shared::alignment::{AlignmentItem, ReadingFrame};
use crate::commands::shared::alphabet::AlphabetNameCli;
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::model::{GtrModelNameCli, ModelArgs, resolve_model};
use crate::commands::shared::share_groups::{ShareGroupSetting, share_argument_error, share_spec};
use deser::Deserialize;
use eyre::Report;
use itertools::{Itertools, izip};
use serde_json::{Map, Value};
use std::path::PathBuf;
use treetime::partition::coding::{CodingView, coding_view, reading_frame_view};
use treetime::partition::resolve::{
  AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RuleResolution, RunDefaults, resolve_rules,
};
use treetime::partition::resolve_error::{ResolveError, ResolveErrorKind};
use treetime::partition::rules::RuleSpec;
use treetime::partition::share::{ShareGroup, ShareSpec, share_groups};
use treetime::partition::variable_sites::variable_site_count;
use treetime::progress::{LogSink, RunWarning, RunWarningKind};
use treetime::seq::alignment::SequenceSource;
use treetime::{progress_debug, progress_info};
use treetime_graph::graph::Graph;
use treetime_io::annotation::model::{Annotation, Note, NoteKind};
use treetime_io::annotation::notes::{NoteLine, note_lines};
use treetime_io::annotation::read::annotation_read_file;
use treetime_utils::error::report_to_string;
use treetime_utils::fmt::string::{counted, name_list};
use treetime_utils::io::json::from_json_value;
use treetime_utils::make_internal_report;

pub(crate) fn resolve_items(
  items: &[PartitionItem],
  lengths: &[usize],
  run: &RunDefaults,
  log: &dyn LogSink,
) -> Result<Vec<PartitionPlan>, Report> {
  let annotations: Vec<Option<Annotation>> = items.iter().map(PartitionItem::read_annotation).try_collect()?;
  for (item, annotation) in izip!(items, &annotations) {
    if let (Some(path), Some(annotation)) = (item.annotation_path(), annotation) {
      log_annotation_notes(&path.display().to_string(), &annotation.notes, log);
    }
  }
  let RuleResolution { partitions, warnings } =
    resolve_with_annotations(items, lengths, &annotations, run).map_err(resolve_argument_error)?;
  for warning in &warnings {
    log.warning(warning);
  }
  Ok(partitions)
}

pub(crate) fn log_partitions(
  plans: &[PartitionPlan],
  share_groups: &[ShareGroup],
  sources: &[&SequenceSource],
  graph: &Graph,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let encoded_variable = sources
    .iter()
    .map(|source| source.samples.as_ref().map(|samples| samples.variable_columns()))
    .collect_vec();
  let mut constant = vec![];
  for PartitionPlan { layout, model } in plans {
    let variable = partition_variable_sites(layout, sources, &encoded_variable, graph)?;
    progress_info!(
      log,
      "{}: {}, {} variable, model {}",
      layout.label(),
      layout_summary(layout),
      variable,
      model.name().to_string().to_lowercase()
    );
    if variable == 0 {
      constant.push(layout);
    }
  }
  if let Some(warning) = constant_partitions_warning(&constant) {
    log.warning(&warning);
  }
  for group in share_groups {
    progress_info!(log, "{}", group.description(plans));
  }
  Ok(())
}

pub(crate) fn log_partition_layouts(layouts: &[PartitionLayout], log: &dyn LogSink) {
  for layout in layouts {
    progress_debug!(log, "{}: {}", layout.label(), layout_summary(layout));
  }
}

pub struct ConfigPartitions {
  items: Vec<PartitionItem>,
  run: RunDefaults,
  shared_params: ShareSpec,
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
      shared_params,
    } = from_json_value(&Value::Object(settings))?;
    let run = ModelArgs { model, model_params };
    Ok(Self {
      items: partition_items(&alignment, &run)?,
      run: RunDefaults {
        model: resolve_model(run.model, &run.model_params)?,
        alphabet: alphabet.map(Into::into),
      },
      shared_params: share_spec(&shared_params)?,
    })
  }

  pub fn coding_views(
    &self,
    lengths: &[usize],
    annotations: &[Option<Annotation>],
  ) -> Result<Option<Vec<Option<CodingView>>>, Report> {
    let available = izip!(0.., &self.items)
      .all(|(index, item)| item.annotation_path().is_none() || annotations.get(index).is_some_and(Option::is_some));
    if !available {
      return Ok(None);
    }
    coding_views(&self.items, lengths, annotations).map(Some)
  }

  pub fn resolve(&self, lengths: &[usize], views: &[Option<CodingView>]) -> Result<RuleResolution, Report> {
    resolve_views(&self.items, lengths, views, &self.run)
  }

  pub fn share_groups(&self, partitions: &[PartitionPlan]) -> Result<Vec<ShareGroup>, Report> {
    share_groups(&self.shared_params, partitions).map_err(share_argument_error)
  }
}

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

pub(crate) fn resolve_with_annotations(
  items: &[PartitionItem],
  lengths: &[usize],
  annotations: &[Option<Annotation>],
  run: &RunDefaults,
) -> Result<RuleResolution, Report> {
  let views = coding_views(items, lengths, annotations)?;
  resolve_views(items, lengths, &views, run)
}

fn coding_views(
  items: &[PartitionItem],
  lengths: &[usize],
  annotations: &[Option<Annotation>],
) -> Result<Vec<Option<CodingView>>, Report> {
  izip!(0.., items, lengths)
    .map(|(index, item, &length)| item.coding_view(length, annotations.get(index).and_then(Option::as_ref)))
    .try_collect()
}

fn resolve_views(
  items: &[PartitionItem],
  lengths: &[usize],
  views: &[Option<CodingView>],
  run: &RunDefaults,
) -> Result<RuleResolution, Report> {
  let rules = izip!(items, lengths, views)
    .map(|(item, &length, view)| AlignmentRules {
      alignment: item.label.clone(),
      length,
      coding: view.as_ref(),
      rules: item.rules.as_deref(),
    })
    .collect_vec();
  resolve_rules(&rules, run)
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PartitionItem {
  pub(crate) label: AlignmentLabel,
  pub(crate) coding: Option<CodingSource>,
  pub(crate) rules: Option<Vec<RuleSpec>>,
}

impl PartitionItem {
  pub(crate) fn annotation_path(&self) -> Option<&PathBuf> {
    self.rules.as_ref().and_then(|_| self.annotation_file())
  }

  pub(crate) fn annotation_file(&self) -> Option<&PathBuf> {
    match &self.coding {
      Some(CodingSource::Annotation(path)) => Some(path),
      Some(CodingSource::ReadingFrame(_)) | None => None,
    }
  }

  pub(crate) fn read_annotation(&self) -> Result<Option<Annotation>, Report> {
    match self.rules {
      Some(_) => self.read_annotation_file(),
      None => Ok(None),
    }
  }

  pub(crate) fn read_annotation_file(&self) -> Result<Option<Annotation>, Report> {
    self
      .annotation_file()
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
          .map_err(Report::new)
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

#[derive(Default, Deserialize)]
#[deser(default, deny_unknown_fields)]
struct PartitionSettings {
  alignment: Vec<AlignmentItem>,
  model: Option<GtrModelNameCli>,
  model_params: Vec<String>,
  alphabet: Option<AlphabetNameCli>,
  shared_params: Vec<ShareGroupSetting>,
}

impl PartitionSettings {
  const KEYS: [&str; 5] = ["alignment", "model", "model_params", "alphabet", "shared_params"];
}

fn layout_summary(layout: &PartitionLayout) -> String {
  format!(
    "{}, {}",
    layout.alignment_label().subject(),
    counted(layout.columns.len(), "site")
  )
}

fn partition_variable_sites(
  layout: &PartitionLayout,
  sources: &[&SequenceSource],
  encoded_variable: &[Option<Vec<bool>>],
  graph: &Graph,
) -> Result<usize, Report> {
  let index = layout.alignment.checked_sub(1);
  let source = index
    .and_then(|index| sources.get(index))
    .ok_or_else(|| make_internal_report!("{} refers to a missing alignment {}", layout.label(), layout.alignment))?;
  if let Some(variable) = index
    .and_then(|index| encoded_variable.get(index))
    .and_then(Option::as_ref)
  {
    return Ok(layout.columns.iter().filter(|&&column| variable[column]).count());
  }
  let tips = source
    .nodes
    .iter()
    .filter(|(key, _)| graph.is_leaf(*key))
    .filter_map(|(_, node)| node.seq.as_ref())
    .collect_vec();
  Ok(variable_site_count(&layout.columns, &tips, &source.alphabet))
}

fn constant_partitions_warning(layouts: &[&PartitionLayout]) -> Option<RunWarning> {
  if layouts.is_empty() {
    return None;
  }
  let labels = layouts.iter().map(|layout| layout.label()).collect_vec();
  let verb = if layouts.len() == 1 { "has" } else { "have" };
  Some(RunWarning {
    kind: RunWarningKind::PartitionWithoutVariableSites,
    message: format!(
      "{} {verb} no variable site: at each site, one state fits every tip, so the relative rate that the run \
       estimates for such a partition runs to the lower end of its range",
      name_list(&labels)
    ),
    names: layouts
      .iter()
      .map(|layout| layout.name.clone().unwrap_or_else(|| layout.number.to_string()))
      .sorted()
      .collect(),
  })
}

pub(crate) fn log_annotation_notes(file: &str, notes: &[Note], log: &dyn LogSink) {
  for NoteLine { kind, text, .. } in note_lines(file, notes) {
    match note_warning_kind(kind) {
      Some(warning_kind) => log.warning(&RunWarning {
        kind: warning_kind,
        message: text,
        names: notes
          .iter()
          .filter(|note| note.kind == kind)
          .filter_map(|note| note.subject.clone())
          .sorted()
          .dedup()
          .collect(),
      }),
      None => progress_info!(log, "{text}"),
    }
  }
}

const fn note_warning_kind(kind: NoteKind) -> Option<RunWarningKind> {
  match kind {
    NoteKind::CdsRejected => Some(RunWarningKind::AnnotationCdsRejected),
    NoteKind::GeneNotConverted => Some(RunWarningKind::AnnotationGeneNotConverted),
    NoteKind::PeptideRejected => Some(RunWarningKind::AnnotationPeptideRejected),
    NoteKind::CdsFromGene
    | NoteKind::GeneWithoutCds
    | NoteKind::PhaseDerived
    | NoteKind::PhaseAssumed0
    | NoteKind::StrandFromParent
    | NoteKind::PeptideAttached => None,
  }
}
