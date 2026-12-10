use crate::command::CommandArgs;
use crate::commands::shared::partition::{
  CodingSource, PartitionItem, resolve_argument_error, resolve_with_annotations,
};
use crate::commands::shared::sequence_inputs::SequenceInputs;
use crate::commands::shared::share_groups::share_argument_error;
use eyre::Report;
use itertools::{Itertools, izip};
use serde_json::Value;
use treetime::gtr::get_gtr::GtrModel;
use treetime::partition::coding::{annotation_columns, reading_frame_view};
use treetime::partition::resolve::{
  AlignmentLabel, PartitionPlan, RuleResolution, RunDefaults, check_rules_without_length,
};
use treetime::partition::share::{ShareGroup, ShareSpec, share_groups};
use treetime::progress::RunWarning;
use treetime_io::annotation::model::{Annotation, Cds, CdsOrigin, NoteLevel, PhaseSource};
use treetime_utils::fmt::string::counted;
use treetime_utils::o;

pub fn partition_preview_lines(args: &CommandArgs, settings: &Value) -> Result<Vec<String>, Report> {
  let (sequences, model) = match args {
    CommandArgs::Timetree(args) => (&args.sequences, Some(&args.sequence_model.model)),
    CommandArgs::Optimize(args) => (&args.sequences, Some(&args.model)),
    CommandArgs::Ancestral(args) => (&args.sequences, Some(&args.model)),
    CommandArgs::Homoplasy(args) => (&args.sequences, Some(&args.model)),
    CommandArgs::Prune(args) => (&args.sequences, None),
    CommandArgs::Clock(_) | CommandArgs::Mugration(_) | CommandArgs::Build(_) => return Ok(vec![]),
  };
  let annotations: Vec<Option<Annotation>> = sequences
    .items
    .iter()
    .map(PartitionItem::read_annotation_file)
    .try_collect()?;
  let mut lines = if sequences.has_partition_rules() {
    partition_lines(&partition_preview(sequences, model, &annotations)?, settings)
  } else {
    vec![]
  };
  for (item, annotation) in izip!(&sequences.items, &annotations) {
    if let (Some(path), Some(annotation)) = (item.annotation_file(), annotation) {
      lines.extend(annotation_lines(&path.display().to_string(), annotation));
    }
  }
  Ok(lines)
}

fn partition_preview(
  sequences: &SequenceInputs,
  model: Option<&GtrModel>,
  annotations: &[Option<Annotation>],
) -> Result<PartitionPreview, Report> {
  let n_alignments = sequences.items.len();
  let lengths: Vec<Option<usize>> = izip!(&sequences.items, annotations)
    .map(|(item, annotation)| item_length(item, annotation.as_ref(), n_alignments))
    .try_collect()?;
  let resolvable = izip!(&sequences.items, &lengths)
    .map(|(item, length)| match length {
      Some(_) => item.clone(),
      None => PartitionItem {
        rules: None,
        ..item.clone()
      },
    })
    .collect_vec();
  let rules_at_run_start =
    izip!(&sequences.items, &lengths).any(|(item, length)| item.rules.is_some() && length.is_none());
  let run = RunDefaults {
    model: model.cloned().unwrap_or(GtrModel::Infer),
    gamma_categories: sequences.site_model.gamma_categories,
    alphabet: sequences.alphabet,
  };
  let placeholder_lengths = lengths.iter().map(|length| length.unwrap_or(1)).collect_vec();
  let RuleResolution { partitions, warnings } =
    resolve_with_annotations(&resolvable, &placeholder_lengths, annotations, &run).map_err(resolve_argument_error)?;
  let shares = match (model, &sequences.site_model.shared_params, rules_at_run_start) {
    (None, _, _) => SharePreview::Unused,
    (Some(_), ShareSpec::Groups(_), true) => SharePreview::AtRunStart,
    (Some(_), spec, _) => SharePreview::Groups(share_groups(spec, &partitions).map_err(share_argument_error)?),
  };
  let items = izip!(&sequences.items, lengths)
    .map(|(item, length)| ItemPreview {
      label: item.label.clone(),
      has_rules: item.rules.is_some(),
      length,
    })
    .collect();
  Ok(PartitionPreview {
    items,
    partitions,
    numbered: !rules_at_run_start,
    shares,
    warnings,
  })
}

struct PartitionPreview {
  items: Vec<ItemPreview>,
  partitions: Vec<PartitionPlan>,
  numbered: bool,
  shares: SharePreview,
  warnings: Vec<RunWarning>,
}

struct ItemPreview {
  label: AlignmentLabel,
  has_rules: bool,
  length: Option<usize>,
}

enum SharePreview {
  Unused,
  AtRunStart,
  Groups(Vec<ShareGroup>),
}

fn item_length(
  item: &PartitionItem,
  annotation: Option<&Annotation>,
  n_alignments: usize,
) -> Result<Option<usize>, Report> {
  let Some(rules) = &item.rules else {
    return Ok(None);
  };
  let checked = match (&item.coding, annotation) {
    (Some(CodingSource::Annotation(path)), Some(annotation)) => {
      annotation_columns(annotation, &path.display().to_string(), &item.label).map(Some)
    },
    (Some(CodingSource::ReadingFrame(frame)), _) => {
      let view = reading_frame_view(frame.first_site(), 0);
      check_rules_without_length(&item.label, n_alignments, Some(&view), rules).map(|()| None)
    },
    (Some(CodingSource::Annotation(_)) | None, _) => {
      check_rules_without_length(&item.label, n_alignments, None, rules).map(|()| None)
    },
  };
  checked.map_err(|error| resolve_argument_error(Report::new(error)))
}

fn partition_lines(preview: &PartitionPreview, settings: &Value) -> Vec<String> {
  let mut lines = vec![o!("Partitions:")];
  let several = preview.items.len() > 1;
  let setting = ["segment_alignments", "alignment"]
    .into_iter()
    .find(|key| {
      settings
        .get(key)
        .and_then(Value::as_array)
        .is_some_and(|items| !items.is_empty())
    })
    .unwrap_or("alignment");
  for (index, plan) in preview.partitions.iter().enumerate() {
    let item = &preview.items[plan.layout.alignment - 1];
    if item.has_rules && item.length.is_none() {
      let rules = settings
        .pointer(&format!("/{setting}/{}/partitions", plan.layout.alignment - 1))
        .map_or_else(String::new, Value::to_string);
      lines.push(format!(
        "  {}: partitions {rules}, site counts at run start",
        item.label.subject()
      ));
      continue;
    }
    lines.push(format!("  {}", partition_line(preview, index, plan, item, several)));
  }
  if let SharePreview::Groups(groups) = &preview.shares {
    for (number, group) in groups.iter().enumerate() {
      lines.push(format!(
        "Share group {}: {}",
        number + 1,
        group.description(&preview.partitions)
      ));
    }
  }
  lines.extend(
    preview
      .warnings
      .iter()
      .map(|warning| format!("Warning: {}", warning.message)),
  );
  lines
}

fn partition_line(
  preview: &PartitionPreview,
  index: usize,
  plan: &PartitionPlan,
  item: &ItemPreview,
  several: bool,
) -> String {
  let layout = &plan.layout;
  let origin = &layout.origin;
  let name = match (&layout.name, preview.numbered) {
    (_, true) => layout.label(),
    (Some(name), false) => format!("partition '{name}'"),
    (None, false) => o!("unnamed partition"),
  };
  let mut parts = vec![];
  if several {
    parts.push(item.label.subject());
  }
  parts.push(match (&origin.rule, item.has_rules) {
    (Some(rule), _) => rule.name.as_ref().map_or_else(
      || format!("rule {}", rule.number),
      |rule_name| format!("rule {} ('{rule_name}')", rule.number),
    ),
    (None, true) => o!("non-coding sites that no rule takes"),
    (None, false) => o!("whole alignment"),
  });
  if !origin.cds.is_empty() {
    let noun = if origin.cds.len() == 1 { "CDS" } else { "CDSs" };
    parts.push(format!("{noun} {}", origin.cds.join(", ")));
  }
  if !origin.peptides.is_empty() {
    let peptides = origin
      .peptides
      .iter()
      .map(|peptide| {
        if origin.cds.len() > 1 {
          format!("{} {}", peptide.cds, peptide.peptide)
        } else {
          peptide.peptide.clone()
        }
      })
      .join(", ");
    let noun = if origin.peptides.len() == 1 {
      "peptide"
    } else {
      "peptides"
    };
    parts.push(format!("{noun} {peptides}"));
  }
  if let Some(positions) = origin.codon_positions.as_ref().filter(|positions| positions.len() < 3) {
    let noun = if positions.len() == 1 {
      "codon position"
    } else {
      "codon positions"
    };
    parts.push(format!(
      "{noun} {}",
      positions.iter().map(|position| position.get()).join(", ")
    ));
  }
  parts.push(item.length.map_or_else(
    || o!("site counts at run start"),
    |_| counted(layout.columns.len(), "site"),
  ));
  match &preview.shares {
    SharePreview::Unused => {},
    SharePreview::AtRunStart => parts.push(o!("share groups at run start")),
    SharePreview::Groups(groups) => parts.push(
      groups
        .iter()
        .position(|group| group.contains(index))
        .map_or_else(|| o!("no share group"), |number| format!("share group {}", number + 1)),
    ),
  }
  format!("{name}: {}", parts.join(", "))
}

fn annotation_lines(file: &str, annotation: &Annotation) -> Vec<String> {
  let mut lines = vec![format!("CDSs of {file}:")];
  lines.extend(annotation.cds.iter().map(|cds| format!("  {}", cds_line(cds))));
  if !annotation.notes.is_empty() {
    lines.push(format!("Notes of {file}:"));
    lines.extend(annotation.notes.iter().map(|note| {
      let level = match note.kind.level() {
        NoteLevel::Info => "info",
        NoteLevel::Warning => "warning",
      };
      let subject = note
        .subject
        .as_ref()
        .map_or_else(String::new, |subject| format!(" '{subject}'"));
      format!("  line {}{subject} ({level}): {}", note.line, note.text)
    }));
  }
  lines
}

fn cds_line(cds: &Cds) -> String {
  let gene = cds
    .gene
    .as_ref()
    .map_or_else(|| o!("no gene"), |link| format!("gene {}", link.gene));
  let segments = cds
    .segments
    .iter()
    .map(|segment| {
      let source = match segment.phase_source {
        PhaseSource::File => "from the file",
        PhaseSource::Derived => "derived from the lengths",
        PhaseSource::Assumed => "assumed",
      };
      format!(
        "{}..{} phase {} {source}",
        segment.start,
        segment.end,
        segment.phase.offset()
      )
    })
    .join("; ");
  let origin = match cds.origin {
    CdsOrigin::CdsRows => "from CDS rows",
    CdsOrigin::GeneRow => "from a gene row",
  };
  let peptides = match cds.peptides.as_slice() {
    [] => String::new(),
    [peptide] => format!(", peptide {}", peptide.label),
    peptides => format!(
      ", peptides {}",
      peptides.iter().map(|peptide| &peptide.label).join(", ")
    ),
  };
  format!(
    "{}: {gene}, strand {}, {segments}, {origin}{peptides}",
    cds.label,
    cds.strand.symbol()
  )
}
