use crate::commands::shared::argument_error::{argument_error, argument_error_from};
use app_output::output_plan::{OutputSelection, PathPlaceholder, expand_path_template};
use eyre::Report;
use itertools::Itertools;
use serde_json::{Map, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use treetime::alphabet::alphabet::{Alphabet, AlphabetName};
use treetime::ancestral::attach::sanitize_to_alphabet;
use treetime::make_error;
use treetime_io::annotation::model::{Annotation, Cds};
use treetime_io::annotation::read::annotation_read_file;
use treetime_io::fasta::fasta_read_file;
use treetime_primitives::Seq;
use treetime_utils::error::report_to_string;
use treetime_utils::o;
use util_augur_node_data_json::{AugurNodeDataJsonAnnotationEntry, AugurNodeDataJsonAnnotationSegment};

const CDS_SELECTION_KEY: &str = "cds_selection";

const ANNOTATION_KEY: &str = "annotation";

const ALIGNMENT_KEY: &str = "alignment";

pub fn cds_names(settings: &Map<String, Value>) -> Result<Vec<String>, Report> {
  let listed = cds_selection_names(settings);
  let annotation = settings
    .get(ALIGNMENT_KEY)
    .and_then(Value::as_array)
    .and_then(|items| items.iter().find_map(|item| item.get(ANNOTATION_KEY)))
    .and_then(Value::as_str)
    .map(Path::new);
  let annotations = read_gff3_annotations(annotation, &listed)?;
  Ok(selected_cdses(&listed, &annotations))
}

pub fn translated_cds_names(
  annotation: Option<(&Annotation, &Path)>,
  listed: &[String],
) -> Result<Vec<String>, Report> {
  let entries = match annotation {
    Some((annotation, path)) => translated_annotation_entries(annotation, listed, path)?,
    None => BTreeMap::new(),
  };
  Ok(selected_cdses(listed, &entries))
}

pub fn cds_selection_names(settings: &Map<String, Value>) -> Vec<String> {
  settings
    .get(CDS_SELECTION_KEY)
    .and_then(Value::as_array)
    .map_or_else(Vec::new, |names| {
      names.iter().filter_map(Value::as_str).map(ToOwned::to_owned).collect()
    })
}

pub(crate) fn validate_aa_args(
  translations: Option<&str>,
  cdses: &[String],
  annotation: Option<&Path>,
  aa_root_sequence: Option<&Path>,
  n_alignments: usize,
  output_translations: Option<&Path>,
) -> Result<(), Report> {
  if translations.is_none() && output_translations.is_some() {
    return Err(argument_error(
      &["output_translations", "translations"],
      "--output-translations requires --translations, which names the amino-acid alignments to reconstruct",
    ));
  }

  if translations.is_none() && cdses.is_empty() && annotation.is_none() && aa_root_sequence.is_none() {
    return Ok(());
  }

  let Some(template) = translations else {
    return Err(argument_error(
      &["translations", "cds_selection", "aa_root_sequence"],
      "--translations is required when using --cds-selection or --aa-root-sequence",
    ));
  };

  if n_alignments > 1 {
    return Err(argument_error(
      &["translations", "alignment"],
      format!(
        "--translations needs exactly one --alignment file, but {n_alignments} were given: CDS coordinates refer \
         to the positions of one nucleotide alignment"
      ),
    ));
  }

  if !PathPlaceholder::Cds.is_in(template) {
    return Err(argument_error(
      &["translations"],
      format!(
        "--translations must contain a CDS placeholder ({})",
        PathPlaceholder::Cds.quoted_tokens()
      ),
    ));
  }

  if cdses.is_empty() && annotation.is_none() {
    return Err(argument_error(
      &["cds_selection", "alignment"],
      "--cds-selection must list at least one CDS, or give the alignment item an `annotation` to derive the CDS set",
    ));
  }

  let mut seen = BTreeSet::new();
  for cds in cdses {
    if cds.is_empty() {
      return Err(argument_error(
        &["cds_selection"],
        "--cds-selection must not contain an empty CDS name",
      ));
    }
    if !seen.insert(cds) {
      return Err(argument_error(
        &["cds_selection"],
        format!("--cds-selection contains duplicate CDS '{cds}'"),
      ));
    }
  }

  if let Some(template) = output_translations
    && !cdses.is_empty()
  {
    cds_output_paths(template, cdses)
      .map_err(|report| argument_error(&["output_translations", "cds_selection"], report_to_string(&report)))?;
  }

  Ok(())
}

pub(crate) fn validate_aa_files(annotation: Option<&Path>, aa_root_sequence: Option<&Path>) -> Result<(), Report> {
  validate_file_arg("The `annotation` of the alignment item", annotation)?;
  validate_file_arg("--aa-root-sequence", aa_root_sequence)
}

fn validate_file_arg(arg_name: &str, path: Option<&Path>) -> Result<(), Report> {
  if let Some(path) = path
    && !path.is_file()
  {
    return make_error!("{arg_name} '{}' does not exist or is not a file", path.display());
  }
  Ok(())
}

pub(crate) fn selected_cdses(
  listed: &[String],
  annotations: &BTreeMap<String, AugurNodeDataJsonAnnotationEntry>,
) -> Vec<String> {
  if listed.is_empty() {
    annotations.keys().cloned().collect()
  } else {
    listed.to_vec()
  }
}

pub fn cds_output_paths(template: &Path, cdses: &[String]) -> Result<BTreeMap<String, PathBuf>, Report> {
  let flag = OutputSelection::Translations.flag_name();
  let paths = expand_path_template(flag, template, PathPlaceholder::Cds, cdses)?;
  Ok(cdses.iter().cloned().zip(paths).collect())
}

pub fn translation_path(template: &str, cds: &str) -> PathBuf {
  PathBuf::from(PathPlaceholder::Cds.substitute(template, cds))
}

pub(crate) fn read_aa_root_sequences(
  path: Option<&Path>,
  cdses: &[String],
  recon_alphabet: &Alphabet,
) -> Result<BTreeMap<String, Seq>, Report> {
  let Some(path) = path else {
    return Ok(BTreeMap::new());
  };

  let read_alphabet = Alphabet::new(AlphabetName::Aa)?;
  let records = fasta_read_file(path, &read_alphabet)?;
  let mut by_cds = BTreeMap::new();
  for record in records {
    let (seq, _changed) = sanitize_to_alphabet(&record.seq, recon_alphabet);
    by_cds.insert(record.seq_name, seq);
  }

  validate_aa_root_sequence_cdses(path, &by_cds, cdses)?;

  Ok(by_cds)
}

pub(super) fn validate_aa_root_sequence_cdses(
  path: &Path,
  by_cds: &BTreeMap<String, Seq>,
  cdses: &[String],
) -> Result<(), Report> {
  for cds in cdses {
    if !by_cds.contains_key(cds) {
      return make_error!(
        "--aa-root-sequence '{}' does not contain a FASTA record for CDS '{}'",
        path.display(),
        cds
      );
    }
  }
  Ok(())
}

pub(crate) fn read_gff3_annotations(
  path: Option<&Path>,
  cdses: &[String],
) -> Result<BTreeMap<String, AugurNodeDataJsonAnnotationEntry>, Report> {
  let Some(path) = path else {
    return Ok(BTreeMap::new());
  };
  let annotation = read_translation_annotation(path)?;
  annotation_entries(&annotation, cdses, path)
}

pub(crate) fn read_translation_annotation(path: &Path) -> Result<Annotation, Report> {
  annotation_read_file(path)
    .map_err(|report| argument_error_from(report, &["alignment"], format!("annotation '{}'", path.display())))
}

pub(crate) fn translated_annotation_entries(
  annotation: &Annotation,
  cdses: &[String],
  path: &Path,
) -> Result<BTreeMap<String, AugurNodeDataJsonAnnotationEntry>, Report> {
  if cdses.is_empty() && annotation.cds.is_empty() {
    return Err(argument_error(
      &["alignment", "translations"],
      no_cds_to_translate_message(annotation, path),
    ));
  }
  annotation_entries(annotation, cdses, path)
}

fn no_cds_to_translate_message(annotation: &Annotation, path: &Path) -> String {
  let file = path.display();
  if annotation.rejected.is_empty() {
    return format!("--translations needs the CDSs of the annotation '{file}', which has no CDS");
  }
  let rejections = annotation
    .rejected
    .iter()
    .map(|rejected| {
      let line = rejected
        .lines
        .first()
        .map_or_else(String::new, |line| format!(" on line {line}"));
      let subject = rejected
        .label
        .as_ref()
        .map_or_else(|| format!("a CDS{line}"), |label| format!("CDS '{label}'{line}"));
      format!("{subject}: {}; {}", rejected.reason, rejected.fix)
    })
    .join("\n");
  let left_out = match annotation.rejected.len() {
    1 => o!("its only CDS"),
    count => format!("all {count} of its CDSs"),
  };
  format!(
    "--translations needs the CDSs of the annotation '{file}', and the annotation reader left out \
     {left_out}:\n{rejections}"
  )
}

fn annotation_entries(
  annotation: &Annotation,
  cdses: &[String],
  path: &Path,
) -> Result<BTreeMap<String, AugurNodeDataJsonAnnotationEntry>, Report> {
  select_cds(annotation, cdses, path)?
    .into_iter()
    .map(|cds| Ok((cds.label.clone(), cds_annotation(cds)?)))
    .collect()
}

fn select_cds<'a>(annotation: &'a Annotation, cdses: &[String], path: &Path) -> Result<Vec<&'a Cds>, Report> {
  if cdses.is_empty() {
    return Ok(annotation.cds.iter().collect());
  }
  let wanted: BTreeSet<&str> = cdses.iter().map(String::as_str).collect();
  if let Some(cds) = wanted
    .iter()
    .find(|cds| !annotation.cds.iter().any(|feature| feature.label == **cds))
  {
    let message = annotation
      .rejected
      .iter()
      .find(|rejected| rejected.label.as_deref() == Some(*cds))
      .map_or_else(
        || {
          format!(
            "--cds-selection names CDS '{cds}', which the annotation '{}' does not contain",
            path.display()
          )
        },
        |rejected| {
          format!(
            "--cds-selection names CDS '{cds}' of the annotation '{}', which the annotation reader left out: {}; {}",
            path.display(),
            rejected.reason,
            rejected.fix
          )
        },
      );
    return Err(argument_error(&["cds_selection", "alignment"], message));
  }
  Ok(
    annotation
      .cds
      .iter()
      .filter(|cds| wanted.contains(cds.label.as_str()))
      .collect(),
  )
}

fn cds_annotation(cds: &Cds) -> Result<AugurNodeDataJsonAnnotationEntry, Report> {
  let mut other = BTreeMap::new();
  other.insert("seqid".to_owned(), cds.sequence.as_str().into());
  let strand = Some(cds.strand.symbol().to_owned());
  let entry_type = Some("CDS".to_owned());
  let gene = cds.gene.as_ref().map(|link| link.gene.clone());

  if let [seg] = cds.segments.as_slice() {
    return Ok(AugurNodeDataJsonAnnotationEntry {
      start: Some(i64::try_from(seg.start)?),
      end: Some(i64::try_from(seg.end)?),
      strand,
      entry_type,
      gene,
      segments: None,
      other,
    });
  }

  let segments = cds
    .segments
    .iter()
    .map(|seg| {
      Ok(AugurNodeDataJsonAnnotationSegment {
        start: i64::try_from(seg.start)?,
        end: i64::try_from(seg.end)?,
        other: BTreeMap::new(),
      })
    })
    .collect::<Result<Vec<_>, Report>>()?;

  Ok(AugurNodeDataJsonAnnotationEntry {
    start: None,
    end: None,
    strand,
    entry_type,
    gene,
    segments: Some(segments),
    other,
  })
}
