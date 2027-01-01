use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::input_warnings::warn_duplicate_names;
use crate::commands::shared::sequence_inputs::read_alignment_records;
use eyre::{Report, WrapErr};
use itertools::{Either, Itertools, izip};
use std::collections::{BTreeMap, BTreeSet};
use std::iter;
use std::path::{Path, PathBuf};
use treetime::alphabet::alphabet::Alphabet;
use treetime::progress::{LogSink, RunWarningKind};
use treetime::seq::alignment::common_length;
use treetime::seq::gap_fill::GapFill;
use treetime::seq::gap_fill::apply_gap_fill;
use treetime_io::fasta::{FastaRecord, fasta_records};
use treetime_primitives::Seq;
use treetime_utils::fmt::string::name_list;
use treetime_utils::io::file::open_file_or_stdin;

pub(crate) fn read_build_alignment(
  alignments: &[PathBuf],
  alphabet: &Alphabet,
  gap_fill: GapFill,
  log: &dyn LogSink,
) -> Result<BuildAlignment, Report> {
  let files: Vec<Vec<FastaRecord>> = alignments
    .iter()
    .map(|path| read_alignment_records(path, alphabet, Some(gap_fill)))
    .try_collect()?;
  for (path, records) in izip!(alignments, &files) {
    warn_duplicate_names(
      log,
      RunWarningKind::DuplicateSequenceNames,
      &format!("The alignment '{}' has more than one sequence named", path.display()),
      "TreeTime uses the first sequence of each name.",
      &first_sequence_of_each_name(path, records).duplicates,
    );
  }
  join_build_alignment(alignments, &files)
}

pub(crate) fn stream_build_alignment<T>(
  path: &Path,
  alphabet: &Alphabet,
  gap_fill: GapFill,
  log: &dyn LogSink,
  build: impl FnOnce(&mut dyn Iterator<Item = Result<(String, Seq), Report>>) -> Result<T, Report>,
) -> Result<StreamedBuild<T>, Report> {
  let reader = open_file_or_stdin(path)?;
  let mut fasta = fasta_records(reader, alphabet);
  let mut seen = BTreeSet::new();
  let mut duplicates = vec![];
  let mut descs = BTreeMap::new();
  let mut n_records = 0;
  let mut length = None;
  let mut exhausted = false;
  let built = {
    let mut records = iter::from_fn(|| {
      let next = fasta.by_ref().find_map(|record| {
        let FastaRecord {
          seq_name,
          desc,
          mut seq,
        } = match record {
          Ok(record) => record,
          Err(error) => return Some(Err(error)),
        };
        n_records += 1;
        if !first_of_name(&mut seen, &seq_name) {
          duplicates.push(seq_name);
          return None;
        }
        if let Some(desc) = desc {
          descs.insert(seq_name.clone(), desc);
        }
        apply_gap_fill(&mut seq, gap_fill, alphabet.gap(), alphabet.unknown());
        if length.is_none() {
          length = Some(seq.len());
        }
        Some(Ok((seq_name, seq)))
      });
      if next.is_none() && !exhausted {
        exhausted = true;
        warn_duplicate_names(
          log,
          RunWarningKind::DuplicateSequenceNames,
          &format!("The alignment '{}' has more than one sequence named", path.display()),
          "TreeTime uses the first sequence of each name.",
          &duplicates,
        );
      }
      next
    });
    build(&mut records).wrap_err_with(|| format!("When building a tree from the alignment '{}'", path.display()))?
  };
  Ok(StreamedBuild {
    built,
    descs,
    n_records,
    length,
  })
}

pub(crate) struct StreamedBuild<T> {
  pub(crate) built: T,
  pub(crate) descs: BTreeMap<String, String>,
  pub(crate) n_records: usize,
  pub(crate) length: Option<usize>,
}

pub(crate) fn join_build_alignment(
  alignments: &[PathBuf],
  files: &[Vec<FastaRecord>],
) -> Result<BuildAlignment, Report> {
  let files = izip!(alignments, files)
    .map(|(path, records)| first_sequence_of_each_name(path, records))
    .collect_vec();
  let mut lengths = Vec::with_capacity(files.len());
  for file in &files {
    let length = common_length(file.sequences.iter().copied())
      .wrap_err_with(|| format!("In alignment '{}'", file.path.display()))?;
    lengths.push(length);
  }
  let Some((first, rest)) = files.split_first() else {
    return Ok(BuildAlignment {
      names: vec![],
      seqs: vec![],
      lengths: vec![],
    });
  };
  for other in rest {
    check_same_samples(first, other)?;
  }
  let by_name = files
    .iter()
    .map(|file| file.sequences.iter().copied().collect::<BTreeMap<_, _>>())
    .collect_vec();
  let names = first.sequences.iter().map(|(name, _)| (*name).to_owned()).collect_vec();
  let seqs = names
    .iter()
    .map(|name| {
      by_name
        .iter()
        .flat_map(|sequences| sequences[name.as_str()].iter().copied())
        .collect()
    })
    .collect();
  Ok(BuildAlignment { names, seqs, lengths })
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct BuildAlignment {
  pub(crate) names: Vec<String>,
  pub(crate) seqs: Vec<Seq>,
  pub(crate) lengths: Vec<usize>,
}

fn first_sequence_of_each_name<'a>(path: &'a Path, records: &'a [FastaRecord]) -> AlignmentFile<'a> {
  let mut seen = BTreeSet::new();
  let (sequences, duplicates): (Vec<_>, Vec<_>) = records.iter().partition_map(|record| {
    if first_of_name(&mut seen, &record.seq_name) {
      Either::Left((record.seq_name.as_str(), &record.seq))
    } else {
      Either::Right(record.seq_name.clone())
    }
  });
  AlignmentFile {
    path,
    sequences,
    duplicates,
  }
}

fn first_of_name(seen: &mut BTreeSet<String>, name: &str) -> bool {
  name.is_empty() || seen.insert(name.to_owned())
}

fn check_same_samples(first: &AlignmentFile<'_>, other: &AlignmentFile<'_>) -> Result<(), Report> {
  let names = |file: &AlignmentFile<'_>| {
    file
      .sequences
      .iter()
      .map(|(name, _)| (*name).to_owned())
      .collect::<BTreeSet<_>>()
  };
  let (first_names, other_names) = (names(first), names(other));
  let missing = first_names.difference(&other_names).cloned().collect_vec();
  let extra = other_names.difference(&first_names).cloned().collect_vec();
  if missing.is_empty() && extra.is_empty() {
    return Ok(());
  }
  let (first_path, other_path) = (first.path.display(), other.path.display());
  let differences = [
    (!missing.is_empty()).then(|| format!("'{other_path}' lacks {}", name_list(&missing))),
    (!extra.is_empty()).then(|| format!("'{other_path}' has {}, which '{first_path}' lacks", name_list(&extra))),
  ]
  .into_iter()
  .flatten()
  .join("; ");
  Err(argument_error(
    &["alignment"],
    format!(
      "The tree build joins the --alignment files by sample name and needs the same samples in each file, but \
       {differences}"
    ),
  ))
}

struct AlignmentFile<'a> {
  path: &'a Path,
  sequences: Vec<(&'a str, &'a Seq)>,
  duplicates: Vec<String>,
}
