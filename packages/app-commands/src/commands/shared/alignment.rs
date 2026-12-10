use crate::command::AppCommand;
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::input_warnings::warn_duplicate_names;
use crate::commands::shared::partition_rules::{PartitionRules, parse_nested};
#[cfg(feature = "clap")]
use crate::yaml::yaml_read_str;
#[cfg(feature = "clap")]
use clap::ValueHint;
use derive_more::{Display, Error};
use deser::adapters::TryFromInto;
use deser::{Deserialize, Serialize};
use deser_serde::Serde;
use eyre::Report;
use itertools::Itertools;
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde_json::Value;
use smart_default::SmartDefault;
use std::borrow::Cow;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use treetime::alphabet::alphabet::AlphabetName;
use treetime::progress::{LogSink, RunWarningKind};
use treetime::seq::alignment::LeafSequences;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node_names::NodeNames;
use treetime_graph::pair_by_name::pair_by_name;
use treetime_io::fasta::FastaRecord;
use treetime_primitives::Seq;
use treetime_schema::{schema_defaults, skip_serializing_optionals};
#[cfg(feature = "clap")]
use treetime_utils::error::report_to_string;
pub const ALIGNMENT_ITEM_PATH_KEY: &str = "path";

const ALIGNMENT_NAME_MAX_LENGTH: usize = 64;

const ITEM_FORMS: &str = "an alignment item is a path, or a map with the keys path, name, annotation or \
  reading_frame, and partitions";

/// Sequence alignment input shared by all commands that accept an alignment.
#[derive(Debug, Clone, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct AlignmentArgs {
  /// Aligned FASTA input: one alignment item per flag
  ///
  /// An item is a path, or a YAML or JSON map with the keys `path` (the FASTA file), `name` (the alignment label in
  /// partition names and messages), `annotation` (a GFF3 file with the CDSs of the alignment) or `reading_frame` (1, 2
  /// or 3), and `partitions` (a preset or a list of partition rules), for example `-a '{path: aln.fasta.xz, name:
  /// sc2}'`. Items are numbered by their position in the list (1, 2, ...); an item without `partitions` is one
  /// partition. `ancestral`, `optimize` and `timetree` read `annotation`, `reading_frame` and `partitions`; the other
  /// commands take only `path` and `name`. `--dry-run` lists the partitions that the items give. A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file. Use `-` to read
  /// uncompressed input from standard input (stdin); `-` may appear at most once.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      short = 'a',
      value_hint = ValueHint::FilePath,
      value_parser = parse_alignment_item,
      display_order = 1,
      help_heading = "Input data",
    )
  )]
  pub alignment: Vec<AlignmentItem>,
}

pub fn check_required_alignment_paths(paths: &[PathBuf]) -> Result<(), Report> {
  if paths.is_empty() {
    return Err(argument_error(
      &["alignment"],
      "--alignment is required: pass one or more FASTA files, or '-' to read standard input",
    ));
  }
  Ok(())
}

#[cfg(feature = "clap")]
pub fn parse_alignment_item(text: &str) -> Result<AlignmentItem, String> {
  if text.trim_start().starts_with('{') {
    yaml_read_str(text).map_err(|report| report_to_string(&report))
  } else {
    Ok(AlignmentItem::from_path(text))
  }
}

pub(crate) fn alignment_item_paths(
  command: AppCommand,
  alignments: &AlignmentList,
  translations: bool,
  alphabet: Option<AlphabetName>,
) -> Result<Vec<PathBuf>, Report> {
  let AlignmentList { setting, items } = alignments;
  let setting = *setting;
  let keys = alignment_item_keys(command);
  let error = |message: String| Err(argument_error(&[setting], message));
  let flag = format!("--{}", setting.replace('_', "-"));
  for (item, number) in items.iter().zip(1..) {
    let label = item.label(number);
    let unread = [
      ("reading_frame", item.reading_frame.is_some() && !keys.partitions),
      ("partitions", item.partitions.is_some() && !keys.partitions),
      (
        "annotation",
        item.annotation.is_some() && !keys.partitions && !keys.translation_annotation,
      ),
    ]
    .into_iter()
    .filter_map(|(key, set)| set.then_some(format!("`{key}`")))
    .collect_vec();
    if !unread.is_empty() {
      return error(format!(
        "{flag} item {label} sets {}, which `{command}` does not read: give the item as a path, or as a map with \
         `path` and `name`",
        unread.join(" and ")
      ));
    }
    if item.partitions.is_none() {
      if item.reading_frame.is_some() {
        return error(format!(
          "{flag} item {label} sets `reading_frame` without `partitions`: the reading frame only gives codon \
           positions to partition rules, so add `partitions` or leave the reading frame out"
        ));
      }
      if item.annotation.is_some() && !translations {
        let reader = if keys.translation_annotation {
          ", and no `--translations` reads it"
        } else {
          ""
        };
        return error(format!(
          "{flag} item {label} sets `annotation` without `partitions`{reader}: add `partitions`, or leave the \
           annotation out"
        ));
      }
    }
    if let Some(alphabet) = alphabet.filter(|alphabet| *alphabet != AlphabetName::Nuc)
      && (item.annotation.is_some() || item.reading_frame.is_some())
    {
      return Err(argument_error(
        &[setting, "alphabet"],
        format!(
          "{flag} item {label} sets an annotation or a reading frame, which give nucleotide positions, so it needs \
           the alphabet nuc, but the alphabet is {alphabet}"
        ),
      ));
    }
  }
  if let Some((first, second)) = items
    .iter()
    .filter_map(|item| item.name.as_ref())
    .tuple_combinations()
    .find(|(first, second)| first.as_str().eq_ignore_ascii_case(second.as_str()))
  {
    return error(format!(
      "{flag} items are named '{first}' and '{second}': alignment names must differ in more than letter case"
    ));
  }
  Ok(items.iter().map(|item| item.path.clone()).collect())
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AlignmentList {
  pub setting: &'static str,
  pub items: Vec<AlignmentItem>,
}

pub const fn alignment_item_keys(command: AppCommand) -> AlignmentItemKeys {
  match command {
    AppCommand::Ancestral => AlignmentItemKeys {
      partitions: true,
      translation_annotation: true,
    },
    AppCommand::Timetree | AppCommand::Optimize => AlignmentItemKeys {
      partitions: true,
      translation_annotation: false,
    },
    AppCommand::Prune | AppCommand::Homoplasy | AppCommand::Clock | AppCommand::Mugration | AppCommand::Build => {
      AlignmentItemKeys {
        partitions: false,
        translation_annotation: false,
      }
    },
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AlignmentItemKeys {
  pub partitions: bool,
  pub translation_annotation: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[deser(as = TryFromInto<AlignmentItemValue>)]
pub struct AlignmentItem {
  pub path: PathBuf,
  pub name: Option<AlignmentName>,
  pub annotation: Option<PathBuf>,
  pub reading_frame: Option<ReadingFrame>,
  pub partitions: Option<PartitionRules>,
}

impl AlignmentItem {
  pub fn from_path(path: impl Into<PathBuf>) -> Self {
    Self {
      path: path.into(),
      name: None,
      annotation: None,
      reading_frame: None,
      partitions: None,
    }
  }

  pub fn label(&self, number: usize) -> String {
    self
      .name
      .as_ref()
      .map_or_else(|| number.to_string(), |name| format!("{number} ('{name}')"))
  }

  fn is_bare_path(&self) -> bool {
    matches!(
      self,
      Self {
        name: None,
        annotation: None,
        reading_frame: None,
        partitions: None,
        ..
      }
    )
  }
}

impl From<PathBuf> for AlignmentItem {
  fn from(path: PathBuf) -> Self {
    Self::from_path(path)
  }
}

impl From<&str> for AlignmentItem {
  fn from(path: &str) -> Self {
    Self::from_path(path)
  }
}

impl TryFrom<AlignmentItemValue> for AlignmentItem {
  type Error = InvalidAlignmentItem;

  fn try_from(value: AlignmentItemValue) -> Result<Self, InvalidAlignmentItem> {
    let invalid = |message: String| InvalidAlignmentItem { message };
    let AlignmentItemMap {
      path,
      name,
      annotation,
      reading_frame,
      partitions,
    } = match value {
      AlignmentItemValue::Path(path) => return Ok(Self::from_path(path)),
      AlignmentItemValue::Map(map) => map,
      AlignmentItemValue::Other(value @ Value::Object(_)) => {
        return Err(invalid(
          parse_nested::<AlignmentItemMap>(&value)
            .err()
            .unwrap_or_else(|| ITEM_FORMS.to_owned()),
        ));
      },
      AlignmentItemValue::Other(other) => return Err(invalid(format!("{ITEM_FORMS}, but found {other}"))),
    };
    if annotation.is_some() && reading_frame.is_some() {
      return Err(invalid(
        "an alignment item sets `annotation` and `reading_frame`: the annotation gives the reading frame of each \
         CDS, so give one of them"
          .to_owned(),
      ));
    }
    Ok(Self {
      path,
      name,
      annotation,
      reading_frame,
      partitions,
    })
  }
}

impl From<AlignmentItem> for AlignmentItemValue {
  fn from(item: AlignmentItem) -> Self {
    if item.is_bare_path() {
      return Self::Path(item.path);
    }
    let AlignmentItem {
      path,
      name,
      annotation,
      reading_frame,
      partitions,
    } = item;
    Self::Map(AlignmentItemMap {
      path,
      name,
      annotation,
      reading_frame,
      partitions,
    })
  }
}

impl JsonSchema for AlignmentItem {
  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("AlignmentItem")
  }

  fn json_schema(generator: &mut SchemaGenerator) -> Schema {
    let map = generator.subschema_for::<AlignmentItemMap>();
    json_schema!({
      "description": "An alignment: the path of its FASTA file, or a map with the path and the settings of the \
        alignment",
      "anyOf": [
        { "type": "string", "x-path": "input" },
        map,
      ],
    })
  }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Display, Serialize, Deserialize)]
#[deser(as = TryFromInto<String>)]
#[display("{_0}")]
pub struct AlignmentName(String);

impl AlignmentName {
  pub fn as_str(&self) -> &str {
    &self.0
  }
}

impl TryFrom<String> for AlignmentName {
  type Error = InvalidAlignmentItem;

  fn try_from(name: String) -> Result<Self, InvalidAlignmentItem> {
    let mut chars = name.chars();
    let valid = chars.next().is_some_and(|first| first.is_ascii_alphanumeric())
      && chars.all(|char| char.is_ascii_alphanumeric() || matches!(char, '.' | '_' | '-'))
      && name.len() <= ALIGNMENT_NAME_MAX_LENGTH
      && !name.chars().all(|char| char.is_ascii_digit());
    if valid {
      Ok(Self(name))
    } else {
      Err(InvalidAlignmentItem {
        message: format!(
          "the alignment name '{name}' is not valid: use 1 to {ALIGNMENT_NAME_MAX_LENGTH} letters, digits, '.', '_' \
           and '-', starting with a letter or a digit, and not only digits, because digits label unnamed alignments"
        ),
      })
    }
  }
}

impl From<AlignmentName> for String {
  fn from(name: AlignmentName) -> Self {
    name.0
  }
}

impl JsonSchema for AlignmentName {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("AlignmentName")
  }

  fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
    json_schema!({
      "type": "string",
      "pattern": "^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$",
      "not": { "pattern": "^[0-9]+$" },
    })
  }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Display, Serialize, Deserialize)]
#[deser(as = TryFromInto<u8>)]
#[display("{_0}")]
pub struct ReadingFrame(u8);

impl ReadingFrame {
  pub fn get(self) -> u8 {
    self.0
  }

  pub fn first_site(self) -> NonZeroUsize {
    NonZeroUsize::MIN.saturating_add(usize::from(self.0) - 1)
  }
}

impl TryFrom<u8> for ReadingFrame {
  type Error = InvalidAlignmentItem;

  fn try_from(frame: u8) -> Result<Self, InvalidAlignmentItem> {
    if (1..=3).contains(&frame) {
      Ok(Self(frame))
    } else {
      Err(InvalidAlignmentItem {
        message: format!("the reading frame {frame} is not 1, 2 or 3"),
      })
    }
  }
}

impl From<ReadingFrame> for u8 {
  fn from(frame: ReadingFrame) -> Self {
    frame.0
  }
}

impl JsonSchema for ReadingFrame {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("ReadingFrame")
  }

  fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
    json_schema!({ "type": "integer", "minimum": 1, "maximum": 3 })
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidAlignmentItem {
  #[error(not(source))]
  pub message: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[deser(untagged)]
enum AlignmentItemValue {
  Path(PathBuf),
  Map(AlignmentItemMap),
  Other(#[deser(as = Serde)] Value),
}

/// An alignment with its settings
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
struct AlignmentItemMap {
  /// Aligned FASTA file; `-` reads uncompressed FASTA from standard input
  #[schemars(extend("x-path" = "input"))]
  path: PathBuf,

  /// Label of the alignment in partition names and messages: 1 to 64 letters, digits, `.`, `_` and `-`, starting with
  /// a letter or a digit, not only digits, and unique ignoring letter case; left out, the number of the item
  name: Option<AlignmentName>,

  /// Genome annotation (GFF3) with the CDSs and mature peptides of the alignment, whose positions are alignment
  /// columns; partition rules name its CDS and peptide labels, and `ancestral --translations` reads it. Needs the
  /// alphabet `nuc`; conflicts with `reading_frame`
  #[schemars(extend("x-path" = "input"))]
  annotation: Option<PathBuf>,

  /// Reading frame of a coding alignment without annotation: 1, 2 or 3. The site f of the frame and every later site
  /// are coding, site f has codon position 1, and the sites before f are non-coding. Needs `partitions` and the
  /// alphabet `nuc`; conflicts with `annotation`
  reading_frame: Option<ReadingFrame>,

  /// Partitions of the alignment: a preset (`cds`, `codon-positions`) or a list of partition rules; left out, the
  /// alignment is one partition
  partitions: Option<PartitionRules>,
}

pub(crate) fn pair_alignment(
  records: Vec<FastaRecord>,
  path: &Path,
  graph: &Graph,
  names: &NodeNames,
  log: &dyn LogSink,
) -> PairedAlignment {
  let pairing = pair_by_name(
    graph.get_leaves().map(|leaf| leaf.key()),
    names,
    records
      .into_iter()
      .map(|record| (record.seq_name, (record.seq, record.desc))),
  );
  warn_duplicate_names(
    log,
    RunWarningKind::DuplicateSequenceNames,
    &format!("The alignment '{}' has more than one sequence named", path.display()),
    "TreeTime uses the first sequence of each name.",
    &pairing.duplicate_entry_names,
  );
  let (seqs, descs): (NodeMap<Seq>, NodeMap<Option<String>>) = pairing
    .by_node
    .into_iter()
    .map(|(key, (seq, desc))| ((key, seq), (key, desc)))
    .unzip();
  let unmatched = pairing
    .unmatched
    .into_iter()
    .map(|(name, (seq, _))| (name, seq))
    .collect();
  PairedAlignment {
    sequences: LeafSequences::new(graph, names, seqs, unmatched),
    descs,
  }
}

pub(crate) struct PairedAlignment {
  pub(crate) sequences: LeafSequences,
  pub(crate) descs: NodeMap<Option<String>>,
}
