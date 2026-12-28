use crate::web_command::WebCommand;
use crate::working_folder::in_working_folder;
use app_commands::commands::ancestral::aa_node_data::{translated_cds_names, translation_path};
use app_commands::commands::shared::alphabet::AlphabetNameCli;
use app_commands::commands::shared::dates_input::date_parser_options;
use app_commands::commands::shared::tree_input::TreeDialectArg;
use app_commands::input_kind::InputKind;
use app_commands::json_value::SparseConfig;
use chrono::Datelike;
use deser::adapters::DisplayFromStr;
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use treetime::alphabet::alphabet::Alphabet;
use treetime::partition::coding::coding_view;
use treetime::partition::resolve::AlignmentLabel;
use treetime::partition::variable_sites::variable_site_columns;
use treetime_io::annotation::model::{Annotation, Note, RejectedCds};
use treetime_io::annotation::read::annotation_read_file;
use treetime_io::csv::{default_metadata_delimiters, default_name_candidates};
use treetime_io::dates_csv::{DateValue, InvalidDateCell, MetadataDates, MetadataTable, metadata_read_file};
use treetime_io::fasta::fasta_read_file;
use treetime_io::nwk::NewickDialect;
use treetime_io::tree::tree_read_file;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::datetime::options::DateParserOptions;
use treetime_utils::datetime::parse_date::parse_date;
use treetime_utils::io::fs::is_file;
use treetime_utils::io::json::{from_json_value, to_json_value};
use treetime_utils::make_error;

const ROUND_DAYS: [u32; 2] = [1, 15];

/// An input file of a command, as the form asks for it.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct InputSlot {
  /// Kind of the file. The setting that names it is the kind, except for an annotation, which an item of the
  /// `alignment` setting names.
  pub kind: InputKind,
  /// Whether a run of the app needs the file.
  pub need: InputNeed,
  /// Part of the file in a run that builds its tree from the alignment (setting `build_tree`). Absent for a command
  /// that cannot build its tree, and for a file that such a run reads as without the setting.
  pub build_tree_role: Option<BuildTreeRole>,
  /// Name of the input, for example `Tree`.
  pub label: String,
  /// File formats the readers accept, for example `Newick`.
  pub formats: String,
  /// File name extensions of the accepted formats, compressed forms included, without the dot.
  pub extensions: Vec<String>,
  /// Whether the setting takes a list of files.
  pub list: bool,
}

impl InputSlot {
  pub fn new(input: CommandInput, list: bool) -> Self {
    Self {
      kind: input.kind,
      need: input.need,
      build_tree_role: input.build_tree_role,
      label: input.kind.label().to_owned(),
      formats: input.kind.formats().to_owned(),
      extensions: input.kind.extensions(),
      list,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CommandInput {
  pub kind: InputKind,
  pub need: InputNeed,
  pub build_tree_role: Option<BuildTreeRole>,
}

impl CommandInput {
  pub const fn new(kind: InputKind, need: InputNeed) -> Self {
    Self {
      kind,
      need,
      build_tree_role: None,
    }
  }

  #[must_use]
  pub const fn with_build_tree_role(self, role: BuildTreeRole) -> Self {
    Self {
      build_tree_role: Some(role),
      ..self
    }
  }

  pub fn is_required(self, build_tree: bool) -> bool {
    match self.build_tree_role.filter(|_| build_tree) {
      Some(BuildTreeRole::Built) => false,
      Some(BuildTreeRole::Source) => true,
      None => self.need == InputNeed::Required,
    }
  }
}

/// How much a run of the app needs an input file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum InputNeed {
  /// The run does not start without the file.
  Required,
  /// The run starts without the file, with less information.
  Recommended,
  /// The file adds information that the run can do without.
  Optional,
}

/// Part of an input file in a run that builds its tree from the alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum BuildTreeRole {
  /// The run builds this input and reads no file for it.
  Built,
  /// The run builds the tree from this file, so it needs the file.
  Source,
}

pub fn check_inputs(request: &CheckInputsRequest, folder: &Path) -> Result<InputFacts, Report> {
  let settings = InputSettings::of(request.command, &request.config)?;
  in_working_folder(folder, || input_facts(&settings))?
}

fn input_facts(request: &InputSettings) -> Result<InputFacts, Report> {
  let alphabet = Alphabet::new(request.alphabet.map(Into::into).unwrap_or_default())?;
  let mut facts = InputFacts::default();
  let mut problem = |input: InputKind, alignment: Option<usize>, report: &Report| {
    facts.problems.push(InputProblem {
      input,
      alignment,
      message: format!("{report:#}"),
    });
  };

  let newick_dialect = request.newick_dialect.dialect();
  let tree = request
    .tree
    .as_deref()
    .map(|path| read_tree(path, newick_dialect))
    .transpose();
  let tree = tree.unwrap_or_else(|report| {
    problem(InputKind::Tree, None, &report);
    None
  });
  let tip_names: Option<BTreeSet<&str>> = tree.as_ref().map(|(_, tips)| tips.iter().map(String::as_str).collect());

  let alignments = request
    .alignment
    .iter()
    .map(InputItem::path)
    .enumerate()
    .filter_map(|(index, path)| {
      let number = index + 1;
      match read_alignment(path, number, &alphabet, tip_names.as_ref()) {
        Ok(read) => Some(read),
        Err(report) => {
          problem(InputKind::Alignment, Some(number), &report);
          None
        },
      }
    })
    .collect_vec();

  let id_candidates = if request.metadata_id_columns.is_empty() {
    default_name_candidates()
  } else {
    request.metadata_id_columns.clone()
  };
  let delimiters = if request.metadata_delimiters.is_empty() {
    default_metadata_delimiters()
  } else {
    request.metadata_delimiters.clone()
  };
  let metadata = request
    .metadata
    .as_deref()
    .map(|path| {
      let date_options = date_parser_options(request.date_format.as_deref())?;
      read_metadata(
        path,
        &delimiters,
        &id_candidates,
        request.date_column.as_deref(),
        &date_options,
      )
    })
    .transpose()
    .unwrap_or_else(|report| {
      problem(InputKind::Metadata, None, &report);
      None
    });

  let (metadata, metadata_names, date_problem) = match metadata {
    Some(read) => (Some(read.facts), Some(read.names), read.date_problem),
    None => (None, None, None),
  };
  if let Some(report) = date_problem {
    problem(InputKind::Metadata, None, &report);
  }

  let annotations: Vec<AnnotationFacts> = izip!(&request.alignment, 1..)
    .filter_map(|(item, number)| {
      let path = item.annotation()?;
      let length = alignments
        .iter()
        .find(|(alignment, _)| alignment.number == number)
        .and_then(|(alignment, _)| (alignment.min_length == alignment.max_length).then_some(alignment.max_length));
      let label = AlignmentLabel {
        number,
        name: item.name().map(str::to_owned),
      };
      match read_annotation(path, &label, length) {
        Ok((annotation, fit_problem)) => {
          if let Some(report) = fit_problem {
            problem(InputKind::Annotation, Some(number), &report);
          }
          Some(annotation)
        },
        Err(report) => {
          problem(InputKind::Annotation, Some(number), &report);
          None
        },
      }
    })
    .collect();

  let tips = tree.as_ref().map(|(_, tips)| tips);
  facts.alignments = alignments
    .into_iter()
    .map(|(alignment, names)| AlignmentFacts {
      tips_without_sequence: tips.map(|tips| missing(tips, &names)),
      ..alignment
    })
    .collect();
  if let Some((tree, tips)) = tree {
    facts.tips_without_metadata = metadata_names.as_ref().map(|names| missing(&tips, names));
    facts.tree = Some(tree);
  }
  if let Some(template) = &request.translations {
    let annotation = annotations.first();
    match translated_cds_names(
      annotation.map(|facts| (&facts.annotation, facts.path.as_path())),
      &request.cds_selection,
    ) {
      Ok(cdses) => facts.missing_translations = missing_translations(template, cdses)?,
      Err(report) => facts.problems.push(InputProblem {
        input: InputKind::Annotation,
        alignment: annotation.map(|facts| facts.alignment),
        message: format!("{report:#}"),
      }),
    }
  }
  facts.annotations = annotations;
  facts.metadata = metadata;
  Ok(facts)
}

fn missing_translations(template: &str, cdses: Vec<String>) -> Result<Vec<MissingTranslation>, Report> {
  cdses
    .into_iter()
    .map(|cds| MissingTranslation {
      path: translation_path(template, &cds),
      cds,
    })
    .map(|missing| Ok((!is_file(&missing.path)?).then_some(missing)))
    .flatten_ok()
    .collect()
}

/// A command configuration whose input files to inspect before a run.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct CheckInputsRequest {
  /// Command the configuration is for.
  pub command: WebCommand,
  /// Settings of the command; the input files and the metadata settings are read from it, the rest is ignored.
  pub config: SparseConfig,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[deser(default)]
struct InputSettings {
  tree: Option<PathBuf>,
  #[deser(as = DisplayFromStr)]
  newick_dialect: TreeDialectArg,
  metadata: Option<PathBuf>,
  alignment: Vec<InputItem>,
  alphabet: Option<AlphabetNameCli>,
  metadata_id_columns: Vec<String>,
  metadata_delimiters: Vec<char>,
  date_column: Option<String>,
  date_format: Option<String>,
  translations: Option<String>,
  cds_selection: Vec<String>,
}

pub fn input_check_keys() -> Result<Vec<String>, Report> {
  match to_json_value(&InputSettings::default())? {
    Value::Object(settings) => Ok(settings.into_iter().map(|(key, _)| key).collect()),
    other => make_error!("the input settings serialize to {other} in place of an object"),
  }
}

impl InputSettings {
  fn of(command: WebCommand, config: &Map<String, Value>) -> Result<Self, Report> {
    let settings: Self = from_json_value(&Value::Object(config.clone())).wrap_err("When reading the input settings")?;
    let reads = |kind: InputKind| command.inputs().iter().any(|input| input.kind == kind);
    Ok(Self {
      tree: settings.tree.filter(|_| reads(InputKind::Tree)),
      metadata: settings.metadata.filter(|_| reads(InputKind::Metadata)),
      alignment: if reads(InputKind::Alignment) {
        settings.alignment
      } else {
        vec![]
      },
      ..settings
    })
  }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[deser(untagged)]
enum InputItem {
  Path(PathBuf),
  Map(InputItemFiles),
}

impl InputItem {
  fn path(&self) -> &Path {
    match self {
      Self::Path(path) | Self::Map(InputItemFiles { path, .. }) => path,
    }
  }

  fn annotation(&self) -> Option<&Path> {
    match self {
      Self::Path(_) => None,
      Self::Map(files) => files.annotation.as_deref(),
    }
  }

  fn name(&self) -> Option<&str> {
    match self {
      Self::Path(_) => None,
      Self::Map(files) => files.name.as_deref(),
    }
  }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct InputItemFiles {
  path: PathBuf,
  name: Option<String>,
  annotation: Option<PathBuf>,
}

/// Facts about the input files of a run, read with the readers the commands use.
#[derive(Clone, Debug, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct InputFacts {
  /// Facts about the tree, when it could be read.
  pub tree: Option<TreeFacts>,
  /// Facts about each alignment file that could be read, in the order of the alignment setting.
  pub alignments: Vec<AlignmentFacts>,
  /// Facts about the annotation of each alignment item that names one and whose file could be read, in the order of
  /// the alignment setting.
  #[schemars(default)]
  #[deser(default)]
  pub annotations: Vec<AnnotationFacts>,
  /// Facts about the metadata table, when it could be read.
  pub metadata: Option<MetadataFacts>,
  /// Tree tips without a metadata row; present when both the tree and the metadata could be read.
  pub tips_without_metadata: Option<Vec<String>>,
  /// Inputs that could not be read, with the reason.
  pub problems: Vec<InputProblem>,
  /// Amino-acid alignments that the translations template names for the selected CDSs and that the run lacks.
  #[schemars(default)]
  #[deser(default)]
  pub missing_translations: Vec<MissingTranslation>,
}

/// An amino-acid alignment that the translations template names and that the run lacks.
#[derive(Clone, Debug, JsonSchema, Serialize, Deserialize)]
pub struct MissingTranslation {
  /// CDS whose alignment the file holds.
  pub cds: String,
  /// Path that the template gives for the CDS.
  pub path: PathBuf,
}

/// An input that could not be read.
#[derive(Clone, Debug, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct InputProblem {
  /// Input the problem concerns.
  pub input: InputKind,
  /// Number of the alignment item the problem concerns, for an alignment or annotation problem: its position in the
  /// alignment setting, from 1.
  pub alignment: Option<usize>,
  /// The error, with its causes.
  pub message: String,
}

fn read_tree(path: &Path, dialect: NewickDialect) -> Result<(TreeFacts, Vec<String>), Report> {
  let parsed = tree_read_file(path, dialect)?;
  let graph = &parsed.graph;
  let (unnamed_tips, named_tips): (Vec<_>, Vec<_>) = graph
    .get_leaves()
    .map(|leaf| leaf.key())
    .partition(|key| parsed.unnamed_nodes.contains(key));
  let internal = graph.get_internal_nodes().collect_vec();
  let named_tips = named_tips
    .into_iter()
    .map(|key| parsed.names.pairing_name(key).to_owned())
    .collect_vec();
  let facts = TreeFacts {
    tips: graph.num_leaves(),
    internal_nodes: internal.len(),
    polytomies: internal.iter().filter(|node| node.outbound().len() > 2).count(),
    unnamed_tips: unnamed_tips.len(),
    duplicate_node_names: parsed.duplicate_names.clone(),
  };
  Ok((facts, named_tips))
}

/// Facts about a tree.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct TreeFacts {
  /// Number of tips.
  pub tips: usize,
  /// Number of internal nodes, the root included.
  pub internal_nodes: usize,
  /// Number of internal nodes with more than two children.
  pub polytomies: usize,
  /// Number of tips without a name.
  pub unnamed_tips: usize,
  /// Node names that occur more than once, tips and internal nodes alike, sorted.
  pub duplicate_node_names: Vec<String>,
}

fn read_alignment(
  path: &Path,
  number: usize,
  alphabet: &Alphabet,
  tips: Option<&BTreeSet<&str>>,
) -> Result<(AlignmentFacts, BTreeSet<String>), Report> {
  let records = fasta_read_file(path, alphabet)?;
  let names = records.iter().map(|record| record.seq_name.clone()).collect_vec();
  let unique = records.iter().unique_by(|record| &record.seq_name).collect_vec();
  let lengths = unique.iter().map(|record| record.seq.len()).collect_vec();
  let min_length = lengths.iter().copied().min().unwrap_or(0);
  let max_length = lengths.iter().copied().max().unwrap_or(0);
  let variable_sites = tips.filter(|_| min_length == max_length).map(|tips| {
    let tip_sequences = unique
      .iter()
      .filter(|record| tips.contains(record.seq_name.as_str()))
      .map(|record| &record.seq)
      .collect_vec();
    variable_site_columns(max_length, &tip_sequences, alphabet)
      .into_iter()
      .map(|column| column + 1)
      .collect()
  });
  let facts = AlignmentFacts {
    number,
    path: path.to_path_buf(),
    sequences: records.len(),
    min_length,
    max_length,
    duplicate_names: duplicates(&names),
    tips_without_sequence: None,
    variable_sites,
  };
  Ok((facts, names.into_iter().collect()))
}

/// Facts about one alignment file.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct AlignmentFacts {
  /// Alignment number of the file: its position in the alignment setting, from 1.
  pub number: usize,
  /// Path of the file, as the alignment setting gives it.
  pub path: PathBuf,
  /// Number of sequences.
  pub sequences: usize,
  /// Length of the shortest sequence.
  pub min_length: usize,
  /// Length of the longest sequence; equal to `min_length` for an alignment.
  pub max_length: usize,
  /// Sequence names that occur more than once in the file.
  pub duplicate_names: Vec<String>,
  /// Tree tips without a sequence in the file; present when the tree could be read.
  pub tips_without_sequence: Option<Vec<String>>,
  /// Sites, numbered from 1, where the sequences of the tree's tips have no common state, gaps and `N` left out: the
  /// sites that need a change on every tree. Records of other names, such as a reference or an internal node, do not
  /// count, as in the run. Present when the sequences are aligned and the tree could be read.
  pub variable_sites: Option<Vec<usize>>,
}

fn read_annotation(
  path: &Path,
  alignment: &AlignmentLabel,
  alignment_length: Option<usize>,
) -> Result<(AnnotationFacts, Option<Report>), Report> {
  let annotation = annotation_read_file(path)?;
  let length = alignment_length.or(match annotation.sequences.as_slice() {
    [region] => Some(region.end),
    _ => None,
  });
  let view = length
    .map(|length| coding_view(&annotation, &path.display().to_string(), length, alignment))
    .transpose();
  let (view, fit_problem) = match view {
    Ok(view) => (view, None),
    Err(error) => (None, Some(Report::new(error))),
  };
  let facts = AnnotationFacts {
    alignment: alignment.number,
    path: path.to_path_buf(),
    cds: izip!(0.., &annotation.cds)
      .map(|(index, cds)| CdsFacts {
        label: cds.label.clone(),
        gene: cds.gene.as_ref().map(|link| link.gene.clone()),
        coding_length: cds.coding_length(),
        owned_sites: view.as_ref().map(|view| view.cds()[index].owned_sites),
        peptides: cds.peptides.iter().map(|peptide| peptide.label.clone()).collect(),
      })
      .collect(),
    rejected: annotation.rejected.clone(),
    notes: annotation.notes.clone(),
    annotation,
  };
  Ok((facts, fit_problem))
}

/// Facts about the annotation of one alignment item.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct AnnotationFacts {
  /// Number of the alignment item whose `annotation` names the file: its position in the alignment setting, from 1.
  pub alignment: usize,
  /// Path of the file, as the item gives it.
  pub path: PathBuf,
  /// CDSs that the reader accepted, in file order.
  pub cds: Vec<CdsFacts>,
  /// CDSs that the reader left out, with the reason and the fix.
  pub rejected: Vec<RejectedCds>,
  /// Notes of the reader, in file order.
  pub notes: Vec<Note>,
  /// The annotation as the reader returns it; `check-config` resolves the partition rules of the item with it.
  pub annotation: Annotation,
}

/// Facts about one CDS of an annotation.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct CdsFacts {
  /// Label of the CDS, which partition rules name.
  pub label: String,
  /// Name of the gene that the CDS belongs to, when the file links one.
  pub gene: Option<String>,
  /// Number of sites the CDS codes, over all its segments.
  pub coding_length: usize,
  /// Number of alignment sites the CDS owns: a site inside several CDSs belongs to the longest. Present when the
  /// length of the alignment is known (from the alignment file, else from the `##sequence-region` line) and the
  /// annotation fits it.
  pub owned_sites: Option<usize>,
  /// Labels of the mature peptides of the CDS.
  pub peptides: Vec<String>,
}

fn read_metadata(
  path: &Path,
  delimiters: &[char],
  id_candidates: &[String],
  date_column: Option<&str>,
  date_options: &DateParserOptions,
) -> Result<MetadataRead, Report> {
  metadata_read_file(path, delimiters, id_candidates, None, date_column)
    .map(|table| metadata_summary(table, date_options))
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    result_defaulted,
    reason = "a table without a date column has no date facts, which the summary shows as `None`"
  )
)]
pub(crate) fn metadata_summary(table: MetadataTable, date_options: &DateParserOptions) -> MetadataRead {
  let (dates, date_problem) = if table.date_column.is_ok() {
    match table.dates(date_options) {
      Ok(dates) => (Some(date_facts(dates, date_options)), None),
      Err(report) => (None, Some(report)),
    }
  } else {
    (None, None)
  };
  MetadataRead {
    names: table.rows.iter().map(|row| row.name.clone()).collect(),
    facts: MetadataFacts {
      rows: table.rows.len(),
      columns: table.columns,
      id_column: table.id_column,
      date_column: table.date_column.ok(),
      dates,
    },
    date_problem,
  }
}

pub(crate) struct MetadataRead {
  pub(crate) facts: MetadataFacts,
  pub(crate) names: BTreeSet<String>,
  pub(crate) date_problem: Option<Report>,
}

/// Facts about a metadata table.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct MetadataFacts {
  /// Number of data rows.
  pub rows: usize,
  /// Column names, in file order.
  pub columns: Vec<String>,
  /// Column that holds the sample names.
  pub id_column: String,
  /// Column that holds the sampling dates, when one was found.
  pub date_column: Option<String>,
  /// Facts about the sampling dates, when the date column could be read.
  pub dates: Option<DateFacts>,
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    result_defaulted,
    reason = "a date that does not parse as a calendar day has no day of month to count"
  )
)]
fn date_facts(MetadataDates { rows: dates, invalid }: MetadataDates, options: &DateParserOptions) -> DateFacts {
  let exact_days = dates
    .iter()
    .filter_map(|(_, date)| {
      let date = date.as_ref()?;
      if !matches!(date.value, DateValue::Exact(_)) || date.raw.parse::<f64>().is_ok() {
        return None;
      }
      parse_date(&date.raw, options).ok().map(|parsed| parsed.day())
    })
    .collect_vec();
  DateFacts {
    readable: dates.iter().filter(|(_, date)| date.is_some()).count(),
    unreadable: dates
      .iter()
      .filter(|(_, date)| date.is_none())
      .map(|(name, _)| name.clone())
      .collect(),
    invalid,
    exact_days: exact_days.len(),
    on_day_1_or_15: exact_days.iter().filter(|day| ROUND_DAYS.contains(day)).count(),
  }
}

/// Facts about the sampling dates of a metadata table.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct DateFacts {
  /// Samples with a date the date parser reads.
  pub readable: usize,
  /// Samples whose date cannot be read, by name.
  pub unreadable: Vec<String>,
  /// Samples with an invalid date, such as `2021-02-29`, with the cell and the reason; a run stops on them unless it allows invalid dates.
  pub invalid: Vec<InvalidDateCell>,
  /// Samples whose date is a calendar day.
  pub exact_days: usize,
  /// Samples whose date is a calendar day on the 1st or 15th of a month, which often marks a date rounded to the month.
  pub on_day_1_or_15: usize,
}

fn missing(tips: &[String], names: &BTreeSet<String>) -> Vec<String> {
  tips.iter().filter(|tip| !names.contains(*tip)).cloned().collect()
}

fn duplicates(names: &[String]) -> Vec<String> {
  names
    .iter()
    .counts()
    .into_iter()
    .filter(|(_, count)| *count > 1)
    .map(|(name, _)| name.clone())
    .sorted()
    .collect()
}
