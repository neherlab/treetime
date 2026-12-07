use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use treetime_schema::skip_serializing_optionals;

#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct Annotation {
  pub sequences: Vec<SequenceRegion>,
  pub cds: Vec<Cds>,
  pub rejected: Vec<RejectedCds>,
  pub genes: Vec<Gene>,
  pub notes: Vec<Note>,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct SequenceRegion {
  pub id: String,
  pub start: usize,
  pub end: usize,
  pub circular: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct Cds {
  pub label: String,
  pub id: Option<String>,
  pub sequence: String,
  pub strand: Strand,
  pub strand_source: StrandSource,
  pub segments: Vec<Segment>,
  pub partial: PartialEnds,
  pub exceptions: Vec<Exception>,
  pub gene: Option<GeneLink>,
  pub peptides: Vec<Peptide>,
  pub origin: CdsOrigin,
  pub lines: Vec<usize>,
}

impl Cds {
  pub fn coding_length(&self) -> usize {
    self.segments.iter().map(Segment::length).sum()
  }
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct Segment {
  pub start: usize,
  pub end: usize,
  pub phase: Phase,
  pub phase_source: PhaseSource,
  pub line: usize,
}

impl Segment {
  pub const fn length(&self) -> usize {
    self.end - self.start + 1
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Strand {
  Forward,
  Reverse,
}

impl Strand {
  pub const fn symbol(self) -> &'static str {
    match self {
      Self::Forward => "+",
      Self::Reverse => "-",
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum StrandSource {
  File,
  Parent,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum Phase {
  Zero,
  One,
  Two,
}

impl Phase {
  pub(crate) const fn from_offset(offset: usize) -> Self {
    match offset % 3 {
      0 => Self::Zero,
      1 => Self::One,
      _ => Self::Two,
    }
  }

  pub const fn offset(self) -> usize {
    match self {
      Self::Zero => 0,
      Self::One => 1,
      Self::Two => 2,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum PhaseSource {
  File,
  Derived,
  Assumed,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct PartialEnds {
  pub five_prime: bool,
  pub three_prime: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, JsonSchema, Serialize, Deserialize)]
pub struct Exception {
  pub kind: ExceptionKind,
  pub value: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum ExceptionKind {
  Exception,
  TranslExcept,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct GeneLink {
  pub gene: String,
  pub kind: GeneLinkKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum GeneLinkKind {
  Parent,
  Name,
  GeneRow,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum CdsOrigin {
  CdsRows,
  GeneRow,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct Peptide {
  pub label: String,
  pub id: Option<String>,
  pub segments: Vec<Span>,
  pub link: PeptideLink,
  pub lines: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct Span {
  pub start: usize,
  pub end: usize,
  pub line: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum PeptideLink {
  Parent,
  Containment,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct RejectedCds {
  pub label: Option<String>,
  pub id: Option<String>,
  pub sequence: String,
  pub origin: CdsOrigin,
  pub lines: Vec<usize>,
  pub reason: String,
  pub fix: String,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct Gene {
  pub label: Option<String>,
  pub id: Option<String>,
  pub sequence: String,
  pub strand: Option<Strand>,
  pub start: usize,
  pub end: usize,
  pub biotype: Option<String>,
  pub pseudo: bool,
  pub lines: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct Note {
  pub kind: NoteKind,
  pub line: usize,
  pub subject: Option<String>,
  pub text: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum NoteKind {
  CdsFromGene,
  GeneNotConverted,
  GeneWithoutCds,
  PhaseDerived,
  #[schemars(rename = "phase-assumed-0")]
  #[deser(rename = "phase-assumed-0")]
  PhaseAssumed0,
  StrandFromParent,
  CdsRejected,
  PeptideAttached,
  PeptideRejected,
}

impl NoteKind {
  pub const fn level(self) -> NoteLevel {
    match self {
      Self::GeneNotConverted | Self::CdsRejected | Self::PeptideRejected => NoteLevel::Warning,
      Self::CdsFromGene
      | Self::GeneWithoutCds
      | Self::PhaseDerived
      | Self::PhaseAssumed0
      | Self::StrandFromParent
      | Self::PeptideAttached => NoteLevel::Info,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum NoteLevel {
  Info,
  Warning,
}
