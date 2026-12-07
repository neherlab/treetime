use derive_more::{Display, Error};

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct ResolveError {
  pub alignment: usize,
  pub rule: Option<usize>,
  pub kind: ResolveErrorKind,
  pub fix: Option<ResolveFix>,
  #[error(not(source))]
  pub message: String,
}

impl ResolveError {
  pub fn new(kind: ResolveErrorKind, alignment: usize, message: String) -> Self {
    Self {
      alignment,
      rule: None,
      kind,
      fix: None,
      message,
    }
  }

  pub fn of_rule(kind: ResolveErrorKind, alignment: usize, rule: usize, message: String) -> Self {
    Self {
      rule: Some(rule),
      ..Self::new(kind, alignment, message)
    }
  }

  #[must_use]
  pub fn with_fix(self, fix: Option<ResolveFix>) -> Self {
    Self { fix, ..self }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResolveErrorKind {
  Annotation,
  EmptyAlignment,
  RuleForm,
  RuleModel,
  RuleModelAlphabet,
  RunModelAlphabet,
  UnknownLabel,
  RejectedCds,
  PartialRest,
  UncoveredSites,
  Overlap,
  CdsWithoutSites,
  EmptyRule,
  UnnamedBlock,
  InvalidName,
  RepeatedRuleName,
  RepeatedName,
  TooFewPartitions,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ResolveFix {
  AddCdsRest,
  NameRule,
  ReplaceLabel {
    axis: LabelAxis,
    label: String,
    suggestion: String,
  },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LabelAxis {
  Cds,
  Peptides,
}
