use crate::gtr::get_gtr::GtrModel;
use crate::partition::sites::SiteRange;
use derive_more::{Display, Error};
use deser::adapters::TryFromInto;
use deser::{Deserialize, Serialize};
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use std::borrow::Cow;
use std::num::NonZeroUsize;

pub const NONCODING_NAME: &str = "noncoding";

pub const CODING_NAME: &str = "coding";

pub const OTHER_CDS_NAME: &str = "other-cds";

pub const PEPTIDE_REST_NAME: &str = "rest";

pub fn bare_name_problem(name: &str) -> Option<&'static str> {
  if name.is_empty() {
    Some("it is empty")
  } else if name.contains('/') {
    Some("it contains '/', which separates the alignment label from the partition name")
  } else if name.chars().any(char::is_control) {
    Some("it contains a control character")
  } else if name.trim() != name {
    Some("it starts or ends with a space")
  } else {
    None
  }
}

#[derive(Clone, Debug, PartialEq)]
pub struct RuleSpec {
  pub name: Option<RuleName>,
  pub selection: RuleSelection,
  pub model: Option<GtrModel>,
  pub gamma_categories: Option<NonZeroUsize>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RuleSelection {
  Coding {
    cds: Axis<String>,
    peptides: Option<Axis<String>>,
    codon_positions: Axis<CodonPosition>,
    sites: Option<Vec<SiteRange>>,
  },
  Noncoding {
    sites: Option<Vec<SiteRange>>,
  },
  Sites(Vec<SiteRange>),
  Fallback,
}

impl RuleSelection {
  pub fn sites(&self) -> Option<&[SiteRange]> {
    match self {
      Self::Coding { sites, .. } | Self::Noncoding { sites } => sites.as_deref(),
      Self::Sites(sites) => Some(sites),
      Self::Fallback => None,
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Axis<T> {
  All,
  Each,
  Rest,
  EachRest,
  Blocks(Vec<Vec<T>>),
}

impl<T> Axis<T> {
  pub const fn is_rest(&self) -> bool {
    matches!(self, Self::Rest | Self::EachRest)
  }

  pub fn has_one_block(&self) -> bool {
    match self {
      Self::All | Self::Rest => true,
      Self::Each | Self::EachRest => false,
      Self::Blocks(blocks) => blocks.len() == 1,
    }
  }

  pub fn listed(&self) -> &[Vec<T>] {
    match self {
      Self::Blocks(blocks) => blocks,
      Self::All | Self::Each | Self::Rest | Self::EachRest => &[],
    }
  }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Display, Serialize, Deserialize)]
#[deser(as = TryFromInto<u8>)]
#[display("{_0}")]
pub struct CodonPosition(u8);

impl CodonPosition {
  pub const ALL: [Self; 3] = [Self(1), Self(2), Self(3)];

  pub const fn get(self) -> u8 {
    self.0
  }

  pub(crate) const fn from_offset(offset: usize) -> Self {
    match offset % 3 {
      0 => Self(1),
      1 => Self(2),
      _ => Self(3),
    }
  }
}

impl TryFrom<u8> for CodonPosition {
  type Error = InvalidCodonPosition;

  fn try_from(position: u8) -> Result<Self, InvalidCodonPosition> {
    if (1..=3).contains(&position) {
      Ok(Self(position))
    } else {
      Err(InvalidCodonPosition {
        message: format!("codon position {position} is not 1, 2 or 3"),
      })
    }
  }
}

impl From<CodonPosition> for u8 {
  fn from(position: CodonPosition) -> Self {
    position.0
  }
}

impl JsonSchema for CodonPosition {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("CodonPosition")
  }

  fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
    json_schema!({ "type": "integer", "minimum": 1, "maximum": 3 })
  }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Display, Serialize, Deserialize)]
#[deser(as = TryFromInto<String>)]
#[display("{_0}")]
pub struct RuleName(String);

impl RuleName {
  pub fn as_str(&self) -> &str {
    &self.0
  }
}

impl TryFrom<String> for RuleName {
  type Error = InvalidRuleName;

  fn try_from(name: String) -> Result<Self, InvalidRuleName> {
    match bare_name_problem(&name) {
      Some(reason) => Err(InvalidRuleName {
        message: format!("the partition rule name '{name}' is not valid: {reason}"),
      }),
      None => Ok(Self(name)),
    }
  }
}

impl From<RuleName> for String {
  fn from(name: RuleName) -> Self {
    name.0
  }
}

impl JsonSchema for RuleName {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("RuleName")
  }

  fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
    json_schema!({ "type": "string", "minLength": 1, "pattern": "^[^/]+$" })
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidCodonPosition {
  #[error(not(source))]
  pub message: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidRuleName {
  #[error(not(source))]
  pub message: String,
}
