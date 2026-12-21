use crate::build::library_params::input::{LibraryInput, check_range};
use crate::build::library_params::model::RATE_CATEGORIES_MIN;
use crate::build::params::InvalidBuildParam;
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

pub const FASTTREE_CATEGORIES_MAX: usize = 1000;

/// Parameters of the `fasttree` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct FasttreeArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<FasttreePreset>,
  /// Nucleotide substitution model.
  pub model: Option<FasttreeModel>,
  /// Rate variation across sites.
  pub rates: Option<FasttreeRates>,
}

impl ParamArgs for FasttreeArgs {
  type Params = FasttreeParams;
  type Preset = FasttreePreset;

  fn preset(&self) -> Option<FasttreePreset> {
    self.preset
  }

  fn preset_args(preset: FasttreePreset) -> Self {
    match preset {
      FasttreePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: FasttreeParams) -> FasttreeParams {
    let Self {
      preset: _,
      model,
      rates,
    } = *self;
    FasttreeParams {
      model: model.unwrap_or(params.model),
      rates: rates.unwrap_or(params.rates),
    }
  }
}

/// Settings of the `fasttree` method: the approximately-maximum-likelihood tree search of FastTree, without support
/// values.
#[derive(Clone, Debug, PartialEq, Eq, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct FasttreeParams {
  /// Nucleotide substitution model.
  pub model: FasttreeModel,
  /// Rate variation across sites.
  pub rates: FasttreeRates,
}

impl FasttreeParams {
  pub fn validate(&self) -> Result<(), InvalidBuildParam> {
    self.rates.validate("rates.categories")
  }

  pub fn library_input(&self) -> LibraryInput {
    LibraryInput {
      model: String::new(),
      options: chain!(
        [o!("-nt"), o!("-nosupport")],
        self.model.options(),
        self.rates.options()
      )
      .collect_vec(),
      outgroup: None,
    }
  }
}

/// Named set of parameter values of the `fasttree` method.
#[derive(
  Clone,
  Copy,
  Debug,
  PartialEq,
  Eq,
  SmartDefault,
  strum_macros::Display,
  VariantNames,
  JsonSchema,
  Serialize,
  Deserialize,
)]
#[strum(serialize_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum FasttreePreset {
  /// The nucleotide defaults of FastTree: the Jukes-Cantor model with 20 CAT rate categories.
  #[default]
  Default,
}

/// Nucleotide substitution model of FastTree and VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum FasttreeModel {
  /// Jukes-Cantor: one rate, equal base frequencies.
  #[default]
  Jc,
  /// Generalized time-reversible: six rates, unequal base frequencies (FastTree `-gtr`).
  Gtr,
}

impl FasttreeModel {
  pub(crate) fn options(self) -> Option<String> {
    match self {
      Self::Jc => None,
      Self::Gtr => Some(o!("-gtr")),
    }
  }
}

/// Rate variation across sites in FastTree and VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum FasttreeRates {
  /// One rate for all sites (FastTree `-nocat`).
  None,
  /// CAT approximation: each site takes the rate of one of a fixed number of categories (FastTree `-cat`).
  #[default]
  Cat(FasttreeCat),
}

impl FasttreeRates {
  pub(crate) fn validate(self, field: &'static str) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None => Ok(()),
      Self::Cat(FasttreeCat { categories, .. }) => {
        check_range(field, categories, RATE_CATEGORIES_MIN, FASTTREE_CATEGORIES_MAX)
      },
    }
  }

  pub(crate) fn options(self) -> Vec<String> {
    match self {
      Self::None => vec![o!("-nocat")],
      Self::Cat(FasttreeCat { categories, gamma }) => {
        chain!([o!("-cat"), categories.to_string()], gamma.then(|| o!("-gamma"))).collect_vec()
      },
    }
  }
}

/// CAT approximation of the rate variation across sites in FastTree and VeryFastTree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct FasttreeCat {
  /// Number of rate categories.
  #[default = 20]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = FASTTREE_CATEGORIES_MAX))]
  pub categories: usize,
  /// After the search, rescale the branch lengths to a discrete gamma distribution of rates with the same number of
  /// categories (FastTree `-gamma`).
  pub gamma: bool,
}
