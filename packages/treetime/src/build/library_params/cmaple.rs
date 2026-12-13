use crate::build::library_params::input::LibraryInput;
use crate::build::resolve::ParamArgs;
use crate::o;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use strum_macros::VariantNames;
use treetime_schema::skip_serializing_optionals;

/// Settings of the `cmaple` method: the maximum-likelihood tree search of CMAPLE.
#[derive(Clone, Debug, PartialEq, Eq, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct CmapleParams {
  /// DNA substitution model.
  pub model: CmapleModel,
}

impl CmapleParams {
  pub fn library_input(&self) -> LibraryInput {
    LibraryInput {
      model: o!(self.model.cmaple_name()),
      options: vec![],
      outgroup: None,
    }
  }
}

/// Parameters of the `cmaple` method. Each field left out takes its value from the preset.
#[derive(Clone, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct CmapleArgs {
  /// Named set of parameter values that supplies each field left out.
  pub preset: Option<CmaplePreset>,
  /// DNA substitution model.
  pub model: Option<CmapleModel>,
}

impl ParamArgs for CmapleArgs {
  type Params = CmapleParams;
  type Preset = CmaplePreset;

  fn preset(&self) -> Option<CmaplePreset> {
    self.preset
  }

  fn preset_args(preset: CmaplePreset) -> Self {
    match preset {
      CmaplePreset::Default => Self::default(),
    }
  }

  #[expect(
    clippy::unneeded_field_pattern,
    reason = "listing every field makes the compiler reject an argument field that the overlay leaves out"
  )]
  fn overlay(&self, params: CmapleParams) -> CmapleParams {
    let Self { preset: _, model } = *self;
    CmapleParams {
      model: model.unwrap_or(params.model),
    }
  }
}

/// Named set of parameter values of the `cmaple` method.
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
pub enum CmaplePreset {
  /// The GTR model.
  #[default]
  Default,
}

/// DNA substitution model of CMAPLE.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum CmapleModel {
  /// Jukes-Cantor: one rate, equal base frequencies.
  Jc,
  /// Generalized time-reversible: six rates, unequal base frequencies.
  #[default]
  Gtr,
  /// Unrestricted: twelve rates, a model that is not time-reversible.
  Unrest,
}

impl CmapleModel {
  pub const fn cmaple_name(self) -> &'static str {
    match self {
      Self::Jc => "JC",
      Self::Gtr => "GTR",
      Self::Unrest => "UNREST",
    }
  }
}
