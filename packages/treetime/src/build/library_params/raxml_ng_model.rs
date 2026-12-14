use crate::build::library_params::input::{
  LIBRARY_COUNT_MAX, check_below, check_count, check_finite, check_range, check_values_above, format_real, format_reals,
};
use crate::build::library_params::model::{DnaSubstitution, RATE_CATEGORIES_MAX, RATE_CATEGORIES_MIN};
use crate::build::params::{InvalidBuildParam, check_above, check_min};
use crate::o;
use deser::{Deserialize, Serialize};
use itertools::{Itertools, chain};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use treetime_schema::skip_serializing_optionals;

pub const RAXMLNG_MODEL_SELECTION: &str = "DNA";

/// Model of RAxML-NG (`--model`).
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgModel {
  /// The model that the model selection of RAxML-NG picks for the alignment (`--model DNA`).
  Auto,
  /// The given substitution model, base frequencies, invariable sites, rate variation, and ascertainment bias
  /// correction.
  #[default]
  Specified(RaxmlNgModelSpec),
}

impl RaxmlNgModel {
  pub(crate) fn validate(&self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Auto => Ok(()),
      Self::Specified(spec) => spec.validate(),
    }
  }

  pub fn model_string(&self) -> String {
    match self {
      Self::Auto => o!(RAXMLNG_MODEL_SELECTION),
      Self::Specified(spec) => spec.model_string(),
    }
  }
}

/// Substitution model of RAxML-NG with its components. The default is `GTR+G4m`.
#[derive(Clone, Debug, Default, PartialEq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RaxmlNgModelSpec {
  /// DNA substitution model, under its RAxML-NG name.
  pub substitution: DnaSubstitution,
  /// Fixed substitution rates in the order A-C, A-G, A-T, C-G, C-T, G-T, one per free rate of the substitution model
  /// (`GTR{1/2/1/1/2/1}`). Empty: RAxML-NG estimates the rates.
  #[schemars(inner(range(min = f64::MIN_POSITIVE)))]
  pub substitution_rates: Vec<f64>,
  /// Base frequencies.
  pub frequencies: RaxmlNgFrequencies,
  /// Share of invariable sites.
  pub invariable_sites: RaxmlNgInvariableSites,
  /// Rate variation across sites.
  pub rates: RaxmlNgRates,
  /// Ascertainment bias correction, for alignments that contain only variable sites.
  pub ascertainment_bias: RaxmlNgAscertainmentBias,
}

impl RaxmlNgModelSpec {
  fn validate(&self) -> Result<(), InvalidBuildParam> {
    check_values_above("model.substitution_rates", &self.substitution_rates, 0.0)?;
    self.frequencies.validate()?;
    self.invariable_sites.validate()?;
    self.rates.validate()?;
    self.ascertainment_bias.validate()
  }

  fn model_string(&self) -> String {
    let Self {
      substitution,
      substitution_rates,
      frequencies,
      invariable_sites,
      rates,
      ascertainment_bias,
    } = self;
    chain!(
      [o!(substitution.raxml_ng_name())],
      braced(substitution_rates),
      frequencies.component(),
      invariable_sites.component(),
      rates.component(),
      ascertainment_bias.component(),
    )
    .join("")
  }
}

/// Base frequencies of the substitution model in RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgFrequencies {
  /// The base frequencies of the substitution model: equal for models with equal base frequencies, else estimated by
  /// maximum likelihood.
  #[default]
  Default,
  /// Base frequencies counted in the alignment (`+FC`).
  Counted,
  /// Base frequencies estimated by maximum likelihood (`+FO`).
  Estimated,
  /// Fixed base frequencies (`+FU{a/c/g/t}`).
  Fixed(BaseValues),
}

impl RaxmlNgFrequencies {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::Default | Self::Counted | Self::Estimated => Ok(()),
      Self::Fixed(values) => check_values_above("model.frequencies", &values.to_vec(), 0.0),
    }
  }

  fn component(self) -> Option<String> {
    match self {
      Self::Default => None,
      Self::Counted => Some(o!("+FC")),
      Self::Estimated => Some(o!("+FO")),
      Self::Fixed(values) => Some(format!("+FU{{{}}}", format_reals(&values.to_vec()))),
    }
  }
}

/// One value per base.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct BaseValues {
  /// Value of A.
  #[default = 0.25]
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub a: f64,
  /// Value of C.
  #[default = 0.25]
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub c: f64,
  /// Value of G.
  #[default = 0.25]
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub g: f64,
  /// Value of T.
  #[default = 0.25]
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub t: f64,
}

impl BaseValues {
  fn to_vec(self) -> Vec<f64> {
    vec![self.a, self.c, self.g, self.t]
  }
}

/// Share of invariable sites in RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgInvariableSites {
  /// No invariable sites.
  #[default]
  None,
  /// Share estimated by maximum likelihood (`+I`).
  Estimated,
  /// Share of the invariable sites of the alignment (`+IC`).
  Empirical,
  /// Fixed share (`+IU{p}`).
  Fixed {
    /// Share of invariable sites, from 0 to below 1.
    #[schemars(range(min = 0.0), extend("exclusiveMaximum" = 1.0))]
    proportion: f64,
  },
}

impl RaxmlNgInvariableSites {
  fn validate(self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None | Self::Estimated | Self::Empirical => Ok(()),
      Self::Fixed { proportion } => {
        check_min("model.invariable_sites.proportion", proportion, 0.0)?;
        check_below("model.invariable_sites.proportion", proportion, 1.0)
      },
    }
  }

  fn component(self) -> Option<String> {
    match self {
      Self::None => None,
      Self::Estimated => Some(o!("+I")),
      Self::Empirical => Some(o!("+IC")),
      Self::Fixed { proportion } => Some(format!("+IU{{{}}}", format_real(proportion))),
    }
  }
}

/// Rate variation across sites in RAxML-NG.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgRates {
  /// One rate for all sites.
  None,
  /// Rates of a discrete gamma distribution (`+G<n>`).
  #[default]
  Gamma(RaxmlNgGamma),
  /// Rates and weights free of a distribution, the FreeRate model (`+R<n>`).
  FreeRate(RaxmlNgFreeRate),
}

impl RaxmlNgRates {
  fn validate(&self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None => Ok(()),
      Self::Gamma(RaxmlNgGamma { categories, alpha, .. }) => {
        check_range(
          "model.rates.categories",
          *categories,
          RATE_CATEGORIES_MIN,
          RATE_CATEGORIES_MAX,
        )?;
        alpha.map_or(Ok(()), |alpha| {
          check_finite("model.rates.alpha", alpha)?;
          check_above("model.rates.alpha", alpha, 0.0)
        })
      },
      Self::FreeRate(RaxmlNgFreeRate {
        categories,
        rates,
        weights,
      }) => {
        check_range(
          "model.rates.categories",
          *categories,
          RATE_CATEGORIES_MIN,
          RATE_CATEGORIES_MAX,
        )?;
        check_values_above("model.rates.rates", rates, 0.0)?;
        check_values_above("model.rates.weights", weights, 0.0)
      },
    }
  }

  fn component(&self) -> Option<String> {
    match self {
      Self::None => None,
      Self::Gamma(RaxmlNgGamma {
        categories,
        mode,
        alpha,
      }) => Some(
        chain!(
          [format!("+G{categories}{}", mode.suffix())],
          alpha.map(|alpha| format!("{{{}}}", format_real(alpha)))
        )
        .join(""),
      ),
      Self::FreeRate(RaxmlNgFreeRate {
        categories,
        rates,
        weights,
      }) => {
        let values = match (rates.is_empty(), weights.is_empty()) {
          (true, true) => None,
          (false, true) => Some(format!("{{{}}}", format_reals(rates))),
          (false, false) => Some(format!("{{{}}}{{{}}}", format_reals(rates), format_reals(weights))),
          (true, false) => Some(format!("{{}}{{{}}}", format_reals(weights))),
        };
        Some(chain!([format!("+R{categories}")], values).join(""))
      },
    }
  }
}

/// Discrete gamma distribution of rates in RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields, transform = skip_serializing_optionals)]
#[deser(default, deny_unknown_fields, skip_serializing_optionals)]
pub struct RaxmlNgGamma {
  /// Number of rate categories.
  #[default = 4]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = RATE_CATEGORIES_MAX))]
  pub categories: usize,
  /// Rate of each category.
  pub mode: RaxmlNgGammaMode,
  /// Fixed shape parameter alpha (`+G4m{0.5}`). Left out: RAxML-NG estimates it.
  #[schemars(extend("exclusiveMinimum" = 0.0))]
  pub alpha: Option<f64>,
}

/// Rate of each category of the discrete gamma distribution in RAxML-NG.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum RaxmlNgGammaMode {
  /// Mean of the category (`+G<n>m`), the default of RAxML-NG.
  #[default]
  Mean,
  /// Median of the category (`+G<n>a`).
  Median,
}

impl RaxmlNgGammaMode {
  const fn suffix(self) -> &'static str {
    match self {
      Self::Mean => "m",
      Self::Median => "a",
    }
  }
}

/// FreeRate model in RAxML-NG.
#[derive(Clone, Debug, PartialEq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RaxmlNgFreeRate {
  /// Number of rate categories.
  #[default = 4]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = RATE_CATEGORIES_MAX))]
  pub categories: usize,
  /// Fixed rate of each category (`+R4{r1/r2/r3/r4}`). Empty with empty weights: RAxML-NG estimates both.
  #[schemars(inner(range(min = f64::MIN_POSITIVE)))]
  pub rates: Vec<f64>,
  /// Fixed weight of each category (`+R4{...}{w1/w2/w3/w4}`). Empty with fixed rates: RAxML-NG uses equal weights;
  /// requires `rates`.
  #[schemars(inner(range(min = f64::MIN_POSITIVE)))]
  pub weights: Vec<f64>,
}

/// Ascertainment bias correction in RAxML-NG, for alignments that contain only variable sites.
#[derive(Clone, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum RaxmlNgAscertainmentBias {
  /// No correction.
  #[default]
  None,
  /// The correction of Lewis (`+ASC_LEWIS`).
  Lewis,
  /// The correction of Felsenstein with the number of invariable sites left out of the alignment
  /// (`+ASC_FELS{w}`).
  Felsenstein {
    /// Number of invariable sites left out of the alignment.
    #[schemars(range(max = LIBRARY_COUNT_MAX))]
    weight: usize,
  },
  /// The correction of Stamatakis with the number of invariable sites of each base left out of the alignment
  /// (`+ASC_STAM{a/c/g/t}`).
  Stamatakis(Box<RaxmlNgStamatakisCounts>),
}

impl RaxmlNgAscertainmentBias {
  fn validate(&self) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None | Self::Lewis => Ok(()),
      Self::Felsenstein { weight } => check_count("model.ascertainment_bias.weight", *weight, 0),
      Self::Stamatakis(counts) => {
        let RaxmlNgStamatakisCounts { a, c, g, t } = **counts;
        [a, c, g, t]
          .into_iter()
          .try_for_each(|count| check_count("model.ascertainment_bias", count, 0))
      },
    }
  }

  fn component(&self) -> Option<String> {
    match self {
      Self::None => None,
      Self::Lewis => Some(o!("+ASC_LEWIS")),
      Self::Felsenstein { weight } => Some(format!("+ASC_FELS{{{weight}}}")),
      Self::Stamatakis(counts) => {
        let RaxmlNgStamatakisCounts { a, c, g, t } = **counts;
        Some(format!("+ASC_STAM{{{a}/{c}/{g}/{t}}}"))
      },
    }
  }
}

/// Numbers of invariable sites of each base left out of the alignment, for the correction of Stamatakis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RaxmlNgStamatakisCounts {
  /// Number of left-out invariable sites of A.
  #[schemars(range(max = LIBRARY_COUNT_MAX))]
  pub a: usize,
  /// Number of left-out invariable sites of C.
  #[schemars(range(max = LIBRARY_COUNT_MAX))]
  pub c: usize,
  /// Number of left-out invariable sites of G.
  #[schemars(range(max = LIBRARY_COUNT_MAX))]
  pub g: usize,
  /// Number of left-out invariable sites of T.
  #[schemars(range(max = LIBRARY_COUNT_MAX))]
  pub t: usize,
}

fn braced(values: &[f64]) -> Option<String> {
  (!values.is_empty()).then(|| format!("{{{}}}", format_reals(values)))
}
