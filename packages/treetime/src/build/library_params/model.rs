use crate::build::library_params::input::check_range;
use crate::build::params::InvalidBuildParam;
use deser::{Deserialize, Serialize};
use schemars::JsonSchema;
use smart_default::SmartDefault;

pub const RATE_CATEGORIES_MIN: usize = 2;
pub const RATE_CATEGORIES_MAX: usize = 1000;

/// DNA substitution model, with its IQ-TREE name and, where it differs, its RAxML-NG name. The rates are those of the substitutions A-C, A-G, A-T, C-G, C-T, G-T; A-G
/// and C-T are transitions, the others transversions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum DnaSubstitution {
  /// `JC`: one rate, equal base frequencies.
  Jc,
  /// `F81`: one rate, unequal base frequencies.
  F81,
  /// `K2P` (RAxML-NG `K80`): one transition rate and one transversion rate, equal base frequencies.
  K2p,
  /// `HKY`: one transition rate and one transversion rate, unequal base frequencies.
  Hky,
  /// `TNe` (RAxML-NG `TN93ef`): two transition rates and one transversion rate, equal base frequencies.
  Tne,
  /// `TN` (RAxML-NG `TN93`): two transition rates and one transversion rate, unequal base frequencies.
  Tn,
  /// `K3P` (RAxML-NG `K81`): one transition rate, transversion rates A-C = G-T and A-T = C-G, equal base frequencies.
  K3p,
  /// `K3Pu` (RAxML-NG `K81uf`): one transition rate, transversion rates A-C = G-T and A-T = C-G, unequal base frequencies.
  K3pu,
  /// `TPM2`: one transition rate, transversion rates A-C = A-T and C-G = G-T, equal base frequencies.
  Tpm2,
  /// `TPM2u` (RAxML-NG `TPM2uf`): one transition rate, transversion rates A-C = A-T and C-G = G-T, unequal base frequencies.
  Tpm2u,
  /// `TPM3`: one transition rate, transversion rates A-C = C-G and A-T = G-T, equal base frequencies.
  Tpm3,
  /// `TPM3u` (RAxML-NG `TPM3uf`): one transition rate, transversion rates A-C = C-G and A-T = G-T, unequal base frequencies.
  Tpm3u,
  /// `TIMe` (RAxML-NG `TIM1`): two transition rates, transversion rates A-C = G-T and A-T = C-G, equal base frequencies.
  Time,
  /// `TIM` (RAxML-NG `TIM1uf`): two transition rates, transversion rates A-C = G-T and A-T = C-G, unequal base frequencies.
  Tim,
  /// `TIM2e` (RAxML-NG `TIM2`): two transition rates, transversion rates A-C = A-T and C-G = G-T, equal base frequencies.
  Tim2e,
  /// `TIM2` (RAxML-NG `TIM2uf`): two transition rates, transversion rates A-C = A-T and C-G = G-T, unequal base frequencies.
  Tim2,
  /// `TIM3e` (RAxML-NG `TIM3`): two transition rates, transversion rates A-C = C-G and A-T = G-T, equal base frequencies.
  Tim3e,
  /// `TIM3` (RAxML-NG `TIM3uf`): two transition rates, transversion rates A-C = C-G and A-T = G-T, unequal base frequencies.
  Tim3,
  /// `TVMe` (RAxML-NG `TVMef`): one transition rate and four transversion rates, equal base frequencies.
  Tvme,
  /// `TVM`: one transition rate and four transversion rates, unequal base frequencies.
  Tvm,
  /// `SYM`: six rates, equal base frequencies.
  Sym,
  /// `GTR`: six rates, unequal base frequencies.
  #[default]
  Gtr,
}

impl DnaSubstitution {
  pub const fn iqtree_name(self) -> &'static str {
    match self {
      Self::Jc => "JC",
      Self::F81 => "F81",
      Self::K2p => "K2P",
      Self::Hky => "HKY",
      Self::Tne => "TNe",
      Self::Tn => "TN",
      Self::K3p => "K3P",
      Self::K3pu => "K3Pu",
      Self::Tpm2 => "TPM2",
      Self::Tpm2u => "TPM2u",
      Self::Tpm3 => "TPM3",
      Self::Tpm3u => "TPM3u",
      Self::Time => "TIMe",
      Self::Tim => "TIM",
      Self::Tim2e => "TIM2e",
      Self::Tim2 => "TIM2",
      Self::Tim3e => "TIM3e",
      Self::Tim3 => "TIM3",
      Self::Tvme => "TVMe",
      Self::Tvm => "TVM",
      Self::Sym => "SYM",
      Self::Gtr => "GTR",
    }
  }

  pub const fn raxml_ng_name(self) -> &'static str {
    match self {
      Self::Jc => "JC",
      Self::F81 => "F81",
      Self::K2p => "K80",
      Self::Hky => "HKY",
      Self::Tne => "TN93ef",
      Self::Tn => "TN93",
      Self::K3p => "K81",
      Self::K3pu => "K81uf",
      Self::Tpm2 => "TPM2",
      Self::Tpm2u => "TPM2uf",
      Self::Tpm3 => "TPM3",
      Self::Tpm3u => "TPM3uf",
      Self::Time => "TIM1",
      Self::Tim => "TIM1uf",
      Self::Tim2e => "TIM2",
      Self::Tim2 => "TIM2uf",
      Self::Tim3e => "TIM3",
      Self::Tim3 => "TIM3uf",
      Self::Tvme => "TVMef",
      Self::Tvm => "TVM",
      Self::Sym => "SYM",
      Self::Gtr => "GTR",
    }
  }
}

/// Rate variation across sites of IQ-TREE.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
#[deser(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum SiteRates {
  /// One rate for all sites.
  #[default]
  None,
  /// Rates of a discrete gamma distribution (`+G`).
  Gamma(RateCategories),
  /// Rates and weights free of a distribution, the FreeRate model (`+R`).
  FreeRate(RateCategories),
}

impl SiteRates {
  pub(crate) fn validate(self, field: &'static str) -> Result<(), InvalidBuildParam> {
    match self {
      Self::None => Ok(()),
      Self::Gamma(RateCategories { categories }) | Self::FreeRate(RateCategories { categories }) => {
        check_range(field, categories, RATE_CATEGORIES_MIN, RATE_CATEGORIES_MAX)
      },
    }
  }
}

/// Number of rate categories.
#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct RateCategories {
  /// Number of rate categories.
  #[default = 4]
  #[schemars(range(min = RATE_CATEGORIES_MIN, max = RATE_CATEGORIES_MAX))]
  pub categories: usize,
}
