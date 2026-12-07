use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::gtr::gamma::GammaRates;
use crate::gtr::gtr::{GTR, Mu};
use crate::gtr::partition_model::PartitionModel;
use crate::gtr::shared_params::SharedParam;
use crate::partition::sites::SiteRange;
use crate::progress::LogSink;
use crate::progress_info;
use crate::{make_error, make_internal_error};
use bon::bon;
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use ndarray::{Array1, Array2, array};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::path::PathBuf;
use strum_macros::Display;
use treetime_utils::adapters::{Array2Rows, ArrayVec};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::io::json::{JsonPretty, json_write_str};

pub(crate) const UNIT_RATE: f64 = 1.0;

pub(crate) fn log_gtr(gtr: &GTR, model_name: GtrModelName, log: &dyn LogSink) -> Result<(), Report> {
  let output = GtrOutput::builder().gtr(gtr).model_name(model_name).build();
  let json = json_write_str(&output, JsonPretty(true)).wrap_err("When writing the GTR model as JSON")?;
  progress_info!(log, "GTR model initialized:\n{json}");
  Ok(())
}

pub fn model_states(alphabet: &Alphabet, gtr: &GTR) -> Result<Vec<String>, Report> {
  let n_states = gtr.pi().len();
  if n_states != alphabet.n_canonical() {
    return make_internal_error!(
      "A model with {n_states} states does not fit the {} alphabet with {} states",
      alphabet.name(),
      alphabet.n_canonical()
    );
  }
  Ok((0..n_states).map(|index| alphabet.char(index).to_string()).collect())
}

/// Substitution models of a run: the alignment files of the run, and one entry per partition that has a model, in partition order.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
pub struct ModelOutput {
  /// Unit of branch length in which the rates `mu` of the sequence models and the `indel_rate` of the alignments apply; absent for trait models.
  #[deser(skip_serializing_if = Option::is_none)]
  pub branch_length_unit: Option<BranchLengthUnit>,
  /// Molecular clock of the run; timetree only.
  #[deser(skip_serializing_if = Option::is_none)]
  pub clock: Option<ClockOutput>,
  /// Alignment files of the run, in the order of the `--alignment` list; absent for runs without alignments.
  #[deser(default, skip_serializing_if = Vec::is_empty)]
  #[schemars(default)]
  pub alignments: Vec<AlignmentModel>,
  /// Model entries in partition order.
  pub models: Vec<ModelEntry>,
  /// Share groups of the run: the partitions that share model parameters, from `--shared-params` or the default groups; absent for trait models.
  #[deser(skip_serializing_if = Option::is_none)]
  pub shared_params: Option<Vec<ShareGroupOutput>>,
}

/// Partitions that share model parameters in one fit; every partition keeps its own relative rate `mu`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct ShareGroupOutput {
  /// Numbers of the member partitions, as `partition` of the sequence models, in ascending order.
  pub partitions: Vec<usize>,
  /// Parameters that the members share.
  pub params: Vec<SharedParam>,
}

/// Unit of branch length of a tree.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Display, Serialize, Deserialize, JsonSchema)]
#[strum(serialize_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
pub enum BranchLengthUnit {
  /// Expected substitutions per site, as in the trees of `optimize` and the divergence tree of `timetree`.
  SubstitutionsPerSite,
  /// Years, as in the time tree of `timetree`.
  Years,
}

/// Molecular clock of the run that wrote the model document.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ClockOutput {
  /// Clock rate of the run: expected substitutions per site per year. The rate of a partition per year is `rate * mu`.
  pub rate: f64,
  /// Whether the run used a relaxed clock (`--relax`). Each branch then has its own rate multiplier, which no output carries, so `rate` alone does not convert the time tree into substitutions per site.
  pub relaxed: bool,
}

/// One alignment file of a run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct AlignmentModel {
  /// Alignment number: the position of the file in the `--alignment` list, starting at 1.
  pub alignment: usize,
  /// Path of the alignment file.
  pub path: PathBuf,
  /// Number of sites of the alignment file.
  pub sites: usize,
  /// Expected insertion and deletion events per alignment file per unit of branch length, in `branch_length_unit`; absent when the run has no indel term.
  #[deser(skip_serializing_if = Option::is_none)]
  pub indel_rate: Option<f64>,
}

/// Substitution model of one entry of the model document.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[deser(tag = "kind", rename_all = "kebab-case")]
#[schemars(tag = "kind", rename_all = "kebab-case")]
pub enum ModelEntry {
  /// Model of one partition: a set of sites of one alignment file.
  Sequence(SequenceModel),
  /// Model of the states of one discrete trait.
  Trait(TraitModel),
}

/// Substitution model of one partition: a set of sites of one alignment file.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
pub struct SequenceModel {
  /// Partition number, starting at 1, in the order of the partitions of the run, which `--dry-run` lists.
  pub partition: usize,
  /// Full name of the partition, such as `ORF1ab.cp3`, or `sc2/ORF1ab.cp3` in a run with two or more alignments; absent for partitions without a name.
  #[deser(skip_serializing_if = Option::is_none)]
  pub name: Option<String>,
  /// Number of the alignment file of the partition, as in `alignments`.
  pub alignment: usize,
  /// Number of sites of the partition: the number of columns that `site_ranges` cover.
  pub sites: usize,
  /// Sites of the partition as 1-based columns of the alignment file, in ranges `a`, `a-b` or `a-b\k` (every k-th column from a to b).
  pub site_ranges: Vec<SiteRange>,
  /// Characters of the states in the order of the rows and columns of `W` and the entries of `pi`.
  pub states: Vec<String>,
  /// Model parameters.
  #[deser(flatten)]
  #[schemars(flatten)]
  pub model: GtrOutput,
  /// Discrete gamma rate variation across the sites of the partition; absent without `--gamma-categories`.
  #[deser(skip_serializing_if = Option::is_none)]
  pub gamma: Option<GammaOutput>,
}

/// Discrete gamma rate variation across the sites of one partition, with the mean-rate categories of Yang (1994).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct GammaOutput {
  /// Number of rate categories; each category holds the same share of the sites.
  pub categories: usize,
  /// Shape alpha of the gamma distribution with mean 1: small values mean that few sites carry most changes.
  pub shape: f64,
  /// Rate of each category relative to the partition rate `mu`, from slow to fast; the rates have mean 1.
  pub rates: Vec<f64>,
}

impl GammaOutput {
  pub fn new(gamma: &GammaRates) -> Option<Self> {
    gamma.shape().map(|shape| Self {
      categories: gamma.categories(),
      shape,
      rates: gamma.rates().to_vec(),
    })
  }
}

/// Substitution model of the states of one discrete trait.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
pub struct TraitModel {
  /// Metadata column of the trait.
  pub attribute: String,
  /// Trait states in the order of the rows and columns of `W` and the entries of `pi`.
  pub states: Vec<String>,
  /// Model parameters.
  #[deser(flatten)]
  #[schemars(flatten)]
  pub model: GtrOutput,
}

/// Parameters of a GTR substitution model.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
pub struct GtrOutput {
  /// Whether the model was inferred from the data or taken by name.
  pub(crate) model_type: GtrModelType,
  /// Name of the model.
  pub(crate) model_name: GtrModelName,
  /// Overall substitution rate: expected substitutions per site per unit of branch length, in the `branch_length_unit` of the document; for a trait model, per unit of branch length of the tree.
  pub(crate) mu: f64,
  /// Equilibrium frequencies of the states.
  #[deser(as = ArrayVec)]
  #[schemars(with = "Vec<f64>")]
  pub(crate) pi: Array1<f64>,
  /// Symmetric exchange rates between the states.
  #[deser(as = Array2Rows)]
  #[deser(rename = "W")]
  #[schemars(with = "Vec<Vec<f64>>", rename = "W")]
  pub(crate) w: Array2<f64>,
  /// Number of states.
  pub(crate) n_states: usize,
}

#[bon]
impl GtrOutput {
  #[builder]
  pub fn new(gtr: &GTR, model_name: GtrModelName) -> Self {
    let model_type = match model_name {
      GtrModelName::Infer => GtrModelType::Inferred,
      _ => GtrModelType::Named,
    };
    Self {
      model_type,
      model_name,
      mu: gtr.mu(),
      pi: gtr.pi().clone(),
      w: gtr.W().clone(),
      n_states: gtr.pi().len(),
    }
  }

  pub fn model_name(&self) -> GtrModelName {
    self.model_name
  }

  pub fn mu(&self) -> f64 {
    self.mu
  }

  pub fn pi(&self) -> &Array1<f64> {
    &self.pi
  }

  pub fn w(&self) -> &Array2<f64> {
    &self.w
  }
}

/// Origin of the parameters of a GTR model.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[deser(rename_all = "kebab-case")]
#[schemars(rename_all = "kebab-case")]
pub enum GtrModelType {
  Named,
  Inferred,
  Custom,
}

#[derive(Clone, Debug, PartialEq, SmartDefault)]
pub enum GtrModel {
  #[default]
  Infer,
  JC69(JC69Params),
  K80(K80Params),
  F81(F81Params),
  HKY85(HKY85Params),
  T92(T92Params),
  TN93(TN93Params),
  Jtt92(Jtt92Params),
  Given(Box<GivenModel>),
}

impl GtrModel {
  pub fn name(&self) -> GtrModelName {
    match self {
      Self::Infer => GtrModelName::Infer,
      Self::JC69(_) => GtrModelName::JC69,
      Self::K80(_) => GtrModelName::K80,
      Self::F81(_) => GtrModelName::F81,
      Self::HKY85(_) => GtrModelName::HKY85,
      Self::T92(_) => GtrModelName::T92,
      Self::TN93(_) => GtrModelName::TN93,
      Self::Jtt92(_) => GtrModelName::Jtt92,
      Self::Given(given) => given.name,
    }
  }

  pub const fn alphabet(&self) -> Option<AlphabetName> {
    match self {
      Self::Infer | Self::Given(_) => None,
      Self::JC69(JC69Params { alphabet, .. })
      | Self::K80(K80Params { alphabet, .. })
      | Self::F81(F81Params { alphabet, .. })
      | Self::HKY85(HKY85Params { alphabet, .. })
      | Self::T92(T92Params { alphabet, .. })
      | Self::TN93(TN93Params { alphabet, .. })
      | Self::Jtt92(Jtt92Params { alphabet, .. }) => Some(*alphabet),
    }
  }

  pub const fn is_infer(&self) -> bool {
    matches!(self, Self::Infer)
  }

  pub const fn is_given(&self) -> bool {
    matches!(self, Self::Given(_))
  }

  pub fn given_mu(&self) -> Option<f64> {
    match self {
      Self::Infer => None,
      Self::Given(given) => Some(given.model.gtr().mu()),
      Self::JC69(JC69Params { mu, .. })
      | Self::K80(K80Params { mu, .. })
      | Self::F81(F81Params { mu, .. })
      | Self::HKY85(HKY85Params { mu, .. })
      | Self::T92(T92Params { mu, .. })
      | Self::TN93(TN93Params { mu, .. })
      | Self::Jtt92(Jtt92Params { mu, .. }) => *mu,
    }
  }

  pub fn build(&self, alphabet: AlphabetName) -> Result<GTR, Report> {
    if let Some(pi) = self.frequencies() {
      check_frequency_count(pi, alphabet)?;
    }
    match self.clone() {
      Self::Infer => {
        make_internal_error!("The model 'infer' is fitted from the data and has no parameters to build from")
      },
      Self::JC69(params) => jc69(JC69Params { alphabet, ..params }),
      Self::K80(params) => k80(K80Params { alphabet, ..params }),
      Self::F81(params) => f81(F81Params { alphabet, ..params }),
      Self::HKY85(params) => hky85(HKY85Params { alphabet, ..params }),
      Self::T92(params) => t92(T92Params { alphabet, ..params }),
      Self::TN93(params) => tn93(TN93Params { alphabet, ..params }),
      Self::Jtt92(params) => jtt92(Jtt92Params { alphabet, ..params }),
      Self::Given(given) => Ok(given.model.gtr().clone()),
    }
  }

  pub(crate) fn given_gamma(&self) -> Option<&GammaRates> {
    match self {
      Self::Given(given) => Some(given.model.gamma()),
      Self::Infer
      | Self::JC69(_)
      | Self::K80(_)
      | Self::F81(_)
      | Self::HKY85(_)
      | Self::T92(_)
      | Self::TN93(_)
      | Self::Jtt92(_) => None,
    }
  }

  pub(crate) fn frequencies(&self) -> Option<&Array1<f64>> {
    match self {
      Self::F81(F81Params { pi, .. }) | Self::HKY85(HKY85Params { pi, .. }) | Self::TN93(TN93Params { pi, .. }) => {
        pi.as_ref()
      },
      Self::Infer | Self::JC69(_) | Self::K80(_) | Self::T92(_) | Self::Jtt92(_) | Self::Given(_) => None,
    }
  }
}

impl From<GtrModelName> for GtrModel {
  fn from(name: GtrModelName) -> Self {
    match name {
      GtrModelName::Infer => Self::Infer,
      GtrModelName::JC69 => Self::JC69(JC69Params::default()),
      GtrModelName::K80 => Self::K80(K80Params::default()),
      GtrModelName::F81 => Self::F81(F81Params::default()),
      GtrModelName::HKY85 => Self::HKY85(HKY85Params::default()),
      GtrModelName::T92 => Self::T92(T92Params::default()),
      GtrModelName::TN93 => Self::TN93(TN93Params::default()),
      GtrModelName::Jtt92 => Self::Jtt92(Jtt92Params::default()),
    }
  }
}

#[derive(Clone, Debug, PartialEq)]
pub struct GivenModel {
  pub name: GtrModelName,
  pub model: PartitionModel,
}

#[derive(
  Copy, Debug, Clone, PartialEq, Eq, PartialOrd, Ord, SmartDefault, Display, JsonSchema, Serialize, Deserialize,
)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum GtrModelName {
  /// Infer GTR parameters from data via Fitch parsimony substitution counts.
  #[default]
  Infer,
  #[schemars(rename = "jc69")]
  #[deser(rename = "jc69")]
  JC69,
  K80,
  F81,
  #[schemars(rename = "hky85")]
  #[deser(rename = "hky85")]
  HKY85,
  T92,
  #[schemars(rename = "tn93")]
  #[deser(rename = "tn93")]
  TN93,
  Jtt92,
}

impl GtrModelName {
  pub const fn alphabet_requirement(self) -> Option<AlphabetRequirement> {
    match self {
      Self::K80 | Self::HKY85 | Self::T92 | Self::TN93 => Some(AlphabetRequirement::NucleotideRates),
      Self::Jtt92 => Some(AlphabetRequirement::AminoAcidMatrix),
      Self::Infer | Self::JC69 | Self::F81 => None,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlphabetRequirement {
  NucleotideRates,
  AminoAcidMatrix,
}

impl AlphabetRequirement {
  pub const fn alphabet(self) -> AlphabetName {
    match self {
      Self::NucleotideRates => AlphabetName::Nuc,
      Self::AminoAcidMatrix => AlphabetName::AaNoStop,
    }
  }

  pub const fn reason(self) -> &'static str {
    match self {
      Self::NucleotideRates => "it sets rates between nucleotides",
      Self::AminoAcidMatrix => "its matrix holds the 20 amino acids without the stop '*'",
    }
  }
}

fn check_frequency_count(pi: &Array1<f64>, alphabet: AlphabetName) -> Result<(), Report> {
  let n_states = Alphabet::new(alphabet)?.n_canonical();
  if pi.len() == n_states {
    Ok(())
  } else {
    make_error!(
      "--model-params item pi: the alphabet {alphabet} has {n_states} states, so pi needs {n_states} comma-separated \
       frequencies, one per state, but got {}",
      pi.len()
    )
  }
}

pub fn jc69(JC69Params { mu, alphabet }: JC69Params) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();
  let W = Some(Array2::<f64>::ones((n_states, n_states)));
  let pi = Array1::<f64>::ones(n_states);
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct JC69Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}

pub fn k80(K80Params { mu, kappa, alphabet }: K80Params) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();
  let W = Some(create_transversion_transition_W(&alphabet, kappa)?);
  let pi = Array1::<f64>::ones(n_states) / n_states.to_f64_exact();
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct K80Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default = 0.1]
  pub kappa: f64,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}

pub fn f81(F81Params { mu, pi, alphabet }: F81Params) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();
  let W = Some(Array2::<f64>::ones((n_states, n_states)));
  let pi = pi.unwrap_or_else(|| Array1::<f64>::ones(n_states) / n_states.to_f64_exact());
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Clone, Debug, PartialEq, SmartDefault)]
pub struct F81Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default(None)]
  pub pi: Option<Array1<f64>>,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}

pub fn hky85(
  HKY85Params {
    mu,
    kappa,
    pi,
    alphabet,
  }: HKY85Params,
) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();
  let W = Some(create_transversion_transition_W(&alphabet, kappa)?);
  let pi = pi.unwrap_or_else(|| Array1::<f64>::ones(n_states) / n_states.to_f64_exact());
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Clone, Debug, PartialEq, SmartDefault)]
pub struct HKY85Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default = 0.1]
  pub kappa: f64,

  #[default(None)]
  pub pi: Option<Array1<f64>>,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}

pub fn t92(
  T92Params {
    mu,
    kappa,
    pi_GC,
    alphabet,
  }: T92Params,
) -> Result<GTR, Report> {
  if !(pi_GC > 0.0 && pi_GC < 1.0) {
    return make_error!("The GC content pi_GC of the T92 model must lie strictly between 0 and 1, but found {pi_GC}");
  }

  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();
  let W = Some(create_transversion_transition_W(&alphabet, kappa)?);
  let pi = array![(1.0 - pi_GC) * 0.5, pi_GC * 0.5, pi_GC * 0.5, (1.0 - pi_GC) * 0.5];
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct T92Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default = 0.1]
  pub kappa: f64,

  #[default = 0.5]
  pub pi_GC: f64,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}

pub fn jtt92(Jtt92Params { mu, alphabet }: Jtt92Params) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;

  #[rustfmt::skip]
  let pi = array![
    0.07674789, 0.05169087, 0.04264509, 0.05154407, 0.01980301,
    0.04075195, 0.06182989, 0.07315199, 0.02294399, 0.05376110,
    0.09190390, 0.05867583, 0.02382594, 0.04012589, 0.05090097,
    0.06876503, 0.05856501, 0.01426057, 0.03210196, 0.06600504
  ];

  #[rustfmt::skip]
  let q = array![
    [-1.247831, 0.044229, 0.041179, 0.061769, 0.042704, 0.043467, 0.08007, 0.136501, 0.02059, 0.027453, 0.022877, 0.02669, 0.041179, 0.011439, 0.14794, 0.288253, 0.362223, 0.006863, 0.008388, 0.227247],
    [0.029789, -1.025965, 0.023112, 0.008218, 0.058038, 0.159218, 0.014895, 0.070364, 0.168463, 0.011299, 0.019517, 0.33179, 0.022599, 0.002568, 0.038007, 0.051874, 0.032871, 0.064714, 0.010272, 0.008731],
    [0.022881, 0.019068, -1.280568, 0.223727, 0.014407, 0.03644, 0.024576, 0.034322, 0.165676, 0.019915, 0.005085, 0.11144, 0.012712, 0.004237, 0.006356, 0.213134, 0.098304, 0.00339, 0.029661, 0.00678],
    [0.041484, 0.008194, 0.270413, -1.044903, 0.005121, 0.025095, 0.392816, 0.066579, 0.05736, 0.005634, 0.003585, 0.013316, 0.007682, 0.002049, 0.007682, 0.030217, 0.019462, 0.002049, 0.023559, 0.015877],
    [0.011019, 0.022234, 0.00669, 0.001968, -0.56571, 0.001771, 0.000984, 0.011609, 0.013577, 0.003345, 0.004526, 0.001377, 0.0061, 0.015348, 0.002755, 0.043878, 0.008264, 0.022628, 0.041124, 0.012199],
    [0.02308, 0.125524, 0.034823, 0.019841, 0.003644, -1.04415, 0.130788, 0.010528, 0.241735, 0.003644, 0.029154, 0.118235, 0.017411, 0.00162, 0.066406, 0.021461, 0.020651, 0.007288, 0.009718, 0.008098],
    [0.064507, 0.017816, 0.035632, 0.471205, 0.003072, 0.198435, -0.944343, 0.073107, 0.015973, 0.007372, 0.005529, 0.111197, 0.011058, 0.003072, 0.011058, 0.01843, 0.019659, 0.006143, 0.0043, 0.027646],
    [0.130105, 0.099578, 0.058874, 0.09449, 0.042884, 0.018898, 0.086495, -0.647831, 0.016717, 0.004361, 0.004361, 0.019625, 0.010176, 0.003634, 0.017444, 0.146096, 0.023986, 0.039976, 0.005815, 0.034162],
    [0.006155, 0.074775, 0.089138, 0.025533, 0.01573, 0.1361, 0.005927, 0.005243, -1.135695, 0.003648, 0.012767, 0.010259, 0.007523, 0.009119, 0.026217, 0.016642, 0.010487, 0.001824, 0.130629, 0.002508],
    [0.01923, 0.011752, 0.025106, 0.005876, 0.009081, 0.004808, 0.00641, 0.003205, 0.008547, -1.273602, 0.122326, 0.011218, 0.25587, 0.047542, 0.005342, 0.021367, 0.130873, 0.004808, 0.017094, 0.513342],
    [0.027395, 0.0347, 0.010958, 0.006392, 0.021003, 0.065748, 0.008219, 0.005479, 0.051137, 0.209115, -0.668139, 0.012784, 0.354309, 0.226465, 0.093143, 0.053877, 0.022829, 0.047485, 0.021916, 0.16437],
    [0.020405, 0.376625, 0.153332, 0.015158, 0.004081, 0.170239, 0.105525, 0.015741, 0.026235, 0.012243, 0.008162, -0.900734, 0.037896, 0.002332, 0.012243, 0.027401, 0.06005, 0.00583, 0.004664, 0.008162],
    [0.012784, 0.010416, 0.007102, 0.003551, 0.007339, 0.01018, 0.004261, 0.003314, 0.007812, 0.113397, 0.091854, 0.015388, -1.182051, 0.01018, 0.003788, 0.006865, 0.053503, 0.005682, 0.004261, 0.076466],
    [0.00598, 0.001993, 0.003987, 0.001595, 0.031098, 0.001595, 0.001993, 0.001993, 0.015948, 0.035484, 0.098877, 0.001595, 0.017144, -0.637182, 0.006778, 0.03668, 0.004784, 0.021131, 0.213701, 0.024719],
    [0.098117, 0.037426, 0.007586, 0.007586, 0.007081, 0.082944, 0.009104, 0.012138, 0.058162, 0.005058, 0.051587, 0.010621, 0.008092, 0.008598, -0.727675, 0.144141, 0.059679, 0.003035, 0.005058, 0.011632],
    [0.258271, 0.069009, 0.343678, 0.040312, 0.152366, 0.036213, 0.020498, 0.137334, 0.049878, 0.02733, 0.040312, 0.032113, 0.019814, 0.06286, 0.194728, -1.447863, 0.325913, 0.023914, 0.043045, 0.025964],
    [0.276406, 0.037242, 0.135003, 0.022112, 0.02444, 0.029677, 0.018621, 0.019203, 0.026768, 0.142567, 0.014548, 0.059936, 0.131511, 0.006983, 0.068665, 0.27757, -1.335389, 0.006983, 0.01222, 0.065174],
    [0.001275, 0.017854, 0.001134, 0.000567, 0.016295, 0.002551, 0.001417, 0.007793, 0.001134, 0.001275, 0.007368, 0.001417, 0.003401, 0.00751, 0.00085, 0.004959, 0.0017, -0.312785, 0.010061, 0.003542],
    [0.003509, 0.006379, 0.022328, 0.014673, 0.066664, 0.007655, 0.002233, 0.002552, 0.182769, 0.010207, 0.007655, 0.002552, 0.005741, 0.170967, 0.00319, 0.020095, 0.006698, 0.022647, -0.605978, 0.005103],
    [0.195438, 0.011149, 0.010493, 0.020331, 0.040662, 0.013117, 0.029512, 0.030824, 0.007214, 0.630254, 0.11805, 0.009182, 0.211834, 0.040662, 0.015084, 0.024922, 0.073453, 0.016396, 0.010493, -1.241722]
  ];

  let n = 20;
  let mut w = Array2::<f64>::zeros((n, n));
  for i in 0..n {
    for j in 0..n {
      if i != j {
        let ratio: f64 = pi[j] / pi[i];
        w[[i, j]] = q[[i, j]] * ratio.sqrt();
      }
    }
  }

  let n_states = alphabet.n_canonical();
  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .W(w)
    .pi(pi)
    .build()
}

#[derive(Copy, Clone, Debug, PartialEq, SmartDefault)]
pub struct Jtt92Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default(AlphabetName::AaNoStop)]
  pub alphabet: AlphabetName,
}

fn create_transversion_transition_W(alphabet: &Alphabet, kappa: f64) -> Result<Array2<f64>, Report> {
  let num_chars = alphabet.n_canonical();
  let mut W = Array2::<f64>::ones((num_chars, num_chars));
  W[[0, 2]] = kappa;
  W[[1, 3]] = kappa;
  W[[2, 0]] = kappa;
  W[[3, 1]] = kappa;
  Ok(W)
}

pub fn tn93(
  TN93Params {
    mu,
    kappa1,
    kappa2,
    pi,
    alphabet,
  }: TN93Params,
) -> Result<GTR, Report> {
  let alphabet = Alphabet::new(alphabet)?;
  let n_states = alphabet.n_canonical();

  #[rustfmt::skip]
  let W = Some(array![
    [1.0,    kappa1, 1.0,    kappa1],
    [kappa1, 1.0,    kappa1, kappa2],
    [1.0,    kappa1, 1.0,    kappa1],
    [kappa1, kappa2, kappa1, 1.0   ]
  ]);

  let pi = pi.unwrap_or_else(|| Array1::ones(n_states) / n_states.to_f64_exact());
  let pi = &pi / pi.sum();

  GTR::builder()
    .n_states(n_states)
    .mu(Mu::Normalized(mu.unwrap_or(UNIT_RATE)))
    .maybe_W(W)
    .pi(pi)
    .build()
}

#[derive(Clone, Debug, PartialEq, SmartDefault)]
pub struct TN93Params {
  #[default(None)]
  pub mu: Option<f64>,

  #[default = 1.0]
  pub kappa1: f64,

  #[default = 1.0]
  pub kappa2: f64,

  #[default(None)]
  pub pi: Option<Array1<f64>>,

  #[default(AlphabetName::Nuc)]
  pub alphabet: AlphabetName,
}
