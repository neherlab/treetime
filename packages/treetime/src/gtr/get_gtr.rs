use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::gtr::gtr::{GTR, Mu};
use crate::gtr::shared_params::SharedParam;
use crate::partition::sites::SiteRange;
use crate::progress::LogSink;
use crate::progress_info;
use crate::{make_error, make_internal_error};
use bon::bon;
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, array};
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::path::PathBuf;
use strum_macros::Display;
use treetime_primitives::AsciiChar;
use treetime_utils::adapters::{Array2Rows, ArrayVec};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::io::json::{JsonPretty, json_write_str};

pub(crate) const UNIT_RATE: f64 = 1.0;

const JTT92_RESIDUES: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";

#[rustfmt::skip]
const JTT92_PI: [f64; 20] = [
  0.07674792, 0.05169095, 0.04264496, 0.05154395, 0.01980298, 0.04075196, 0.06182994, 0.07315193, 0.02294398, 0.05376095,
  0.09190391, 0.05867594, 0.02382598, 0.04012596, 0.05090095, 0.06876493, 0.05856494, 0.01426099, 0.03210197, 0.06600493,
];

#[rustfmt::skip]
const JTT92_EXCHANGEABILITIES: [&[f64]; 19] = [
  &[58.0],
  &[54.0, 45.0],
  &[81.0, 16.0, 528.0],
  &[56.0, 113.0, 34.0, 10.0],
  &[57.0, 310.0, 86.0, 49.0, 9.0],
  &[105.0, 29.0, 58.0, 767.0, 5.0, 323.0],
  &[179.0, 137.0, 81.0, 130.0, 59.0, 26.0, 119.0],
  &[27.0, 328.0, 391.0, 112.0, 69.0, 597.0, 26.0, 23.0],
  &[36.0, 22.0, 47.0, 11.0, 17.0, 9.0, 12.0, 6.0, 16.0],
  &[30.0, 38.0, 12.0, 7.0, 23.0, 72.0, 9.0, 6.0, 56.0, 229.0],
  &[35.0, 646.0, 263.0, 26.0, 7.0, 292.0, 181.0, 27.0, 45.0, 21.0, 14.0],
  &[54.0, 44.0, 30.0, 15.0, 31.0, 43.0, 18.0, 14.0, 33.0, 479.0, 388.0, 65.0],
  &[15.0, 5.0, 10.0, 4.0, 78.0, 4.0, 5.0, 5.0, 40.0, 89.0, 248.0, 4.0, 43.0],
  &[194.0, 74.0, 15.0, 15.0, 14.0, 164.0, 18.0, 24.0, 115.0, 10.0, 102.0, 21.0, 16.0, 17.0],
  &[378.0, 101.0, 503.0, 59.0, 223.0, 53.0, 30.0, 201.0, 73.0, 40.0, 59.0, 47.0, 29.0, 92.0, 285.0],
  &[475.0, 64.0, 232.0, 38.0, 42.0, 51.0, 32.0, 33.0, 46.0, 245.0, 25.0, 103.0, 226.0, 12.0, 118.0, 477.0],
  &[9.0, 126.0, 8.0, 4.0, 115.0, 18.0, 10.0, 55.0, 8.0, 9.0, 52.0, 10.0, 24.0, 53.0, 6.0, 35.0, 12.0],
  &[11.0, 20.0, 70.0, 46.0, 209.0, 24.0, 7.0, 8.0, 573.0, 32.0, 24.0, 8.0, 18.0, 536.0, 10.0, 63.0, 21.0, 71.0],
  &[298.0, 17.0, 16.0, 31.0, 62.0, 20.0, 45.0, 47.0, 11.0, 961.0, 180.0, 14.0, 323.0, 62.0, 23.0, 38.0, 112.0, 25.0, 16.0],
];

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
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct ClockOutput {
  /// Clock rate of the run: expected substitutions per site per year. The rate of a partition per year is `rate * mu`.
  pub rate: f64,
  /// Whether the run used a relaxed clock (`--relax`). Each branch then has its own rate multiplier, which no output carries, so `rate` alone does not convert the time tree into substitutions per site.
  pub relaxed: bool,
}

/// One alignment file of a run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
}

/// Substitution model of the states of one discrete trait.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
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
      Self::Given(given) => Some(given.model.mu()),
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
      Self::Given(given) => Ok(given.model.clone()),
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
  pub model: GTR,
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
  let n_states = alphabet.n_canonical();
  if n_states != JTT92_RESIDUES.len() {
    return make_error!(
      "The JTT92 model requires a 20-state amino-acid alphabet, got {} ({n_states} states)",
      alphabet.name()
    );
  }

  let index: Vec<usize> = JTT92_RESIDUES
    .iter()
    .map(|&residue| alphabet.index(AsciiChar::try_new(residue)?))
    .try_collect()?;

  let mut pi = Array1::<f64>::zeros(n_states);
  for (&i, &p) in izip!(&index, &JTT92_PI) {
    pi[i] = p;
  }

  let mut w = Array2::<f64>::zeros((n_states, n_states));
  for (row, rates) in JTT92_EXCHANGEABILITIES.iter().enumerate() {
    let i = index[row + 1];
    for (&j, &rate) in izip!(&index, *rates) {
      w[[i, j]] = rate;
      w[[j, i]] = rate;
    }
  }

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
