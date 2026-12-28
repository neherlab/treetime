use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::dependent_settings::check_applies;
use crate::commands::shared::mirror_enum::impl_from_mirror;
use crate::commands::shared::model::{GtrModelNameCli, check_model_applies};
use crate::commands::shared::site_model::{SiteModelArgs, check_site_model_applies};
use app_output::output_conditions::ModelOutputs;
use deser::{Deserialize, Serialize};
use eyre::Report;
use schemars::JsonSchema;
use smart_default::SmartDefault;
use treetime::ancestral::params::MethodAncestral;
use treetime::partition::marginal::sample::SampleMode;
use treetime_schema::schema_defaults;
use treetime_utils::o;

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct MethodAncArgs {
  /// Method used for reconstructing ancestral sequences, which places the mutations on the branches
  #[cfg_attr(feature = "clap", clap(long, value_enum, default_value_t = MethodAncestralCli::default(), help_heading = "Ancestral reconstruction"))]
  pub method_anc: MethodAncestralCli,
}

pub fn check_model_with_method_anc(
  method_anc: MethodAncestralCli,
  model: Option<GtrModelNameCli>,
  model_params: &[String],
) -> Result<(), Report> {
  check_model_applies(model, model_params, "method_anc", method_anc.is_marginal(), || {
    o!("applies only with --method-anc marginal: parsimony reconstruction uses no substitution model")
  })
}

pub fn check_site_model_with_method_anc(
  method_anc: MethodAncestralCli,
  site_model: &SiteModelArgs,
) -> Result<(), Report> {
  check_site_model_applies(site_model, "method_anc", method_anc.is_marginal(), || {
    o!("applies only with --method-anc marginal: parsimony reconstruction uses no substitution model")
  })
}

pub fn check_partition_with_method_anc(
  method_anc: MethodAncestralCli,
  has_partition_rules: bool,
) -> Result<(), Report> {
  if has_partition_rules && !method_anc.is_marginal() {
    return Err(argument_error(
      &["alignment", "method_anc"],
      "the `partitions` of an alignment item apply only with --method-anc marginal: parsimony reconstruction uses no \
       substitution model and treats every site alone, so partitions do not change its result",
    ));
  }
  Ok(())
}

pub struct MarginalReconstruction {
  pub runs: bool,
  pub condition: &'static str,
}

impl MarginalReconstruction {
  pub fn check(&self, setting: &str, given: bool) -> Result<(), Report> {
    check_applies(setting, given, "method_anc", self.runs, || {
      format!(
        "applies only when a marginal reconstruction runs ({}), but --method-anc is parsimony",
        self.condition
      )
    })
  }
}

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct SampleFromProfileArgs {
  /// How to pick ancestral states from the marginal posterior profile.
  ///
  /// 'argmax': most likely state at every node (deterministic, default).
  /// 'root': sample from the posterior at the root only, argmax elsewhere (as augur's `sample_from_profile='root'`).
  /// 'all': sample from the posterior at every node.
  ///
  /// The sparse representation (`--representation`) applies these rules only at sites where a node has descendants
  /// with data. At a site where no descendant has data, the node copies the state of its parent, also when that state
  /// was drawn or is a gap. The dense representation applies the rules at every site.
  ///
  /// Only affects marginal reconstruction (`--method-anc=marginal`). Use `--seed` for reproducible draws.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, value_enum, default_value_t = SampleModeCli::default(), help_heading = "Ancestral reconstruction"))]
  pub sample_from_profile: SampleModeCli,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, Default, JsonSchema, Serialize, Deserialize)]
#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[schemars(rename = "MethodAncestral")]
pub enum MethodAncestralCli {
  #[default]
  Marginal,
  Parsimony,
}

impl MethodAncestralCli {
  pub fn is_marginal(self) -> bool {
    self == Self::Marginal
  }

  pub const fn model_outputs(self) -> ModelOutputs {
    match self {
      Self::Marginal => ModelOutputs::Fitted,
      Self::Parsimony => ModelOutputs::Parsimony,
    }
  }
}

impl_from_mirror!(MethodAncestralCli => MethodAncestral { Marginal, Parsimony });

#[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[schemars(rename = "SampleMode")]
pub enum SampleModeCli {
  #[default]
  Argmax,
  Root,
  All,
}

impl_from_mirror!(SampleModeCli => SampleMode { Argmax, Root, All });
