use crate::commands::shared::dependent_settings::check_applies;
#[cfg(feature = "clap")]
use crate::commands::shared::share_groups::parse_share_group;
use crate::commands::shared::share_groups::{ShareGroupSetting, share_spec};
use deser::{Deserialize, Serialize};
use eyre::Report;
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::num::NonZeroUsize;
use treetime::gtr::gamma::NO_RATE_VARIATION;
use treetime::partition::share::ShareSpec;
use treetime_schema::{schema_defaults, skip_serializing_optionals};

pub(crate) fn site_model(
  SiteModelArgs {
    gamma_categories,
    shared_params,
  }: &SiteModelArgs,
) -> Result<SiteModel, Report> {
  Ok(SiteModel {
    gamma_categories: gamma_categories.unwrap_or(NO_RATE_VARIATION),
    shared_params: share_spec(shared_params)?,
  })
}

#[derive(Clone, Debug, PartialEq, Eq, SmartDefault)]
pub(crate) struct SiteModel {
  #[default(NO_RATE_VARIATION)]
  pub(crate) gamma_categories: NonZeroUsize,
  pub(crate) shared_params: ShareSpec,
}

pub fn check_site_model_applies(
  SiteModelArgs {
    gamma_categories,
    shared_params,
  }: &SiteModelArgs,
  other: &str,
  applies: bool,
  rule: impl Fn() -> String,
) -> Result<(), Report> {
  check_applies(
    "gamma_categories",
    has_rate_variation(*gamma_categories),
    other,
    applies,
    &rule,
  )?;
  check_applies("shared_params", !shared_params.is_empty(), other, applies, &rule)
}

pub(crate) fn site_model_marginal_only_settings(
  SiteModelArgs {
    gamma_categories,
    shared_params,
  }: &SiteModelArgs,
) -> [(&'static str, bool); 2] {
  [
    ("gamma_categories", has_rate_variation(*gamma_categories)),
    ("shared_params", !shared_params.is_empty()),
  ]
}

/// Rate variation across the sites of each partition, and the model parameters that partitions share
#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct SiteModelArgs {
  /// Number of discrete gamma rate categories K of each partition; 1 means no rate variation
  ///
  /// Sites of one partition evolve at different speeds. With K of 2 or more, every partition gets K rate categories of
  /// equal probability whose rates are the means of K equal-probability slices of a gamma distribution with mean 1 and
  /// shape alpha (Yang 1994). The likelihood of a site is the mean of its likelihoods under the K rates, and the
  /// ancestral states are weighted by the probability of each rate at the site. Each partition estimates its own
  /// alpha by maximum likelihood between 0.02 and 100, unless its share group shares `gamma-shape`
  /// (`--shared-params`). A partition rule sets its own K with its key `gamma_categories`. Without the setting, or
  /// with 1, all sites of a partition share one rate. Memory grows about
  /// K-fold, runtime more: with 4 categories, optimize on the example datasets takes 7 to 25 times as long, most on
  /// large trees in sparse mode. 4 categories are the common choice. Rate variation applies to marginal
  /// reconstructions only: not with `--method-anc parsimony` and not with `--branch-length-mode input`.
  #[cfg_attr(
    feature = "clap",
    clap(long, hide_short_help = true, value_name = "K", help_heading = "Substitution model")
  )]
  pub gamma_categories: Option<NonZeroUsize>,

  /// Share groups: partitions that fit model parameters together; one group per flag
  ///
  /// A value is `none` (no share group; it must be the only value), a comma-separated list of parameters that every partition whose
  /// model is `infer` shares (one group, which must be the only one), or a YAML or JSON map with the keys `partitions`
  /// (the members: full partition names, alignment labels for every partition of an alignment, or partition rule
  /// names for every partition of a rule, written `<alignment label>/<rule name>` with two or more alignments) and
  /// `params`, for example `--shared-params '{partitions: [ORF1ab.cp3, S.cp3], params: [exchange-rates,
  /// frequencies]}'`. Parameters: `exchange-rates` (one set of exchange rates W; each partition scales W so that its
  /// rate matrix has mean rate 1 under its own frequencies), `frequencies` (one set of equilibrium frequencies), both
  /// for members whose model is `infer`, and `gamma-shape` (one gamma shape alpha; every member needs 2 or more gamma
  /// rate categories). The fit of the shared parameters uses the substitutions of all members together. A group needs
  /// 2 or more members, and groups do not overlap. Every partition keeps its own relative rate (`--partition-rates`),
  /// and all partitions share the tree and the branch lengths.
  ///
  /// Default: within each alignment, the partitions whose model is `infer` and that hold the same codon positions
  /// share `exchange-rates` and `frequencies`, and `gamma-shape` when each of them has 2 or more rate categories. A
  /// partition of whole CDSs and the non-coding partition hold the codon positions 1, 2 and 3; one partition per CDS
  /// thus gives one group, because genes of one genome share the mutation process, and codon-position partitions give
  /// no group, because codon positions differ in their pattern of change. Partitions of site ranges and whole
  /// alignment files share nothing. Given share groups replace every default group. The run log prints each group with
  /// the reason for it, and `--dry-run` lists the groups.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      hide_short_help = true,
      value_name = "GROUP",
      value_parser = parse_share_group,
      help_heading = "Substitution model"
    )
  )]
  pub shared_params: Vec<ShareGroupSetting>,
}

pub(crate) fn has_rate_variation(gamma_categories: Option<NonZeroUsize>) -> bool {
  gamma_categories.is_some_and(|categories| categories > NO_RATE_VARIATION)
}
