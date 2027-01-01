use crate::command::{AppCommand, settings_map};
use crate::commands::ancestral::aa_model::AaModelName;
use crate::commands::ancestral::aa_node_data::{cds_output_paths, validate_aa_args};
use crate::commands::ancestral::model_file::{BranchLengthUnitCli, ModelFileArgs, resolve_branch_length_unit};
use crate::commands::shared::alignment::{
  AlignmentArgs, AlignmentItem, alignment_item_paths, check_required_alignment_paths,
};
use crate::commands::shared::alignment_shorthands::AlignmentShorthandArgs;
use crate::commands::shared::alphabet::AlphabetArgs;
use crate::commands::shared::ambiguity::{AncestralAmbiguityArgs, AncestralAmbiguityOutput, resolve_ambiguity_outputs};
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::config::ConfigArgs;
use crate::commands::shared::dependent_settings::check_applies;
use crate::commands::shared::gap_fill::GapFillArgs;
use crate::commands::shared::gtr_output::GtrOutputArgs;
use crate::commands::shared::jobs::JobsArgs;
use crate::commands::shared::method_anc::{
  MarginalReconstruction, MethodAncArgs, MethodAncestralCli, SampleFromProfileArgs, check_model_with_method_anc,
  check_partition_with_method_anc, check_site_model_with_method_anc,
};
use crate::commands::shared::model::{GtrModelNameCli, ModelArgs, resolve_model};
use crate::commands::shared::output_args::{
  AncestralOutputSelectionArgs, OutputCoreArgs, OutputRequest, TreeOutputPaths, selected_outputs,
};
use crate::commands::shared::partition::{PartitionItem, partition_items};
use crate::commands::shared::partition_output::PartitionLayoutOutputArgs;
use crate::commands::shared::reconstructed_fasta::ReconstructedFastaOutputArgs;
use crate::commands::shared::representation::{RepresentationArgs, RepresentationCli, representation_dense};
use crate::commands::shared::required::missing_required_args_with_tip;
use crate::commands::shared::run_paths::{RunPath, run_inputs};
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::sequence_inputs::{MissingSequenceArgs, SequenceInputs, missing_leaf_limit};
use crate::commands::shared::site_model::{SiteModel, SiteModelArgs, site_model};
use crate::commands::shared::tip_sequences::{ImputeMissingDataArgs, TipSequenceArgs};
use crate::commands::shared::topology_order_args::{TopologyOrder, TopologyOrderArgs};
use crate::commands::shared::tree_builder::{BuildTreeArgs, MISSING_TREE_TIP};
use crate::commands::shared::tree_input::{SegmentArgs, TreeArgs, TreeDialectArgs, TreeInput, resolve_tree_input};
#[cfg(feature = "clap")]
use crate::commands::shared::value_names::value_name_from_hint;
use crate::commands::shared::zero_based::ZeroBasedArgs;
use app_output::ambiguity_outputs::AmbiguityOutputs;
use app_output::command_outputs::CommandKind;
use app_output::output_conditions::OutputSettings;
use app_output::output_plan::{OutputSelection, ResolvedOutputs};
#[cfg(feature = "clap")]
use clap::ValueHint;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use smart_default::SmartDefault;
use std::collections::BTreeMap;
use std::path::PathBuf;
use treetime::ancestral::params::AncestralParams;
use treetime::ancestral::params::MethodAncestral;
use treetime::gtr::get_gtr::{BranchLengthUnit, GtrModel};
use treetime::partition::marginal::posterior_states::AmbiguityThreshold;
use treetime::partition::marginal::sample::SampleMode;
use treetime::seq::mutation::PositionBase;
use treetime_io::nwk::NewickDialect;
use treetime_schema::{schema_defaults, skip_serializing_optionals};
use treetime_utils::o;

pub const ANCESTRAL_ABOUT: &str = "Reconstruct ancestral sequences and map the mutations to the branches of a tree";

pub fn ancestral_params(args: &TreetimeAncestralArgs, seed: u64) -> AncestralParams {
  AncestralParams {
    method: args.method_anc,
    dense: args.dense,
    include_leaves: args.include_leaves,
    report_ambiguous: args.report_ambiguous,
    impute_missing_data: args.impute_missing_data,
    seed,
    sample_from_profile: args.sample_from_profile,
  }
}

#[derive(Debug, Clone)]
pub struct TreetimeAncestralArgs {
  pub(crate) tree_input: TreeInput,
  pub(crate) newick_dialect: NewickDialect,
  pub(crate) sequences: SequenceInputs,
  pub(crate) allow_missing_sequences: bool,
  pub(crate) positions: PositionBase,
  pub(crate) method_anc: MethodAncestral,
  pub(crate) model: GtrModel,
  pub(crate) model_file: Option<PathBuf>,
  pub(crate) branch_length_unit: BranchLengthUnit,
  pub(crate) dense: Option<bool>,
  pub(crate) include_leaves: bool,
  pub(crate) node_data_sequences: bool,
  pub(crate) report_ambiguous: bool,
  pub(crate) impute_missing_data: bool,
  pub(crate) sample_from_profile: SampleMode,
  pub(crate) seed: Option<u64>,
  pub(crate) translations: Option<String>,
  pub(crate) cds_selection: Vec<String>,
  pub(crate) annotation: Option<PathBuf>,
  pub(crate) aa_root_sequence: Option<PathBuf>,
  pub(crate) aa_model: AaModelName,
  pub(crate) ambiguity_outputs: AmbiguityOutputs,
  pub(crate) topology_order: TopologyOrder,
  pub(crate) outputs: OutputRequest,
  pub(crate) run_inputs: Vec<RunPath>,
}

impl TreetimeAncestralArgs {
  pub fn alignments(&self) -> &[PathBuf] {
    &self.sequences.alignments
  }

  pub fn planned_paths(&self, resolved: &ResolvedOutputs) -> Result<BTreeMap<OutputSelection, Vec<PathBuf>>, Report> {
    let mut paths = resolved.paths_by_selection();
    if self.translations.is_some()
      && !self.cds_selection.is_empty()
      && let Some(file) = resolved.non_tree_outputs.get(&OutputSelection::Translations)
    {
      let expanded = cds_output_paths(&file.path, &self.cds_selection)?;
      paths.insert(OutputSelection::Translations, expanded.into_values().collect());
    }
    Ok(paths)
  }
}

impl TryFrom<TreetimeAncestralArgsRaw> for TreetimeAncestralArgs {
  type Error = Report;

  #[deny(unused_variables)]
  #[expect(
    clippy::unneeded_field_pattern,
    reason = "the CLI reads its own settings before the conversion, and `..` would hide every setting that no run reads"
  )]
  fn try_from(raw: TreetimeAncestralArgsRaw) -> Result<Self, Report> {
    let run_inputs = run_inputs(AppCommand::Ancestral, &settings_map(&raw)?)?;
    let TreetimeAncestralArgsRaw {
      config_args: _,
      alignment: AlignmentArgs { alignment },
      alignment_shorthands: _,
      tree: TreeArgs { tree },
      segments,
      build,
      newick_dialect: TreeDialectArgs { newick_dialect },
      alphabet_args,
      model_args,
      site_model_args,
      model_file_args: ModelFileArgs {
        model_file,
        branch_length_unit,
      },
      method_anc: MethodAncArgs { method_anc },
      representation: RepresentationArgs { representation },
      sample_from_profile: SampleFromProfileArgs { sample_from_profile },
      gap_fill_args,
      zero_based: ZeroBasedArgs { zero_based },
      tip_sequences:
        TipSequenceArgs {
          include_leaves,
          reconstruct_tip_states,
          report_ambiguous,
        },
      impute_missing_data: ImputeMissingDataArgs { impute_missing_data },
      missing_sequences: MissingSequenceArgs {
        allow_missing_sequences,
      },
      output_node_data,
      node_data_sequences,
      gtr_output,
      partition_layout_output,
      reconstructed_fasta_output,
      translations,
      cds_selection,
      aa_root_sequence,
      aa_model,
      output_translations,
      output,
      output_selection,
      ambiguity: AncestralAmbiguityArgs {
        ambiguity_threshold,
        ambiguity_outputs,
      },
      topology_order,
      seed_args: SeedArgs { seed },
      jobs_args: _,
    } = raw;
    let output_inferred_tree_nwk = build.output_inferred_tree_nwk.clone();
    let build = build.tree_build()?;
    let built_tree = build.is_some();
    let (tree_input, alignment_items) = resolve_tree_input(tree, build, alignment, segments, || {
      missing_required_args_with_tip::<TreetimeAncestralArgsRaw>(&["tree"], MISSING_TREE_TIP)
    })?;
    let alignment = alignment_item_paths(
      AppCommand::Ancestral,
      &alignment_items,
      translations.is_some(),
      alphabet_args.alphabet.map(Into::into),
    )?;
    if tree_input.is_segments() && translations.is_some() {
      return Err(argument_error(
        &["segment_trees", "translations"],
        "--translations needs one tree, so it does not combine with --segment-trees yet",
      ));
    }
    if ambiguity_outputs.contains(&AncestralAmbiguityOutput::NodeData) && !node_data_sequences {
      return Err(argument_error(
        &["ambiguity_outputs", "node_data_sequences"],
        "--ambiguity-outputs node-data reports ambiguity in the node sequences of the augur node data, which only \
         --node-data-sequences writes",
      ));
    }
    let partitions = partition_items(&alignment_items.items, &model_args)?;
    let has_partition_rules = partitions.iter().any(|item| item.rules.is_some());
    if model_file.is_some() && has_partition_rules {
      return Err(argument_error(
        &["model_file", "alignment"],
        "--model-file takes the partitions of each alignment from the model document, so its alignment items cannot \
         set `partitions`",
      ));
    }
    let ModelArgs { model, model_params } = model_args;
    check_dependent_settings(&DependentSettings {
      method_anc,
      has_partition_rules,
      model,
      model_params: &model_params,
      site_model: &site_model_args,
      model_file: model_file.is_some(),
      branch_length_unit,
      translations: translations.is_some(),
      representation,
      ambiguity_threshold,
    })?;
    let translation_annotation = translation_annotation(translations.is_some(), &alignment_items.items)?;
    validate_aa_args(
      translations.as_deref(),
      &cds_selection,
      translation_annotation.as_deref(),
      aa_root_sequence.as_deref(),
      alignment.len(),
      output_translations.as_deref(),
    )?;
    let model = resolve_model(model, &model_params)?;
    let site_model = site_model(&site_model_args)?;
    Ok(Self {
      tree_input,
      newick_dialect: newick_dialect.dialect(),
      outputs: ancestral_outputs(
        output,
        output_selection,
        alignment.len(),
        output_node_data,
        gtr_output,
        reconstructed_fasta_output,
        output_translations,
      )
      .with_inferred_tree(built_tree, output_inferred_tree_nwk)
      .with_partitions(partition_layout_output.output_partitions),
      sequences: ancestral_sequence_inputs(
        alignment,
        partitions,
        alphabet_args,
        gap_fill_args,
        allow_missing_sequences,
        site_model,
      )?,
      allow_missing_sequences,
      positions: PositionBase::from_zero_based(zero_based),
      method_anc: method_anc.into(),
      model,
      model_file,
      branch_length_unit: resolve_branch_length_unit(branch_length_unit),
      dense: representation_dense(representation),
      include_leaves: include_leaves || reconstruct_tip_states,
      node_data_sequences,
      report_ambiguous,
      impute_missing_data: impute_missing_data || reconstruct_tip_states,
      sample_from_profile: sample_from_profile.into(),
      seed,
      translations,
      cds_selection,
      annotation: translation_annotation,
      aa_root_sequence,
      aa_model,
      ambiguity_outputs: resolve_ambiguity_outputs(ambiguity_threshold, &ambiguity_outputs)?,
      topology_order: ancestral_topology_order(topology_order)?,
      run_inputs,
    })
  }
}

#[deny(unused_variables)]
fn ancestral_outputs(
  OutputCoreArgs {
    output_all,
    newick_annotations,
    branch_length_digits,
    output_tree_nwk,
    output_tree_nexus,
    output_tree_auspice,
    output_tree_mat_pb,
    output_tree_mat_json,
    output_tree_graph_json,
    output_tree_dot,
  }: OutputCoreArgs,
  AncestralOutputSelectionArgs { output_selection }: AncestralOutputSelectionArgs,
  alignment_count: usize,
  output_node_data: Option<PathBuf>,
  GtrOutputArgs { output_model }: GtrOutputArgs,
  ReconstructedFastaOutputArgs { output_sequences }: ReconstructedFastaOutputArgs,
  output_translations: Option<PathBuf>,
) -> OutputRequest {
  OutputRequest {
    command: CommandKind::Ancestral,
    alignment_count,
    settings: OutputSettings::default(),
    output_all,
    newick_annotations,
    branch_length_digits,
    selection: selected_outputs(&output_selection),
    tree_paths: TreeOutputPaths {
      nwk: output_tree_nwk,
      nexus: output_tree_nexus,
      divergence_nwk: None,
      divergence_nexus: None,
      auspice: output_tree_auspice,
      mat_pb: output_tree_mat_pb,
      mat_json: output_tree_mat_json,
      graph_json: output_tree_graph_json,
      dot: output_tree_dot,
    },
    file_paths: vec![
      (OutputSelection::NodeData, output_node_data),
      (OutputSelection::Model, output_model),
      (OutputSelection::Sequences, output_sequences),
      (OutputSelection::Translations, output_translations),
    ],
  }
}

#[deny(unused_variables)]
fn ancestral_sequence_inputs(
  alignment: Vec<PathBuf>,
  partitions: Vec<PartitionItem>,
  AlphabetArgs { alphabet }: AlphabetArgs,
  GapFillArgs { gap_fill }: GapFillArgs,
  allow_missing_sequences: bool,
  site_model: SiteModel,
) -> Result<SequenceInputs, Report> {
  check_required_alignment_paths(&alignment)?;
  Ok(SequenceInputs {
    alignments: alignment,
    items: partitions,
    document: None,
    alphabet: alphabet.map(Into::into),
    gap_fill: gap_fill.into(),
    missing_leaves: missing_leaf_limit(allow_missing_sequences),
    site_model,
  })
}

fn translation_annotation(translations: bool, items: &[AlignmentItem]) -> Result<Option<PathBuf>, Report> {
  if !translations {
    return Ok(None);
  }
  match items
    .iter()
    .filter_map(|item| item.annotation.as_ref())
    .collect_vec()
    .as_slice()
  {
    [] => Ok(None),
    [path] => Ok(Some((*path).clone())),
    paths => Err(argument_error(
      &["alignment", "translations"],
      format!(
        "--translations takes one alignment with its annotation, but {} alignment items set `annotation`",
        paths.len()
      ),
    )),
  }
}

#[deny(unused_variables)]
fn ancestral_topology_order(
  TopologyOrderArgs {
    topology_order,
    topology_order_tree,
    topology_order_list,
    topology_order_aggregate,
  }: TopologyOrderArgs,
) -> Result<TopologyOrder, Report> {
  TopologyOrder::new(
    topology_order,
    topology_order_tree,
    topology_order_list,
    topology_order_aggregate,
  )
}

fn check_dependent_settings(settings: &DependentSettings<'_>) -> Result<(), Report> {
  check_model_with_method_anc(settings.method_anc, settings.model, settings.model_params)?;
  check_site_model_with_method_anc(settings.method_anc, settings.site_model)?;
  check_partition_with_method_anc(settings.method_anc, settings.has_partition_rules)?;
  let model_rule =
    || o!("applies only with --method-anc marginal: parsimony reconstruction uses no substitution model");
  check_applies(
    "model_file",
    settings.model_file,
    "method_anc",
    settings.method_anc.is_marginal(),
    model_rule,
  )?;
  check_applies(
    "branch_length_unit",
    settings.branch_length_unit.is_some(),
    "method_anc",
    settings.method_anc.is_marginal(),
    model_rule,
  )?;
  let marginal = MarginalReconstruction {
    runs: settings.method_anc.is_marginal() || settings.translations,
    condition: "--method-anc marginal, or the amino-acid reconstruction of --translations",
  };
  marginal.check("representation", settings.representation.is_some())?;
  marginal.check("ambiguity_threshold", settings.ambiguity_threshold.is_some())
}

struct DependentSettings<'a> {
  method_anc: MethodAncestralCli,
  has_partition_rules: bool,
  model: Option<GtrModelNameCli>,
  model_params: &'a [String],
  site_model: &'a SiteModelArgs,
  model_file: bool,
  branch_length_unit: Option<BranchLengthUnitCli>,
  translations: bool,
  representation: Option<RepresentationCli>,
  ambiguity_threshold: Option<AmbiguityThreshold>,
}

#[derive(Debug, Clone, SmartDefault, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Parser))]
#[cfg_attr(
  feature = "clap",
  command(
    mut_args(value_name_from_hint),
    mut_arg("tree_builder", |arg| arg.hide_short_help(true)),
    mut_arg("build_tree", |arg| arg.conflicts_with_all(
      ["tree", "segment_trees", "segment_alignments", "allow_missing_sequences"]
    )),
    mut_arg("include_leaves", |arg| arg.hide_short_help(false)),
    mut_arg("impute_missing_data", |arg| arg.hide_short_help(false)),
    mut_arg("reconstruct_tip_states", |arg| arg.hide_short_help(false)),
    mut_arg("report_ambiguous", |arg| arg.hide_short_help(false)),
  )
)]
#[schemars(rename = "AncestralConfig", description = ANCESTRAL_ABOUT)]
pub struct TreetimeAncestralArgsRaw {
  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub config_args: ConfigArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub alignment: AlignmentArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub alignment_shorthands: AlignmentShorthandArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub tree: TreeArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub segments: SegmentArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub build: BuildTreeArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub newick_dialect: TreeDialectArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub missing_sequences: MissingSequenceArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub alphabet_args: AlphabetArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub zero_based: ZeroBasedArgs,

  /// Path template of the amino-acid alignments, one FASTA file per CDS
  ///
  /// The template must contain a CDS placeholder, which is replaced by each name of `--cds-selection`, or by each CDS
  /// of the `annotation` of the alignment item without `--cds-selection`. The placeholder is `{cds}` or `%GENE`.
  /// A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file.
  #[cfg_attr(feature = "clap", clap(long, help_heading = "Input data"))]
  #[cfg_attr(feature = "clap", clap(value_hint = ValueHint::FilePath))]
  #[schemars(extend("x-path" = "input-template"))]
  pub translations: Option<String>,

  /// Names of the CDSs to reconstruct from `--translations`
  ///
  /// Without this setting, the run reconstructs every CDS of the `annotation` of the alignment item.
  #[cfg_attr(
    feature = "clap",
    clap(
      long,
      value_name = "CDS",
      num_args = 1..,
      value_delimiter = ',',
      help_heading = "Input data"
    )
  )]
  pub cds_selection: Vec<String>,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub model_args: ModelArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub site_model_args: SiteModelArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub model_file_args: ModelFileArgs,

  /// Substitution model of the amino-acid sequences, as `--model` for the nucleotides
  ///
  /// The default `infer`, as in augur, infers the model from the data of each CDS.
  #[cfg_attr(feature = "clap", clap(long, value_enum, ignore_case = true, default_value_t = AaModelName::default(), help_heading = "Substitution model"))]
  pub aa_model: AaModelName,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub method_anc: MethodAncArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub representation: RepresentationArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub sample_from_profile: SampleFromProfileArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub gap_fill_args: GapFillArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub tip_sequences: TipSequenceArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub impute_missing_data: ImputeMissingDataArgs,

  /// FASTA file with one amino-acid reference sequence of the root per CDS
  ///
  /// The root `aa_muts` of augur node data list the differences between this reference and the inferred root, and
  /// always omit `X` and gaps. A path that ends in `.gz`, `.bz2`, `.xz`, or `.zst` reads a compressed file.
  #[cfg_attr(feature = "clap", clap(long, help_heading = "Ancestral reconstruction"))]
  #[cfg_attr(feature = "clap", clap(value_hint = ValueHint::FilePath))]
  #[schemars(extend("x-path" = "input"))]
  pub aa_root_sequence: Option<PathBuf>,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub output: OutputCoreArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub output_selection: AncestralOutputSelectionArgs,

  /// Path to output augur-compatible node data JSON.
  ///
  /// The compact file contains branch mutations (`muts`), the alignment mask, genome annotations, and the root
  /// sequence (`reference`). Use it with `augur export v2 --node-data`. Add `--node-data-sequences` for `augur translate`.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, value_hint = ValueHint::FilePath, help_heading = "Output"))]
  #[schemars(extend("x-path" = "output"))]
  pub output_node_data: Option<PathBuf>,

  /// Include the reconstructed sequence of every node in the augur node data JSON (`--output-node-data`).
  ///
  /// `augur translate` reads every node sequence. `augur clades` needs the root node sequence to match clades
  /// defined by root states. The root reference and branch mutations alone can miss masked sites, unknown tip
  /// calls and ambiguity codes.
  ///
  /// This option keeps all node sequences in memory until the file is written. To stream them as FASTA instead,
  /// use `--output-sequences`.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, help_heading = "Output"))]
  pub node_data_sequences: bool,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub gtr_output: GtrOutputArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub partition_layout_output: PartitionLayoutOutputArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub reconstructed_fasta_output: ReconstructedFastaOutputArgs,

  /// Path to output the amino-acid sequences of the nodes as FASTA, one file per CDS
  ///
  /// Holds the reconstructed sequence of every node, internal nodes included.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, value_hint = ValueHint::FilePath, help_heading = "Output"))]
  #[schemars(extend("x-path" = "output"))]
  pub output_translations: Option<PathBuf>,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub ambiguity: AncestralAmbiguityArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub topology_order: TopologyOrderArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(flatten)]
  #[deser(flatten)]
  pub seed_args: SeedArgs,

  #[cfg_attr(feature = "clap", clap(flatten))]
  #[schemars(skip)]
  #[deser(skip)]
  pub jobs_args: JobsArgs,
}
