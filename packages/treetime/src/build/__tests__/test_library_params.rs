#[cfg(test)]
mod tests {
  use crate::build::library_params::cmaple::CmapleArgs;
  use crate::build::library_params::fasttree::{FasttreeArgs, FasttreeCat, FasttreeModel, FasttreeRates};
  use crate::build::library_params::input::{LibraryInput, LibraryOutgroup};
  use crate::build::library_params::iqtree::{IqtreeArgs, IqtreeModel, IqtreePreset, IqtreeStop};
  use crate::build::library_params::model::{DnaSubstitution, RateCategories, SiteRates};
  use crate::build::library_params::raxml_ng::{
    RaxmlNgArgs, RaxmlNgBranchLengthMethod, RaxmlNgDuplicates, RaxmlNgFreerateMethod, RaxmlNgKernel, RaxmlNgPreset,
    RaxmlNgRateScalers, RaxmlNgSprCutoff, RaxmlNgSprRadius, RaxmlNgStartBranchLengths, RaxmlNgStartTreeCounts,
    RaxmlNgStartTrees, RaxmlNgStopRule, RaxmlNgTopology, RaxmlNgUndetermined,
  };
  use crate::build::library_params::raxml_ng_model::{
    BaseValues, RaxmlNgAscertainmentBias, RaxmlNgFreeRate, RaxmlNgFrequencies, RaxmlNgGamma, RaxmlNgGammaMode,
    RaxmlNgInvariableSites, RaxmlNgModel, RaxmlNgModelSpec, RaxmlNgRates, RaxmlNgStamatakisCounts,
  };
  use crate::build::library_params::raxml8::{
    Raxml8Args, Raxml8AscertainmentBias, Raxml8Cat, Raxml8Frequencies, Raxml8Model, Raxml8Preset, Raxml8RateOptimizer,
    Raxml8Rates, Raxml8Search, Raxml8SprRadius, Raxml8StartTreeKind, Raxml8StartTrees, Raxml8Undetermined,
  };
  use crate::build::library_params::veryfasttree::{
    VeryfasttreeArgs, VeryfasttreeDistance, VeryfasttreeExp, VeryfasttreeFrequencies, VeryfasttreeGtrRates,
    VeryfasttreeJoinWeighting, VeryfasttreeMaximumLikelihood, VeryfasttreeMinimumEvolution,
    VeryfasttreeMinimumEvolutionMoves, VeryfasttreeMlNni, VeryfasttreeNeighborJoining, VeryfasttreePrecision,
    VeryfasttreePreset, VeryfasttreeThreadsMode, VeryfasttreeTopHits,
  };
  use crate::build::params::InvalidBuildParam;
  use crate::build::resolve::resolve_params;
  use crate::{o, vec_of_owned};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::error::report_to_string;
  use treetime_utils::io::json::json_read_str;

  #[rstest]
  #[case::fast_is_the_augur_default(
    IqtreeArgs::default(),
    ("GTR", vec_of_owned!["-ninit", "2", "-n", "2", "--epsilon", "0.05"])
  )]
  #[case::thorough_is_the_ncov_setting(
    IqtreeArgs { preset: Some(IqtreePreset::Thorough), ..IqtreeArgs::default() },
    ("GTR", vec_of_owned!["-ninit", "10", "-n", "4", "--epsilon", "0.05"])
  )]
  #[case::full_with_model_and_polytomies(
    IqtreeArgs {
      preset: Some(IqtreePreset::Full),
      model: Some(IqtreeModel {
        substitution: DnaSubstitution::Tim2e,
        empirical_frequencies: true,
        invariable_sites: true,
        rates: SiteRates::FreeRate(RateCategories { categories: 5 }),
      }),
      polytomies: Some(true),
      ..IqtreeArgs::default()
    },
    ("TIM2e+F+I+R5", vec_of_owned!["-ninit", "100", "--epsilon", "0.01", "--polytomy"])
  )]
  #[case::gamma_rates(
    IqtreeArgs {
      model: Some(IqtreeModel { rates: SiteRates::Gamma(RateCategories::default()), ..IqtreeModel::default() }),
      ..IqtreeArgs::default()
    },
    ("GTR+G4", vec_of_owned!["-ninit", "2", "-n", "2", "--epsilon", "0.05"])
  )]
  #[trace]
  fn test_iqtree_library_input(#[case] args: IqtreeArgs, #[case] (model, options): (&str, Vec<String>)) {
    let params = resolve_params(&args).params;
    let expected = LibraryInput {
      model: o!(model),
      options,
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[rstest]
  #[case::default_is_jukes_cantor_with_20_cat_categories(
    FasttreeArgs::default(),
    vec_of_owned!["-nt", "-nosupport", "-cat", "20"]
  )]
  #[case::gtr_with_gamma(
    FasttreeArgs {
      model: Some(FasttreeModel::Gtr),
      rates: Some(FasttreeRates::Cat(FasttreeCat { categories: 8, gamma: true })),
      ..FasttreeArgs::default()
    },
    vec_of_owned!["-nt", "-nosupport", "-gtr", "-cat", "8", "-gamma"]
  )]
  #[case::one_rate(
    FasttreeArgs { rates: Some(FasttreeRates::None), ..FasttreeArgs::default() },
    vec_of_owned!["-nt", "-nosupport", "-nocat"]
  )]
  #[trace]
  fn test_fasttree_library_input(#[case] args: FasttreeArgs, #[case] options: Vec<String>) {
    let params = resolve_params(&args).params;
    let expected = LibraryInput {
      model: o!(""),
      options,
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[test]
  fn test_cmaple_library_input_default_is_gtr() {
    let params = resolve_params(&CmapleArgs::default()).params;
    let expected = LibraryInput {
      model: o!("GTR"),
      options: vec![],
      outgroup: None,
    };
    assert_eq!(expected, params.library_input());
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::unit_variant(            r#"{"kind": "no-improvement"}"#,                     Ok(IqtreeStop::NoImprovement))]
  #[case::struct_variant(          r#"{"kind": "fixed", "iterations": 2}"#,             Ok(IqtreeStop::Fixed { iterations: 2 }))]
  #[case::unit_variant_typo(       r#"{"kind": "no-improvement", "typo": 1}"#,          Err("When parsing JSON: Unexpected: unknown field `typo`, there are no fields at line 1 column 28 (path: typo)"))]
  #[case::struct_variant_typo(     r#"{"kind": "fixed", "iterations": 2, "typo": 1}"#,  Err("When parsing JSON: Unexpected: unknown field `typo`, expected `iterations` at line 1 column 36 (path: typo)"))]
  #[trace]
  fn test_iqtree_stop_reads_only_the_fields_of_its_variant(#[case] text: &str, #[case] expected: Result<IqtreeStop, &str>) {
    let actual = json_read_str::<IqtreeStop>(text).map_err(|report| report_to_string(&report));
    assert_eq!(expected.map_err(str::to_owned), actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::jc(    DnaSubstitution::Jc,    "JC",    "JC")]
  #[case::f81(   DnaSubstitution::F81,   "F81",   "F81")]
  #[case::k2p(   DnaSubstitution::K2p,   "K2P",   "K80")]
  #[case::hky(   DnaSubstitution::Hky,   "HKY",   "HKY")]
  #[case::tne(   DnaSubstitution::Tne,   "TNe",   "TN93ef")]
  #[case::tn(    DnaSubstitution::Tn,    "TN",    "TN93")]
  #[case::k3p(   DnaSubstitution::K3p,   "K3P",   "K81")]
  #[case::k3pu(  DnaSubstitution::K3pu,  "K3Pu",  "K81uf")]
  #[case::tpm2(  DnaSubstitution::Tpm2,  "TPM2",  "TPM2")]
  #[case::tpm2u( DnaSubstitution::Tpm2u, "TPM2u", "TPM2uf")]
  #[case::tpm3(  DnaSubstitution::Tpm3,  "TPM3",  "TPM3")]
  #[case::tpm3u( DnaSubstitution::Tpm3u, "TPM3u", "TPM3uf")]
  #[case::time(  DnaSubstitution::Time,  "TIMe",  "TIM1")]
  #[case::tim(   DnaSubstitution::Tim,   "TIM",   "TIM1uf")]
  #[case::tim2e( DnaSubstitution::Tim2e, "TIM2e", "TIM2")]
  #[case::tim2(  DnaSubstitution::Tim2,  "TIM2",  "TIM2uf")]
  #[case::tim3e( DnaSubstitution::Tim3e, "TIM3e", "TIM3")]
  #[case::tim3(  DnaSubstitution::Tim3,  "TIM3",  "TIM3uf")]
  #[case::tvme(  DnaSubstitution::Tvme,  "TVMe",  "TVMef")]
  #[case::tvm(   DnaSubstitution::Tvm,   "TVM",   "TVM")]
  #[case::sym(   DnaSubstitution::Sym,   "SYM",   "SYM")]
  #[case::gtr(   DnaSubstitution::Gtr,   "GTR",   "GTR")]
  #[trace]
  fn test_dna_substitution_maps_every_model_to_iqtree_and_coraxlib(
    #[case] model: DnaSubstitution,
    #[case] expected_iqtree: &str,
    #[case] expected_coraxlib: &str,
  ) {
    assert_eq!(
      (expected_iqtree, expected_coraxlib),
      (model.iqtree_name(), model.raxml_ng_name())
    );
  }

  #[rstest]
  #[case::auto(RaxmlNgModel::Auto, "DNA")]
  #[case::default_gtr_g4m(RaxmlNgModel::default(), "GTR+G4m")]
  #[case::fixed_rates_and_frequencies(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Gtr,
      substitution_rates: vec![1.0, 2.0, 1.0, 1.0, 2.0, 1.0],
      frequencies: RaxmlNgFrequencies::Fixed(BaseValues {
        a: 0.3,
        c: 0.2,
        g: 0.2,
        t: 0.3,
      }),
      invariable_sites: RaxmlNgInvariableSites::Fixed { proportion: 0.25 },
      rates: RaxmlNgRates::Gamma(RaxmlNgGamma {
        categories: 8,
        mode: RaxmlNgGammaMode::Median,
        alpha: Some(0.5),
      }),
      ascertainment_bias: RaxmlNgAscertainmentBias::Lewis,
    }),
    "GTR{1/2/1/1/2/1}+FU{0.3/0.2/0.2/0.3}+IU{0.25}+G8a{0.5}+ASC_LEWIS"
  )]
  #[case::freerate_fixed_and_felsenstein(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Time,
      substitution_rates: vec![],
      frequencies: RaxmlNgFrequencies::Counted,
      invariable_sites: RaxmlNgInvariableSites::Empirical,
      rates: RaxmlNgRates::FreeRate(RaxmlNgFreeRate {
        categories: 3,
        rates: vec![0.2, 1.0, 2.5],
        weights: vec![0.3, 0.5, 0.2],
      }),
      ascertainment_bias: RaxmlNgAscertainmentBias::Felsenstein { weight: 100 },
    }),
    "TIM1+FC+IC+R3{0.2/1/2.5}{0.3/0.5/0.2}+ASC_FELS{100}"
  )]
  #[case::estimated_freerate_and_stamatakis(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::K3pu,
      substitution_rates: vec![],
      frequencies: RaxmlNgFrequencies::Estimated,
      invariable_sites: RaxmlNgInvariableSites::Estimated,
      rates: RaxmlNgRates::FreeRate(RaxmlNgFreeRate {
        categories: 4,
        rates: vec![],
        weights: vec![],
      }),
      ascertainment_bias: RaxmlNgAscertainmentBias::Stamatakis(Box::new(RaxmlNgStamatakisCounts {
        a: 10,
        c: 20,
        g: 30,
        t: 40,
      })),
    }),
    "K81uf+FO+I+R4+ASC_STAM{10/20/30/40}"
  )]
  #[case::freerate_rates_without_weights_omits_empty_weights(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Gtr,
      rates: RaxmlNgRates::FreeRate(RaxmlNgFreeRate {
        categories: 2,
        rates: vec![1.0, 2.0],
        weights: vec![],
      }),
      ..RaxmlNgModelSpec::default()
    }),
    "GTR+R2{1/2}"
  )]
  #[case::freerate_weights_without_rates_preserves_empty_rates(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Gtr,
      rates: RaxmlNgRates::FreeRate(RaxmlNgFreeRate {
        categories: 2,
        rates: vec![],
        weights: vec![0.3, 0.7],
      }),
      ..RaxmlNgModelSpec::default()
    }),
    "GTR+R2{}{0.3/0.7}"
  )]
  #[case::negative_zero_invariable_proportion_is_unsigned(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Gtr,
      invariable_sites: RaxmlNgInvariableSites::Fixed { proportion: -0.0 },
      rates: RaxmlNgRates::None,
      ..RaxmlNgModelSpec::default()
    }),
    "GTR+IU{0}"
  )]
  #[case::no_rates(
    RaxmlNgModel::Specified(RaxmlNgModelSpec {
      substitution: DnaSubstitution::Hky,
      rates: RaxmlNgRates::None,
      ..RaxmlNgModelSpec::default()
    }),
    "HKY"
  )]
  #[trace]
  fn test_raxml_ng_model_string(#[case] model: RaxmlNgModel, #[case] expected: &str) {
    assert_eq!(expected, model.model_string());
  }

  #[rstest]
  #[case::default_preset(
    RaxmlNgArgs::default(),
    LibraryInput {
      model: o!("GTR+G4m"),
      options: vec_of_owned!["--extra", "seq-allgap-keep", "--extra", "seq-dup-keep"],
      outgroup: None,
    }
  )]
  #[case::fast_preset(
    RaxmlNgArgs {
      preset: Some(RaxmlNgPreset::Fast),
      ..RaxmlNgArgs::default()
    },
    LibraryInput {
      model: o!("GTR+G4m"),
      options: vec_of_owned!["--fast", "--extra", "seq-allgap-keep", "--extra", "seq-dup-keep"],
      outgroup: None,
    }
  )]
  #[case::stop_rule_emits_after_lh_epsilon_and_all_fields(
    RaxmlNgArgs {
      preset: Some(RaxmlNgPreset::Fast),
      model: Some(RaxmlNgModel::Auto),
      topology: Some(RaxmlNgTopology::AdaptiveFast {
        nni_tolerance: Some(0.5),
        nni_epsilon: Some(2.0),
      }),
      stop_rule: Some(RaxmlNgStopRule::SnRell),
      start_trees: Some(RaxmlNgStartTrees::Counts(RaxmlNgStartTreeCounts {
        random: 2,
        parsimony: 3,
      })),
      difficulty_trees: Some(12),
      parsimony_spr: Some(true),
      parsimony_branch_lengths: Some(RaxmlNgStartBranchLengths::Fixed),
      lh_epsilon: Some(5.0),
      lh_epsilon_triplet: Some(0.0),
      spr_radius: Some(RaxmlNgSprRadius::Fixed { radius: 8 }),
      spr_cutoff: Some(RaxmlNgSprCutoff::Off),
      branch_length_min: Some(1e-8),
      branch_length_max: Some(50.0),
      branch_length_method: Some(RaxmlNgBranchLengthMethod::NrSafe),
      optimize_model: Some(false),
      optimize_branches: Some(true),
      freerate_method: Some(RaxmlNgFreerateMethod::Lbfgsb),
      pattern_compression: Some(false),
      likelihood_kernel: Some(RaxmlNgKernel::TipInner),
      rate_scalers: Some(RaxmlNgRateScalers::Off),
      undetermined_sequences: Some(RaxmlNgUndetermined::Error),
      duplicate_sequences: Some(RaxmlNgDuplicates::Regraft),
      outgroup: Some(vec_of_owned!["s1", "s2"]),
      ..RaxmlNgArgs::default()
    },
    LibraryInput {
      model: o!("DNA"),
      options: vec_of_owned![
        "--fast",
        "--opt-topology",
        "adafast",
        "--nni-tolerance",
        "0.5",
        "--nni-epsilon",
        "2",
        "--tree",
        "rand{2},pars{3}",
        "--pythia-trees",
        "12",
        "--extra",
        "pars-spr",
        "--extra",
        "brlen-start-fixed",
        "--lh-epsilon",
        "5",
        "--stop-rule",
        "sn-rell",
        "--lh-epsilon-triplet",
        "0",
        "--spr-radius",
        "8",
        "--spr-cutoff",
        "off",
        "--blmin",
        "1e-8",
        "--blmax",
        "50",
        "--blopt",
        "nr_safe",
        "--opt-model",
        "off",
        "--opt-branches",
        "on",
        "--opt-freerate",
        "lbfgsb",
        "--pat-comp",
        "off",
        "--site-repeats",
        "off",
        "--tip-inner",
        "on",
        "--rate-scalers",
        "off",
        "--extra",
        "seq-allgap-error",
        "--extra",
        "seq-dup-regraft",
      ],
      outgroup: Some(LibraryOutgroup {
        flag: "--outgroup",
        samples: vec_of_owned!["s1", "s2"],
      }),
    }
  )]
  #[case::compact_reals_and_unsigned_zero(
    RaxmlNgArgs {
      topology: Some(RaxmlNgTopology::Nni {
        tolerance: Some(1e-100),
        epsilon: Some(1e100),
      }),
      lh_epsilon: Some(1e-200),
      lh_epsilon_triplet: Some(-0.0),
      spr_cutoff: Some(RaxmlNgSprCutoff::Fixed { cutoff: 1e-150 }),
      branch_length_min: Some(1e-300),
      branch_length_max: Some(1e300),
      ..RaxmlNgArgs::default()
    },
    LibraryInput {
      model: o!("GTR+G4m"),
      options: vec_of_owned![
        "--opt-topology",
        "nni",
        "--nni-tolerance",
        "1e-100",
        "--nni-epsilon",
        "1e100",
        "--lh-epsilon",
        "1e-200",
        "--lh-epsilon-triplet",
        "0",
        "--spr-cutoff",
        "1e-150",
        "--blmin",
        "1e-300",
        "--blmax",
        "1e300",
        "--extra",
        "seq-allgap-keep",
        "--extra",
        "seq-dup-keep",
      ],
      outgroup: None,
    }
  )]
  #[trace]
  fn test_raxml_ng_library_input(#[case] args: RaxmlNgArgs, #[case] expected: LibraryInput) {
    let params = resolve_params(&args).params;
    assert_eq!((Ok(()), expected), (params.validate(), params.library_input()));
  }

  #[rstest]
  #[case::default_is_augur_settings(
    Raxml8Args {
      preset: Some(Raxml8Preset::Default),
      ..Raxml8Args::default()
    },
    LibraryInput {
      model: o!("GTRCAT"),
      options: vec_of_owned!["-f", "d", "-c", "25", "-e", "0.1", "-N", "1", "-O"],
      outgroup: None,
    }
  )]
  #[case::parsimony_stepwise_addition_and_gamma_asc(
    Raxml8Args {
      search: Some(Raxml8Search::ParsimonyStepwiseAddition),
      model: Some(Raxml8Model::Hky),
      frequencies: Some(Raxml8Frequencies::Estimated),
      rate_optimizer: Some(Raxml8RateOptimizer::Brent),
      rates: Some(Raxml8Rates::Gamma),
      final_optimization: Some(false),
      rate_heterogeneity: Some(false),
      gamma_median: Some(true),
      invariable_sites: Some(true),
      ascertainment_bias: Some(Raxml8AscertainmentBias::Lewis),
      model_epsilon: Some(0.01),
      start_trees: Some(Raxml8StartTrees {
        kind: Raxml8StartTreeKind::Random,
        count: 3,
      }),
      spr_radius: Some(Raxml8SprRadius::Fixed { radius: 10 }),
      convergence_stop: Some(true),
      pattern_compression: Some(false),
      save_memory: Some(true),
      undetermined_sequences: Some(Raxml8Undetermined::Error),
      outgroup: Some(vec_of_owned!["a", "b"]),
      ..Raxml8Args::default()
    },
    LibraryInput {
      model: o!("ASC_GTRGAMMAIX"),
      options: vec_of_owned![
        "-X",
        "--HKY85",
        "--no-bfgs",
        "-F",
        "-V",
        "-u",
        "-e",
        "0.01",
        "-d",
        "-N",
        "3",
        "-i",
        "10",
        "-D",
        "-H",
        "-U",
        "--asc-corr",
        "lewis",
      ],
      outgroup: Some(LibraryOutgroup {
        flag: "-o",
        samples: vec_of_owned!["a", "b"],
      }),
    }
  )]
  #[case::parsimony_with_spr(
    Raxml8Args {
      search: Some(Raxml8Search::Parsimony),
      rates: Some(Raxml8Rates::Cat(Raxml8Cat { categories: 10 })),
      ..Raxml8Args::default()
    },
    LibraryInput {
      model: o!("GTRCAT"),
      options: vec_of_owned!["-y", "-c", "10", "-e", "0.1", "-N", "1", "-O"],
      outgroup: None,
    }
  )]
  #[trace]
  fn test_raxml8_library_input(#[case] args: Raxml8Args, #[case] expected: LibraryInput) {
    let params = resolve_params(&args).params;
    assert_eq!((Ok(()), expected), (params.validate(), params.library_input()));
  }

  #[rstest]
  #[case::default_is_double_precision_deterministic(
    VeryfasttreeArgs {
      preset: Some(VeryfasttreePreset::Default),
      ..VeryfasttreeArgs::default()
    },
    LibraryInput {
      model: o!(""),
      options: vec_of_owned!["-nt", "-nosupport", "-cat", "20", "-double-precision", "-threads-mode", "1"],
      outgroup: None,
    }
  )]
  #[case::single_precision_and_all_fields(
    VeryfasttreeArgs {
      model: Some(FasttreeModel::Gtr),
      rates: Some(FasttreeRates::Cat(FasttreeCat {
        categories: 8,
        gamma: true,
      })),
      precision: Some(VeryfasttreePrecision::Single),
      gtr_rates: Some(VeryfasttreeGtrRates {
        ac: 0.2,
        ag: 0.3,
        at: 0.2,
        cg: 0.3,
        ct: 1.5,
        gt: 1.0,
      }),
      gtr_frequencies: Some(VeryfasttreeFrequencies {
        a: 0.3,
        c: 0.2,
        g: 0.2,
        t: 0.3,
      }),
      neighbor_joining: Some(VeryfasttreeNeighborJoining::TopHits(VeryfasttreeTopHits {
        fastest: true,
        multiplier: Some(1.5),
        close: Some(0.75),
        refresh: Some(0.5),
        second_level: Some(false),
      })),
      join_weighting: Some(VeryfasttreeJoinWeighting::Bionj),
      distance: Some(VeryfasttreeDistance::Uncorrected),
      pseudocount_weight: Some(1.0),
      minimum_evolution: Some(VeryfasttreeMinimumEvolution::On(VeryfasttreeMinimumEvolutionMoves {
        nni_rounds: Some(4),
        spr_rounds: Some(2),
        spr_length: Some(15),
      })),
      slow_nni: Some(true),
      maximum_likelihood: Some(VeryfasttreeMaximumLikelihood::Nni(VeryfasttreeMlNni {
        rounds: Some(5),
        accuracy: Some(2),
      })),
      threads_mode: Some(VeryfasttreeThreadsMode::Fast),
      threads_level: Some(4),
      partitioning_window: Some(20),
      exp: Some(VeryfasttreeExp::Fast2),
      ..VeryfasttreeArgs::default()
    },
    LibraryInput {
      model: o!(""),
      options: vec_of_owned![
        "-nt",
        "-nosupport",
        "-gtr",
        "-cat",
        "8",
        "-gamma",
        "-gtrrates",
        "0.2",
        "0.3",
        "0.2",
        "0.3",
        "1.5",
        "1",
        "-gtrfreq",
        "0.3",
        "0.2",
        "0.2",
        "0.3",
        "-fastest",
        "-topm",
        "1.5",
        "-close",
        "0.75",
        "-refresh",
        "0.5",
        "-no2nd",
        "-bionj",
        "-rawdist",
        "-pseudo",
        "1",
        "-nni",
        "4",
        "-spr",
        "2",
        "-sprlength",
        "15",
        "-slownni",
        "-mlnni",
        "5",
        "-mlacc",
        "2",
        "-threads-mode",
        "0",
        "-threads-level",
        "4",
        "-threads-ptw",
        "20",
        "-fastexp",
        "2",
      ],
      outgroup: None,
    }
  )]
  #[trace]
  fn test_veryfasttree_library_input(#[case] args: VeryfasttreeArgs, #[case] expected: LibraryInput) {
    let params = resolve_params(&args).params;
    assert_eq!((Ok(()), expected), (params.validate(), params.library_input()));
  }

  #[rstest]
  #[case::zero_start_trees(
    RaxmlNgArgs {
      start_trees: Some(RaxmlNgStartTrees::Counts(RaxmlNgStartTreeCounts {
        random: 0,
        parsimony: 0,
      })),
      ..RaxmlNgArgs::default()
    },
    InvalidBuildParam {
      field: "start_trees",
      value: o!("0"),
      bound: o!("at least 1"),
    }
  )]
  #[case::infinite_alpha(
    RaxmlNgArgs {
      model: Some(RaxmlNgModel::Specified(RaxmlNgModelSpec {
        rates: RaxmlNgRates::Gamma(RaxmlNgGamma {
          alpha: Some(f64::INFINITY),
          ..RaxmlNgGamma::default()
        }),
        ..RaxmlNgModelSpec::default()
      })),
      ..RaxmlNgArgs::default()
    },
    InvalidBuildParam {
      field: "model.rates.alpha",
      value: o!("inf"),
      bound: o!("a finite number"),
    }
  )]
  #[case::duplicate_outgroup(
    RaxmlNgArgs {
      outgroup: Some(vec_of_owned!["s1", "s1"]),
      ..RaxmlNgArgs::default()
    },
    InvalidBuildParam {
      field: "outgroup",
      value: o!("'s1'"),
      bound: o!("a list of distinct sample names"),
    }
  )]
  #[trace]
  fn test_raxml_ng_validate_rejects_invalid_values(#[case] args: RaxmlNgArgs, #[case] expected: InvalidBuildParam) {
    let actual = resolve_params(&args).params.validate();
    assert_eq!(Err(expected), actual);
  }
}
