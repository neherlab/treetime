#[cfg(test)]
mod tests {
  use crate::error::OperationError;
  use crate::optimize::indel::IndelPolicy;
  use crate::optimize::params::SprSettings;
  use crate::optimize::trace::OptimizeObjective;
  use eyre::Report;
  use helpers::{Case, Run, clades, final_log_lh};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;

  const SWAPS: [(usize, usize); 3] = [(0, 17), (5, 30), (11, 24)];

  const TOLERANCE: f64 = 0.1;

  #[test]
  fn test_spr_refinement_from_swapped_tips_reaches_the_likelihood_of_the_true_tree() -> Result<(), Report> {
    let case = Case::simulate(1, &[1.0])?;
    let swapped = case.swapped(&SWAPS);

    let truth = case.optimize(&case.alignments, &Run::default())?;
    let without = case.optimize(&swapped, &Run::default())?;
    let with = case.optimize(&swapped, &Run::spr())?;

    let (truth, without, with) = (final_log_lh(&truth)?, final_log_lh(&without)?, final_log_lh(&with)?);
    assert!(
      with >= truth - TOLERANCE,
      "SPR from swapped tips reaches {with}, the true tree {truth}"
    );
    assert!(
      with > without + 1.0,
      "SPR from swapped tips reaches {with}, no better than {without} without it"
    );
    Ok(())
  }

  #[test]
  fn test_spr_refinement_with_partitions_of_very_different_rates_reaches_the_likelihood_of_the_true_tree()
  -> Result<(), Report> {
    let case = Case::simulate(2, &[0.1, 1.0, 5.0])?;
    let swapped = case.swapped(&SWAPS);

    let truth = case.optimize(&case.alignments, &Run::default())?;
    let with = case.optimize(&swapped, &Run::spr())?;

    let rates = with
      .partitions
      .iter()
      .map(|partition| partition.model.as_ref().map_or(f64::NAN, |gtr| gtr.mu()))
      .collect_vec();
    let (truth, with) = (final_log_lh(&truth)?, final_log_lh(&with)?);
    assert!(
      with >= truth - TOLERANCE,
      "SPR from swapped tips reaches {with}, the true tree {truth}"
    );
    assert!(
      rates[0] < rates[1] && rates[1] < rates[2],
      "the rates of the partitions keep the order of the simulated rates: {rates:?}"
    );
    Ok(())
  }

  #[test]
  fn test_spr_refinement_optimizes_sequences_alone_and_the_final_phase_the_requested_objective() -> Result<(), Report> {
    let case = Case::simulate(3, &[1.0])?;
    let swapped = case.with_gaps(&case.swapped(&SWAPS))?;

    let with = case.optimize(
      &swapped,
      &Run {
        indel_policy: IndelPolicy::Include,
        ..Run::spr()
      },
    )?;

    let objectives = with.trace.iter().map(|row| row.objective).dedup().collect_vec();
    assert_eq!(
      vec![OptimizeObjective::Sequence, OptimizeObjective::SequenceAndIndels],
      objectives
    );
    let log_lh = final_log_lh(&with)?;
    assert!(log_lh.is_finite(), "the final phase ends at {log_lh}");
    Ok(())
  }

  #[test]
  fn test_spr_refinement_is_refused_with_the_dense_representation() -> Result<(), Report> {
    let case = Case::simulate(4, &[1.0])?;

    let result = case.optimize(
      &case.alignments,
      &Run {
        dense: true,
        ..Run::spr()
      },
    );

    assert!(matches!(result, Err(OperationError::InvalidParams(_))), "{result:?}");
    Ok(())
  }

  #[test]
  fn test_spr_refinement_starts_from_the_last_fit_of_an_exhausted_iteration_limit() -> Result<(), Report> {
    let newick = "((a:0.1,c:0.1):0.1,((b:0.1,d:0.1):0.1,(e:0.1,f:0.1):0.1):0.1);";
    let output = helpers::optimize_newick(
      newick,
      1,
      Some(SprSettings {
        max_cycles: 0,
        ..SprSettings::default()
      }),
    )?;

    let log_lhs = output.trace.iter().map(|lh| lh.log_lh.value()).collect_vec();
    assert!(log_lhs.len() >= 3, "{log_lhs:?}");
    assert!(
      log_lhs[1] > log_lhs[0] + 1.0,
      "the fit before the search is not evaluated: {log_lhs:?}"
    );
    assert!(
      (log_lhs[2] - log_lhs[1]).abs() < 1e-6,
      "the search starts elsewhere: {log_lhs:?}"
    );
    Ok(())
  }

  #[rstest::rstest]
  #[case::negative(-1.0)]
  #[case::not_finite(f64::NAN)]
  #[trace]
  fn test_spr_refinement_refuses_a_least_gain_that_is_negative_or_not_finite(
    #[case] min_gain: f64,
  ) -> Result<(), Report> {
    let case = Case::simulate(4, &[1.0])?;

    let result = case.optimize(
      &case.alignments,
      &Run {
        spr: Some(SprSettings {
          min_gain,
          ..SprSettings::default()
        }),
        ..Run::default()
      },
    );

    assert!(matches!(result, Err(OperationError::InvalidParams(_))), "{result:?}");
    Ok(())
  }

  #[test]
  fn test_spr_refinement_is_skipped_at_an_iteration_limit_of_zero() -> Result<(), Report> {
    let case = Case::simulate(5, &[1.0])?;
    let swapped = case.swapped(&SWAPS);

    let with = case.optimize(
      &swapped,
      &Run {
        max_iter: 0,
        ..Run::spr()
      },
    )?;

    let (before, after) = clades((&case.tree.graph, &case.tree.names), (&with.graph, &with.names))?;
    assert_eq!(before, after);
    Ok(())
  }

  #[test]
  fn test_spr_settings_default_to_the_measured_search() {
    assert_eq!(
      SprSettings {
        min_gain: 1e-3,
        radius: 10,
        max_cycles: 10,
      },
      SprSettings::default()
    );
  }

  #[rstest::rstest]
  #[case::internal_unary_node("(((a:0.1):0.1,c:0.1):0.1,((b:0.1,d:0.1):0.1,(e:0.1,f:0.1):0.1):0.1);")]
  #[case::chain_of_two_unary_nodes("((((a:0.1):0.1):0.1,c:0.1):0.1,((b:0.1,d:0.1):0.1,(e:0.1,f:0.1):0.1):0.1);")]
  #[case::unary_root("(((a:0.1,c:0.1):0.1,((b:0.1,d:0.1):0.1,(e:0.1,f:0.1):0.1):0.1):0.1);")]
  #[trace]
  fn test_spr_refinement_moves_other_subtrees_of_a_tree_with_unary_nodes(#[case] newick: &str) -> Result<(), Report> {
    let without = helpers::optimize_newick(newick, 2, None)?;
    let with = helpers::optimize_newick(newick, 2, Some(SprSettings::default()))?;

    let (without_lh, with_lh) = (final_log_lh(&without)?, final_log_lh(&with)?);
    assert!(
      with_lh > without_lh + 1.0,
      "SPR reaches {with_lh}, no better than {without_lh} without it"
    );
    assert_eq!(helpers::tip_names(&without), helpers::tip_names(&with));
    Ok(())
  }

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::error::OperationError;
    use crate::gtr::get_gtr::{GtrModel, JC69Params};
    use crate::optimize::indel::IndelPolicy;
    use crate::optimize::params::{BranchOptMethod, InitialGuessMode, OptimizeLoopSettings, SprSettings, TopologyOps};
    use crate::optimize::partition_rates::PartitionRates;
    use crate::optimize::pipeline::{OptimizeInput, OptimizeOutput, OptimizeParams, run};
    use crate::partition::split::SequenceInput;
    use crate::progress::NoopProgress;
    use crate::test_utils::{
      CaseSpec, ModelFamily, NUC_ALPHABET, complete_sequence_source, graph_clade_keys, nuc_records,
      optimize_input_alignments,
    };
    use eyre::Report;
    use itertools::Itertools;
    use std::collections::BTreeSet;
    use treetime_graph::clades::TipIds;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::{EdgeMap, NodeMap};
    use treetime_graph::node_names::NodeNames;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::Seq;
    use treetime_simulation::coalescent::{SampleBatch, SimulatedTree};
    use treetime_simulation::evolve::evolve_sequences;
    use treetime_simulation::substitution_model::SubstitutionModel;
    use treetime_simulation::tc_schedule::TcSchedule;
    use treetime_utils::cast::ToF64Exact;
    use treetime_utils::make_report;
    use treetime_utils::sync::random::get_random_number_generator;

    const BATCH_COUNT: usize = 8;
    const TIPS_PER_BATCH: usize = 5;
    const SAMPLING_WINDOW: f64 = 2.0;
    const CONSTANT_TC: f64 = 5.0;
    const MU: f64 = 0.02;
    const SITES: usize = 2000;
    const GAPPED: [usize; 4] = [2, 9, 21, 33];
    const GAP: std::ops::Range<usize> = 100..112;

    pub(super) struct Case {
      pub(super) tree: SimulatedTree,
      pub(super) alignments: Vec<NodeMap<Seq>>,
      durations: EdgeMap<f64>,
    }

    #[derive(Clone, Copy, Debug)]
    pub(super) struct Run {
      pub(super) spr: Option<SprSettings>,
      pub(super) indel_policy: IndelPolicy,
      pub(super) dense: bool,
      pub(super) max_iter: usize,
    }

    impl Default for Run {
      fn default() -> Self {
        Self {
          spr: None,
          indel_policy: IndelPolicy::Exclude,
          dense: false,
          max_iter: 10,
        }
      }
    }

    impl Run {
      pub(super) fn spr() -> Self {
        Self {
          spr: Some(SprSettings::default()),
          ..Self::default()
        }
      }
    }

    impl Case {
      pub(super) fn simulate(seed: u64, rates: &[f64]) -> Result<Self, Report> {
        let case = CaseSpec {
          seed,
          sampling: forty_tips(),
          schedule: TcSchedule::constant(CONSTANT_TC)?,
          model: ModelFamily::Jc69,
          mu: MU,
          length: SITES,
        }
        .simulate()?;
        let durations = case.tree.edge_durations();
        let mut rng = get_random_number_generator(seed);
        let alignments = rates
          .iter()
          .map(|&rate| {
            let model = SubstitutionModel::jc69(MU * rate)?;
            Ok(evolve_sequences(&case.tree.graph, &durations, &model, SITES, &mut rng)?.sequences)
          })
          .collect::<Result<Vec<_>, Report>>()?;
        Ok(Self {
          tree: case.tree,
          alignments,
          durations,
        })
      }

      fn leaves(&self) -> Vec<treetime_graph::node::GraphNodeKey> {
        self.tree.graph.get_leaves().map(|leaf| leaf.key()).sorted().collect()
      }

      pub(super) fn swapped(&self, pairs: &[(usize, usize)]) -> Vec<NodeMap<Seq>> {
        let leaves = self.leaves();
        let mut alignments = self.alignments.clone();
        for sequences in &mut alignments {
          for &(a, b) in pairs {
            let (a, b) = (leaves[a], leaves[b]);
            let (seq_a, seq_b) = (sequences[&a].clone(), sequences[&b].clone());
            sequences.insert(a, seq_b);
            sequences.insert(b, seq_a);
          }
        }
        alignments
      }

      pub(super) fn with_gaps(&self, alignments: &[NodeMap<Seq>]) -> Result<Vec<NodeMap<Seq>>, Report> {
        let leaves = self.leaves();
        let mut alignments = alignments.to_vec();
        for sequences in &mut alignments {
          for &index in &GAPPED {
            let leaf = leaves[index];
            let gapped = sequences[&leaf]
              .as_str()
              .char_indices()
              .map(|(position, base)| if GAP.contains(&position) { '-' } else { base })
              .collect::<String>();
            sequences.insert(leaf, Seq::try_from_str(&gapped)?);
          }
        }
        Ok(alignments)
      }

      pub(super) fn optimize(
        &self,
        alignments: &[NodeMap<Seq>],
        run_with: &Run,
      ) -> Result<OptimizeOutput, OperationError> {
        let input = optimize_input_alignments(
          &self.tree,
          alignments,
          &self.durations,
          &GtrModel::JC69(JC69Params::default()),
        )
        .map_err(OperationError::InvalidInput)?;
        let params = OptimizeParams {
          dense: Some(run_with.dense),
          initial_guess: InitialGuessMode::Always,
          reroot_spec: None,
          loop_settings: OptimizeLoopSettings {
            max_iter: run_with.max_iter,
            dp: 0.01,
            damping: 0.0,
            opt_method: BranchOptMethod::Brent,
            indel_policy: run_with.indel_policy,
            topology_ops: TopologyOps::NONE,
            partition_rates: PartitionRates::Estimate,
            spr: run_with.spr,
          },
        };
        run(&params, input, &NoopCancel, &NoopProgress, &NoopProgress)
      }
    }

    pub(super) fn final_log_lh(output: &OptimizeOutput) -> Result<f64, Report> {
      output
        .trace
        .last()
        .map(|row| row.log_lh.value())
        .ok_or_else(|| make_report!("The loop evaluated nothing"))
    }

    pub(super) fn clades(
      (graph_a, names_a): (&Graph, &NodeNames),
      (graph_b, names_b): (&Graph, &NodeNames),
    ) -> Result<(BTreeSet<Vec<usize>>, BTreeSet<Vec<usize>>), Report> {
      let mut ids = TipIds::default();
      let a = graph_clade_keys(graph_a, names_a, &mut ids)?.into_values().collect();
      let b = graph_clade_keys(graph_b, names_b, &mut ids)?.into_values().collect();
      Ok((a, b))
    }

    const SIX_TIPS: &str = ">a\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAAA\n>b\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAAAAAAAA\n>c\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTCCCCCCCCCC\n>d\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTCCCCCCCCCC\n>e\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTGGGGGGGGGG\n>f\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTGGGGGGGGGG\n";

    pub(super) fn optimize_newick(
      newick: &str,
      max_iter: usize,
      spr: Option<SprSettings>,
    ) -> Result<OptimizeOutput, Report> {
      let parse = nwk_read(newick.as_bytes())?;
      let source = complete_sequence_source(
        &parse.graph,
        &parse.names,
        nuc_records(SIX_TIPS)?,
        &NUC_ALPHABET,
        "aln.fasta",
      )?;
      let params = OptimizeParams {
        dense: Some(false),
        initial_guess: InitialGuessMode::Auto,
        reroot_spec: None,
        loop_settings: OptimizeLoopSettings {
          max_iter,
          dp: 0.01,
          damping: 0.0,
          opt_method: BranchOptMethod::Brent,
          indel_policy: IndelPolicy::Exclude,
          topology_ops: TopologyOps::NONE,
          partition_rates: PartitionRates::Estimate,
          spr,
        },
      };
      let input = OptimizeInput {
        graph: parse.graph,
        names: parse.names,
        sequences: SequenceInput::whole_alignments(vec![source], &GtrModel::JC69(JC69Params::default()))?,
        branch_lengths: parse.branch_lengths,
        scopes: None,
      };
      run(&params, input, &NoopCancel, &NoopProgress, &NoopProgress).map_err(|error| error.into_report())
    }

    pub(super) fn tip_names(output: &OptimizeOutput) -> BTreeSet<String> {
      output
        .graph
        .get_leaves()
        .map(|leaf| output.names[leaf.key()].to_owned())
        .collect()
    }

    fn forty_tips() -> Vec<SampleBatch> {
      (0..BATCH_COUNT)
        .map(|batch| SampleBatch {
          tau: SAMPLING_WINDOW * batch.to_f64_exact() / (BATCH_COUNT - 1).to_f64_exact(),
          count: TIPS_PER_BATCH,
        })
        .collect()
    }
  }
}
