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

  /// Pairs of leaves, by their order among the leaves, whose sequences change places: each swap moves two tips away
  /// from where their sequences evolved.
  const SWAPS: [(usize, usize); 3] = [(0, 17), (5, 30), (11, 24)];

  /// The loop stops within its tolerance of a fixed point, so two runs to the same tree agree to about that much.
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

  mod helpers {
    use crate::cancel::NoopCancel;
    use crate::error::OperationError;
    use crate::gtr::get_gtr::{GtrModel, JC69Params};
    use crate::optimize::indel::IndelPolicy;
    use crate::optimize::params::{BranchOptMethod, InitialGuessMode, OptimizeLoopSettings, SprSettings, TopologyOps};
    use crate::optimize::partition_rates::PartitionRates;
    use crate::optimize::pipeline::{OptimizeOutput, OptimizeParams, run};
    use crate::progress::NoopProgress;
    use crate::test_utils::{CaseSpec, ModelFamily, graph_clade_keys, optimize_input_alignments};
    use eyre::Report;
    use itertools::Itertools;
    use std::collections::BTreeSet;
    use treetime_graph::clades::TipIds;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::{EdgeMap, NodeMap};
    use treetime_graph::node_names::NodeNames;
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
    /// Leaves, by their order among the leaves, that lose the columns `GAP` to one deletion each.
    const GAPPED: [usize; 4] = [2, 9, 21, 33];
    const GAP: std::ops::Range<usize> = 100..112;

    /// A simulated tree with one alignment per relative rate.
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

      /// The alignments with the sequences of each pair of leaves exchanged.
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

      /// The alignments with the columns `GAP` deleted in the leaves `GAPPED`.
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

    /// The log-likelihood of the last evaluation of the loop.
    pub(super) fn final_log_lh(output: &OptimizeOutput) -> Result<f64, Report> {
      output
        .trace
        .last()
        .map(|row| row.log_lh.value())
        .ok_or_else(|| make_report!("The loop evaluated nothing"))
    }

    /// The clades of two trees, each as the set of its clades of tip ids that both trees share.
    pub(super) fn clades(
      (graph_a, names_a): (&Graph, &NodeNames),
      (graph_b, names_b): (&Graph, &NodeNames),
    ) -> Result<(BTreeSet<Vec<usize>>, BTreeSet<Vec<usize>>), Report> {
      let mut ids = TipIds::default();
      let a = graph_clade_keys(graph_a, names_a, &mut ids)?.into_values().collect();
      let b = graph_clade_keys(graph_b, names_b, &mut ids)?.into_values().collect();
      Ok((a, b))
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
