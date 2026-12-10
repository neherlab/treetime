#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::gtr::gamma::GammaRates;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::partition_model::PartitionModel;
  use crate::partition::marginal::mixture::__tests__::fixtures::tests::helpers::{GAP_FREE, MISSING_DATA, fixture};
  use crate::partition::marginal::mixture::dense::DenseCategory;
  use crate::partition::marginal::mixture::transition_counts::{DenseMixtureCounts, count_dense_mixture_transitions};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::test_utils::{
    expand_sparse_edges, expand_sparse_roots, expanded_dense_inputs, make_nonuniform_gtr, run_dense_marginal,
  };
  use eyre::Report;
  use helpers::{CherrySite, closed_form_cherry_counts};
  use ndarray::Array2;
  use rstest::rstest;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::{AlignmentRecord, Seq};
  use treetime_utils::{pretty_assert_abs_diff_eq, pretty_assert_relative_eq};

  #[test]
  fn test_mixture_transition_counts_cherry_match_closed_form_jc69() -> Result<(), Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(b"(A:0.1,B:0.3)R;".as_slice())?;
    let records = vec![
      AlignmentRecord {
        name: "A".to_owned(),
        seq: Seq::try_from_str("AA")?,
      },
      AlignmentRecord {
        name: "B".to_owned(),
        seq: Seq::try_from_str("AC")?,
      },
    ];
    let gamma = GammaRates::new(2, 0.5)?;
    let model = PartitionModel::new(jc69(JC69Params::default())?, gamma.clone());
    let (_, reconstruction) = run_dense_marginal(&graph, &branch_lengths, &names, &records, model)?;

    let actual = reconstruction.transition_counts(&graph, &branch_lengths_or_zero(&branch_lengths))?;

    let sites = [CherrySite { a: 0, b: 0 }, CherrySite { a: 0, b: 1 }];
    let expected = closed_form_cherry_counts(&sites, [0.1, 0.3], &gamma);
    pretty_assert_abs_diff_eq!(expected.nij, actual.nij, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(expected.Ti, actual.Ti, epsilon = 1e-12);
    pretty_assert_abs_diff_eq!(expected.root_state, actual.root_state, epsilon = 1e-12);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::gap_free(    &GAP_FREE)]
  #[case::missing_data(&MISSING_DATA)]
  #[trace]
  fn test_mixture_transition_counts_sparse_match_dense_on_expanded_messages(
    #[case] alignment: &[(&str, &str)],
  ) -> Result<(), Report> {
    let fixture = fixture(alignment)?;
    let graph = &fixture.graph;
    let branch_lengths = &fixture.branch_lengths;
    let model = PartitionModel::new(make_nonuniform_gtr()?, GammaRates::new(4, 0.7)?);
    let (reconstruction, _) = SparseReconstruction::seeded(fixture.sparse, model.clone(), fixture.sparse_nodes)
      .marginal_update(graph, branch_lengths, &NoopCancel)?;

    let actual = reconstruction.transition_counts(graph, branch_lengths)?;

    let partition = &reconstruction.partition;
    let mixture = reconstruction.mixture.as_ref().expect("a gamma model reconstructs as a rate mixture");
    let categories = mixture
      .categories
      .iter()
      .map(|category| {
        let edges = expand_sparse_edges(
          partition,
          graph,
          &category.node_states,
          &category.edges.backward,
          &category.edges.forward,
        )?;
        Ok(DenseCategory {
          gtr: category.gtr.clone(),
          backward: edges.backward,
          forward: edges.forward,
        })
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let root_key = partition.inheritance.root(&GraphSchedule::new(graph)?)?;
    let root_sequence = &reconstruction.node_states[&root_key].sequence;
    let posterior = Array2::from_shape_fn((partition.length, categories.len()), |(pos, k)| {
      mixture.mixture.posterior(pos, root_sequence[pos])[k]
    });
    let roots = expand_sparse_roots(partition, graph, &reconstruction.node_states)?;
    let inputs = expanded_dense_inputs(partition);
    let counts = DenseMixtureCounts {
      inputs: &inputs,
      categories: &categories,
      posterior: &posterior,
      rates: model.gamma().rates(),
      node_states: &roots,
    };
    let expected = count_dense_mixture_transitions(&counts, graph, branch_lengths)?;

    pretty_assert_relative_eq!(expected.nij, actual.nij, max_relative = 1e-12);
    pretty_assert_relative_eq!(expected.Ti, actual.Ti, max_relative = 1e-12);
    pretty_assert_relative_eq!(expected.root_state, actual.root_state, max_relative = 1e-12);
    Ok(())
  }

  mod helpers {
    use crate::gtr::gamma::GammaRates;
    use itertools::izip;
    use ndarray::{Array1, Array2};

    const N_STATES: usize = 4;
    const PI: f64 = 0.25;

    #[derive(Clone, Copy, Debug)]
    pub(super) struct CherrySite {
      pub(super) a: usize,
      pub(super) b: usize,
    }

    pub(super) struct ExpectedCounts {
      pub(super) nij: Array2<f64>,
      pub(super) Ti: Array1<f64>,
      pub(super) root_state: Array1<f64>,
    }

    pub(super) fn closed_form_cherry_counts(
      sites: &[CherrySite],
      lengths: [f64; 2],
      gamma: &GammaRates,
    ) -> ExpectedCounts {
      let mut nij = Array2::zeros((N_STATES, N_STATES));
      let mut Ti = Array1::zeros(N_STATES);
      let mut root_state = Array1::zeros(N_STATES);
      for &CherrySite { a, b } in sites {
        let leaves = [a, b];
        let category_lh = gamma
          .rates()
          .iter()
          .map(|&rate| {
            (0..N_STATES)
              .map(|j| PI * jc69_p(rate * lengths[0], a, j) * jc69_p(rate * lengths[1], b, j))
              .sum::<f64>()
          })
          .collect::<Vec<f64>>();
        let total: f64 = izip!(gamma.weights(), &category_lh).map(|(w, lh)| w * lh).sum();
        let mut mixed_root = [0.0; N_STATES];
        for (&rate, &weight, &lh) in izip!(gamma.rates(), gamma.weights(), &category_lh) {
          let posterior = weight * lh / total;
          for edge in 0..2 {
            let (child, other) = (leaves[edge], leaves[1 - edge]);
            let (length, other_length) = (lengths[edge], lengths[1 - edge]);
            let joint: Vec<f64> = (0..N_STATES)
              .map(|j| jc69_p(rate * length, child, j) * PI * jc69_p(rate * other_length, other, j))
              .collect();
            let joint_total: f64 = joint.iter().sum();
            for parent in 0..N_STATES {
              let probability = joint[parent] / joint_total;
              nij[[child, parent]] += posterior * probability;
              let stays = if parent == child { 1.0 } else { 0.0 };
              Ti[parent] += 0.5 * rate * length * posterior * (probability + stays);
            }
          }
          let root: Vec<f64> = (0..N_STATES)
            .map(|j| PI * jc69_p(rate * lengths[0], a, j) * jc69_p(rate * lengths[1], b, j))
            .collect();
          let root_total: f64 = root.iter().sum();
          for (mixed, value) in izip!(&mut mixed_root, root) {
            *mixed += posterior * value / root_total;
          }
        }
        let best = (0..N_STATES)
          .max_by(|&i, &j| mixed_root[i].total_cmp(&mixed_root[j]))
          .unwrap_or(0);
        root_state[best] += 1.0;
      }
      nij.diag_mut().fill(0.0);
      ExpectedCounts { nij, Ti, root_state }
    }

    fn jc69_p(distance: f64, from: usize, to: usize) -> f64 {
      let same = if from == to { 1.0 } else { 0.0 };
      0.25 + (same - 0.25) * (-4.0 / 3.0 * distance).exp()
    }
  }
}
