#[cfg(test)]
mod tests {
  use eyre::Report;
  use helpers::{IqtreeInputs, IqtreeOutputs, Representation};
  use rstest::rstest;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( Representation::Dense)]
  #[case::sparse(Representation::Sparse)]
  #[trace]
  fn test_gm_gtr_iqtree_log_lh_is_the_sum_of_the_site_log_lh(#[case] representation: Representation) -> Result<(), Report> {
    let inputs = IqtreeInputs::load()?;
    let iqtree = IqtreeOutputs::load()?;

    let actual = inputs.log_lh(representation)?;

    pretty_assert_abs_diff_eq!(iqtree.site_log_lh.sum(), actual, epsilon = 1e-12);
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::gtr::gtr::{GTR, Mu};
    use crate::test_utils::{run_dense_marginal, run_sparse_marginal};
    use deser::Deserialize;
    use eyre::Report;
    use ndarray::{Array1, Array2};
    use std::path::Path;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::{AlignmentRecord, Seq};
    use treetime_utils::adapters::{Array2Rows, ArrayVec};
    use treetime_utils::io::json::json_read_file;

    const FIXTURES_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/src/gtr/__tests__/__fixtures__");

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Representation {
      Dense,
      Sparse,
    }

    #[derive(Debug, Deserialize)]
    pub(super) struct IqtreeInputs {
      tree: String,
      #[deser(rename = "W", deserialize_as = Array2Rows)]
      w: Array2<f64>,
      #[deser(deserialize_as = ArrayVec)]
      pi: Array1<f64>,
      mu: f64,
      alignment: Vec<IqtreeRecord>,
    }

    impl IqtreeInputs {
      pub(super) fn load() -> Result<Self, Report> {
        json_read_file(Path::new(FIXTURES_DIR).join("gm_gtr_iqtree_inputs.json"))
      }

      pub(super) fn log_lh(&self, representation: Representation) -> Result<f64, Report> {
        let parsed = nwk_read(self.tree.as_bytes())?;
        let records = self
          .alignment
          .iter()
          .map(|record| {
            Ok(AlignmentRecord {
              name: record.name.clone(),
              seq: Seq::try_from_str(&record.seq)?,
            })
          })
          .collect::<Result<Vec<_>, Report>>()?;
        let gtr = GTR::builder()
          .n_states(Alphabet::default().n_canonical())
          .mu(Mu::Normalized(self.mu))
          .W(self.w.clone())
          .pi(self.pi.clone())
          .build()?;
        let (graph, branch_lengths, names) = (&parsed.graph, &parsed.branch_lengths, &parsed.names);
        Ok(match representation {
          Representation::Dense => run_dense_marginal(graph, branch_lengths, names, &records, gtr)?.0,
          Representation::Sparse => run_sparse_marginal(graph, branch_lengths, names, &records, gtr)?.0,
        })
      }
    }

    #[derive(Debug, Deserialize)]
    struct IqtreeRecord {
      name: String,
      seq: String,
    }

    #[derive(Debug, Deserialize)]
    pub(super) struct IqtreeOutputs {
      #[deser(deserialize_as = ArrayVec)]
      pub(super) site_log_lh: Array1<f64>,
    }

    impl IqtreeOutputs {
      pub(super) fn load() -> Result<Self, Report> {
        json_read_file(Path::new(FIXTURES_DIR).join("gm_gtr_iqtree_outputs.json"))
      }
    }
  }
}
