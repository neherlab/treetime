#[cfg(test)]
mod tests {
  use crate::results::models::{RunModel, run_models};
  use eyre::Report;
  use indoc::indoc;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use treetime::gtr::get_gtr::{GammaOutput, ModelOutput};
  use treetime::gtr::shared_params::SharedParam;
  use treetime_utils::io::json::json_read_str;

  #[test]
  fn test_run_models_give_the_frequencies_and_the_rates_from_each_state_to_each_other() -> Result<(), Report> {
    let output: ModelOutput = json_read_str(indoc! {r#"{
      "alignments": [{ "alignment": 1, "path": "aln.fasta", "sites": 100 }],
      "models": [{
        "kind": "sequence",
        "partition": 1,
        "alignment": 1,
        "sites": 100,
        "site_ranges": ["1-100"],
        "states": ["A", "C", "G"],
        "model_type": "inferred",
        "model_name": "infer",
        "mu": 2.0,
        "pi": [0.5, 0.25, 0.25],
        "W": [[0.0, 1.0, 4.0], [1.0, 0.0, 2.0], [4.0, 2.0, 0.0]],
        "n_states": 3
      }]
    }"#})?;

    let models = run_models(Some(&output));

    let RunModel::Sequence(model) = &models.models[0] else {
      panic!("expected a sequence model");
    };
    assert_eq!(
      (
        vec![0.5, 0.25, 0.25],
        vec![vec![0.0, 0.5, 2.0], vec![1.0, 0.0, 1.0], vec![4.0, 1.0, 0.0]],
      ),
      (model.pi.clone(), model.rates.clone())
    );
    Ok(())
  }

  #[test]
  fn test_run_models_carry_the_gamma_rate_categories_of_a_partition() -> Result<(), Report> {
    let output: ModelOutput = json_read_str(indoc! {r#"{
      "alignments": [{ "alignment": 1, "path": "aln.fasta", "sites": 100 }],
      "models": [{
        "kind": "sequence",
        "partition": 1,
        "alignment": 1,
        "sites": 100,
        "site_ranges": ["1-100"],
        "states": ["A", "C"],
        "model_type": "inferred",
        "model_name": "infer",
        "mu": 1.0,
        "pi": [0.5, 0.5],
        "W": [[0.0, 2.0], [2.0, 0.0]],
        "n_states": 2,
        "gamma": { "categories": 2, "shape": 0.5, "rates": [0.2, 1.8] }
      }]
    }"#})?;

    let models = run_models(Some(&output));

    let RunModel::Sequence(model) = &models.models[0] else {
      panic!("expected a sequence model");
    };
    let expected = GammaOutput {
      categories: 2,
      shape: 0.5,
      rates: vec![0.2, 1.8],
    };
    assert_eq!(Some(expected), model.gamma.clone());
    Ok(())
  }

  #[test]
  fn test_run_models_give_the_shared_parameters_to_the_inferred_partitions_only() -> Result<(), Report> {
    let output: ModelOutput = json_read_str(indoc! {r#"{
      "alignments": [{ "alignment": 1, "path": "aln.fasta", "sites": 30 }],
      "models": [
        {
          "kind": "sequence", "partition": 1, "alignment": 1, "sites": 10, "site_ranges": ["1-10"],
          "states": ["A", "C"],
          "model_type": "inferred", "model_name": "infer", "mu": 1.0, "pi": [0.5, 0.5],
          "W": [[0.0, 1.0], [1.0, 0.0]], "n_states": 2
        },
        {
          "kind": "sequence", "partition": 2, "alignment": 1, "sites": 10, "site_ranges": ["11-20"],
          "states": ["A", "C"],
          "model_type": "inferred", "model_name": "infer", "mu": 1.0, "pi": [0.5, 0.5],
          "W": [[0.0, 1.0], [1.0, 0.0]], "n_states": 2
        },
        {
          "kind": "sequence", "partition": 3, "alignment": 1, "sites": 10, "site_ranges": ["21-30"],
          "states": ["A", "C"],
          "model_type": "named", "model_name": "jc69", "mu": 1.0, "pi": [0.5, 0.5],
          "W": [[0.0, 1.0], [1.0, 0.0]], "n_states": 2
        }
      ],
      "shared_params": [{"partitions": [1, 2], "params": ["exchange-rates", "frequencies"]}]
    }"#})?;

    let models = run_models(Some(&output));

    let shared = vec![SharedParam::ExchangeRates, SharedParam::Frequencies];
    let per_model = models
      .models
      .iter()
      .map(|model| match model {
        RunModel::Sequence(model) => (model.share_group, model.shared_params.clone()),
        RunModel::Trait(_) => panic!("expected a sequence model"),
      })
      .collect_vec();
    assert_eq!(
      vec![(Some(1), shared.clone()), (Some(1), shared), (None, vec![])],
      per_model
    );
    Ok(())
  }
}
