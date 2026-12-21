#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::gtr::get_gtr::ModelOutput;
  use crate::gtr::model_document::read_model_document;
  use eyre::Report;
  use helpers::{changed_document, valid_document};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use treetime_utils::assert_error;
  use treetime_utils::io::json::json_read_str;

  #[test]
  fn test_model_document_reads_the_valid_document() -> Result<(), Report> {
    let document = json_read_str(valid_document().to_string())?;

    let models = read_model_document(document, &Alphabet::new(AlphabetName::Nuc)?)?;

    let partition = &models.partitions[0];
    assert_eq!(
      (1, 1, vec!["1-12".to_owned()], 2.0),
      (
        partition.number,
        partition.alignment,
        partition
          .site_ranges
          .iter()
          .map(ToString::to_string)
          .collect::<Vec<_>>(),
        partition.model.mu()
      )
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::no_unit(               "/branch_length_unit",          Value::Null,                          "The model document has no `branch_length_unit`: --model-file needs the unit of branch length in which the rates `mu` apply")]
  #[case::clock_rate_not_positive("/clock/rate",                 json!(0.0),                           "The `clock.rate` of the model document must be finite and positive, got 0")]
  #[case::alignment_numbers(     "/alignments/0/alignment",      json!(2),                             "The `alignments` of the model document must be numbered 1, 2, ... in order: entry 1 has the number 2")]
  #[case::trait_entry(           "/models/0",                    helpers::trait_entry(),               "The model document holds a trait model (attribute 'country'); --model-file reads sequence models")]
  #[case::no_sequence_model(     "/models",                      json!([]),                            "The model document has no sequence model")]
  #[case::partition_numbers(     "/models/0/partition",          json!(2),                             "The partitions of the model document must be numbered 1, 2, ... in document order: entry 1 has the partition number 2")]
  #[case::unlisted_alignment(    "/models/0/alignment",          json!(3),                             "Partition 1 of the model document names alignment 3, which its `alignments` do not list")]
  #[case::sites_of_ranges(       "/models/0/sites",              json!(11),                            "Partition 1 of the model document has `sites` = 11, but its `site_ranges` cover 12 sites")]
  #[case::states_order(          "/models/0/states",             json!(["C", "A", "G", "T"]),          "In partition 1 of the model document: The `states` [C, A, G, T] differ from the states of the nuc alphabet [A, C, G, T], in order")]
  #[case::n_states(              "/models/0/n_states",           json!(5),                             "In partition 1 of the model document: `n_states` is 5, but `states` lists 4 states")]
  #[case::w_not_square(          "/models/0/W",                  json!([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0]]), "In partition 1 of the model document: `W` must be a square matrix, got 4 rows of 3 entries")]
  #[case::w_negative(            "/models/0/W/0/1",              json!(-1.0),                          "In partition 1 of the model document: `W` must hold finite non-negative entries, got W[0][1] = -1")]
  #[case::w_diagonal(            "/models/0/W/2/2",              json!(0.5),                           "In partition 1 of the model document: `W` must have a zero diagonal, got W[2][2] = 0.5")]
  #[case::w_asymmetric(          "/models/0/W/0/1",              json!(1.5),                           "In partition 1 of the model document: `W` must be symmetric, got W[0][1] = 1.5 and W[1][0] = 1.3333333333333333")]
  #[case::w_mean_rate(           "/models/0/W",                  helpers::uniform_w(1.0),              "In partition 1 of the model document: Average substitution rate of the substitution matrix (W) under the equilibrium frequencies (pi) must be 1, got 0.75")]
  #[case::pi_sum(                "/models/0/pi",                 json!([0.25, 0.25, 0.25, 0.2]),       "In partition 1 of the model document: Equilibrium frequencies (pi) must sum to 1, got a sum of 0.95")]
  #[case::mu_negative(           "/models/0/mu",                 json!(-1.0),                          "In partition 1 of the model document: Substitution rate (mu) must be finite and non-negative, got -1")]
  #[trace]
  fn test_model_document_rejects_an_invalid_field(
    #[case] pointer: &str,
    #[case] value: Value,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let document = changed_document(pointer, value)?;

    assert_error!(read_model_document(document, &alphabet), expected);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::gamma_of_a_partition("/models/0/gamma",   json!({ "categories": 4, "shape": 0.5, "rates": [0.03, 0.25, 0.82, 2.9] }), "When parsing JSON: Unexpected: unknown field `gamma` at line 1 column 614 (path: models[0].gamma)")]
  #[case::document_key(        "/rate_variation",   json!("gamma"),                                                            "When parsing JSON: Unexpected: unknown field `rate_variation`, expected one of `branch_length_unit`, `clock`, `alignments`, `models`, `shared_params` at line 1 column 635 (path: rate_variation)")]
  #[case::alignment_key(       "/alignments/0/md5", json!("0"),                                                                "When parsing JSON: Unexpected: unknown field `md5`, expected one of `alignment`, `path`, `sites`, `indel_rate` at line 1 column 146 (path: alignments[0].md5)")]
  #[case::clock_key(           "/clock/rate_std",   json!(0.0001),                                                             "When parsing JSON: Unexpected: unknown field `rate_std`, expected `rate` or `relaxed` at line 1 column 86 (path: clock.rate_std)")]
  #[case::trait_model_key(     "/models",           json!([helpers::with_key(helpers::trait_entry(), "gamma", json!(4))]),   "When parsing JSON: Unexpected: unknown field `gamma` at line 1 column 323 (path: models[0].gamma)")]
  #[case::share_group_key(     "/shared_params",    json!([{ "partitions": [1, 2], "params": ["frequencies"], "mu": 1.0 }]), "When parsing JSON: Unexpected: unknown field `mu`, expected `partitions` or `params` at line 1 column 678 (path: shared_params[0].mu)")]
  #[trace]
  fn test_model_document_rejects_an_unknown_key(
    #[case] pointer: &str,
    #[case] value: Value,
    #[case] expected: &str,
  ) {
    let mut document = valid_document();
    let (parent, key) = pointer.rsplit_once('/').unwrap();
    document.pointer_mut(parent).unwrap().as_object_mut().unwrap().insert(key.to_owned(), value);

    assert_error!(json_read_str::<ModelOutput>(document.to_string()), expected);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::misspelled_key(("rate", json!(2.0)), "When parsing JSON: Unexpected: unknown field `rate` at line 1 column 605 (path: models[0].rate)")]
  #[case::invalid_value( ("mu",   json!("2")), "When parsing JSON: Unexpected: unexpected string, expected f64 at line 1 column 610 (path: models[0].mu)")]
  #[trace]
  fn test_model_document_tells_a_misspelled_key_from_an_invalid_value(
    #[case] (key, value): (&str, Value),
    #[case] expected: &str,
  ) {
    let mut document = valid_document();
    let partition = document.pointer_mut("/models/0").unwrap().as_object_mut().unwrap();
    partition.remove("mu");
    partition.insert(key.to_owned(), value);

    assert_error!(json_read_str::<ModelOutput>(document.to_string()), expected);
  }

  mod helpers {
    use crate::gtr::get_gtr::ModelOutput;
    use eyre::{Report, eyre};
    use serde_json::{Value, json};
    use treetime_utils::io::json::json_read_str;

    const JC69_EXCHANGE_RATE: f64 = 4.0 / 3.0;

    pub(super) fn valid_document() -> Value {
      json!({
        "branch_length_unit": "substitutions-per-site",
        "clock": { "rate": 0.002, "relaxed": false },
        "alignments": [{ "alignment": 1, "path": "aln.fasta", "sites": 12 }],
        "models": [{
          "kind": "sequence",
          "partition": 1,
          "alignment": 1,
          "sites": 12,
          "site_ranges": ["1-12"],
          "states": ["A", "C", "G", "T"],
          "model_type": "named",
          "model_name": "jc69",
          "mu": 2.0,
          "pi": [0.25, 0.25, 0.25, 0.25],
          "W": uniform_w(JC69_EXCHANGE_RATE),
          "n_states": 4,
        }],
        "shared_params": [],
      })
    }

    pub(super) fn changed_document(pointer: &str, value: Value) -> Result<ModelOutput, Report> {
      let mut document = valid_document();
      let field = document
        .pointer_mut(pointer)
        .ok_or_else(|| eyre!("The valid document has no field at {pointer}"))?;
      *field = value;
      json_read_str(document.to_string())
    }

    pub(super) fn uniform_w(rate: f64) -> Value {
      json!(
        (0..4)
          .map(|i| (0..4).map(|j| if i == j { 0.0 } else { rate }).collect::<Vec<_>>())
          .collect::<Vec<_>>()
      )
    }

    pub(super) fn with_key(mut object: Value, key: &str, value: Value) -> Value {
      object.as_object_mut().unwrap().insert(key.to_owned(), value);
      object
    }

    pub(super) fn trait_entry() -> Value {
      json!({
        "kind": "trait",
        "attribute": "country",
        "states": ["A", "B"],
        "model_type": "inferred",
        "model_name": "infer",
        "mu": 1.0,
        "pi": [0.5, 0.5],
        "W": [[0.0, 2.0], [2.0, 0.0]],
        "n_states": 2,
      })
    }
  }
}
