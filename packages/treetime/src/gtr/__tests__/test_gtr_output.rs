#[cfg(test)]
mod tests {
  use crate::gtr::gamma::GammaRates;
  use crate::gtr::get_gtr::{
    AlignmentModel, BranchLengthUnit, ClockOutput, GammaOutput, GtrModelName, GtrOutput, JC69Params, ModelEntry,
    ModelOutput, SequenceModel, ShareGroupOutput, TraitModel, jc69,
  };
  use crate::gtr::shared_params::SharedParam;
  use eyre::Report;
  use pretty_assertions::assert_eq;
  use std::path::PathBuf;
  use treetime_utils::io::json::{JsonPretty, json_read_str, json_value_read_str, json_write_str};
  use treetime_utils::vec_of_owned;

  #[test]
  fn test_gtr_output_writes_the_model_fields() -> Result<(), Report> {
    let gtr = jc69(JC69Params::default())?;
    let output = GtrOutput::builder().gtr(&gtr).model_name(GtrModelName::JC69).build();
    let parsed = json_value_read_str(&json_write_str(&output, JsonPretty(false))?)?;

    let fields = parsed
      .as_object()
      .expect("GTR JSON is an object")
      .keys()
      .cloned()
      .collect::<Vec<_>>();
    assert_eq!(vec!["model_type", "model_name", "mu", "pi", "W", "n_states"], fields);
    assert_eq!(4, parsed["n_states"]);
    assert_eq!("jc69", parsed["model_name"]);
    assert_eq!("named", parsed["model_type"]);
    Ok(())
  }

  #[test]
  fn test_model_output_round_trips_sequence_and_trait_entries() -> Result<(), Report> {
    let gtr = jc69(JC69Params::default())?;
    let model = GtrOutput::builder().gtr(&gtr).model_name(GtrModelName::Infer).build();
    let original = ModelOutput {
      branch_length_unit: Some(BranchLengthUnit::SubstitutionsPerSite),
      clock: Some(ClockOutput {
        rate: 0.003,
        relaxed: false,
      }),
      alignments: vec![AlignmentModel {
        alignment: 1,
        path: PathBuf::from("na/aligned.fasta"),
        sites: 1410,
        indel_rate: Some(0.5),
      }],
      models: vec![
        ModelEntry::Sequence(SequenceModel {
          partition: 2,
          name: Some("cp3".to_owned()),
          alignment: 1,
          sites: 470,
          site_ranges: vec!["3-1410\\3".parse()?],
          states: vec_of_owned!["A", "C", "G", "T"],
          model: model.clone(),
          gamma: GammaOutput::new(&GammaRates::new(4, 0.5)?),
        }),
        ModelEntry::Trait(TraitModel {
          attribute: "region".to_owned(),
          states: vec_of_owned!["asia", "europe"],
          model,
        }),
      ],
      shared_params: Some(vec![ShareGroupOutput {
        partitions: vec![1, 2],
        params: vec![SharedParam::Frequencies, SharedParam::GammaShape],
      }]),
    };

    let json = json_write_str(&original, JsonPretty(true))?;
    let restored: ModelOutput = json_read_str(&json)?;

    assert_eq!(json, json_write_str(&restored, JsonPretty(true))?);
    Ok(())
  }
}
