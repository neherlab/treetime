#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::gtr::gamma::GammaRates;
  use crate::gtr::gtr::GTR;
  use crate::gtr::model_document::read_model_document;
  use crate::test_utils::{arb_gtr_aa, arb_gtr_nuc};
  use helpers::{document_text, model_bits};
  use proptest::prelude::{ProptestConfig, Strategy, prop_assert_eq, prop_oneof, proptest};
  use treetime_utils::io::json::json_read_str;

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[test]
    fn test_prop_model_document_roundtrip(
      (alphabet, gtr) in generators::gen_alphabet_and_gtr(),
      gamma in generators::gen_gamma(),
    ) {
      let alphabet = Alphabet::new(alphabet).expect("a known alphabet");
      let expected = model_bits(&gtr, &gamma);
      let text = document_text(&alphabet, &gtr, &gamma).expect("the document writes as JSON");

      let document = json_read_str(&text).expect("the document reads back as JSON");
      let models = read_model_document(document, &alphabet).expect("the written document is valid");

      let model = &models.partitions[0].model;
      prop_assert_eq!(expected, model_bits(model.gtr(), model.gamma()));
    }
  }

  mod generators {
    use super::{AlphabetName, GTR, GammaRates, Strategy, arb_gtr_aa, arb_gtr_nuc, prop_oneof};
    use proptest::prelude::Just;

    pub(super) fn gen_alphabet_and_gtr() -> impl Strategy<Value = (AlphabetName, GTR)> {
      prop_oneof![
        arb_gtr_nuc().prop_map(|gtr| (AlphabetName::Nuc, gtr)),
        arb_gtr_aa().prop_map(|gtr| (AlphabetName::AaNoStop, gtr)),
      ]
    }

    pub(super) fn gen_gamma() -> impl Strategy<Value = GammaRates> {
      prop_oneof![
        Just(GammaRates::default()),
        (2..9_usize, -1.6_f64..2.0).prop_map(|(categories, log_shape)| {
          GammaRates::new(categories, 10.0_f64.powf(log_shape)).expect("the shape lies in the accepted range")
        }),
      ]
    }
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::gtr::gamma::GammaRates;
    use crate::gtr::get_gtr::{
      AlignmentModel, BranchLengthUnit, GammaOutput, GtrModelName, GtrOutput, ModelEntry, ModelOutput, SequenceModel,
      model_states,
    };
    use crate::gtr::gtr::GTR;
    use eyre::Report;
    use itertools::Itertools;
    use std::path::PathBuf;
    use treetime_utils::io::json::{JsonPretty, json_write_str};

    const SITES: usize = 30;

    const TIMES: [f64; 3] = [0.001, 0.1, 2.0];

    #[derive(Debug, PartialEq, Eq)]
    pub(super) struct ModelBits {
      mu: u64,
      w: Vec<u64>,
      pi: Vec<u64>,
      gamma_rates: Vec<u64>,
      exp_qt: Vec<Vec<u64>>,
    }

    pub(super) fn model_bits(gtr: &GTR, gamma: &GammaRates) -> ModelBits {
      let bits = |values: &mut dyn Iterator<Item = &f64>| values.map(|value| value.to_bits()).collect_vec();
      ModelBits {
        mu: gtr.mu().to_bits(),
        w: bits(&mut gtr.W().iter()),
        pi: bits(&mut gtr.pi().iter()),
        gamma_rates: bits(&mut gamma.rates().iter()),
        exp_qt: TIMES.iter().map(|&t| bits(&mut gtr.expQt(t).iter())).collect(),
      }
    }

    pub(super) fn document_text(alphabet: &Alphabet, gtr: &GTR, gamma: &GammaRates) -> Result<String, Report> {
      let document = ModelOutput {
        branch_length_unit: Some(BranchLengthUnit::SubstitutionsPerSite),
        clock: None,
        alignments: vec![AlignmentModel {
          alignment: 1,
          path: PathBuf::from("aln.fasta"),
          sites: SITES,
          indel_rate: None,
        }],
        models: vec![ModelEntry::Sequence(SequenceModel {
          partition: 1,
          name: None,
          alignment: 1,
          sites: SITES,
          site_ranges: vec![format!("1-{SITES}").parse()?],
          states: model_states(alphabet, gtr)?,
          model: GtrOutput::builder().gtr(gtr).model_name(GtrModelName::Infer).build(),
          gamma: GammaOutput::new(gamma),
        })],
        shared_params: Some(vec![]),
      };
      json_write_str(&document, JsonPretty(true))
    }
  }
}
