#[cfg(test)]
mod tests {
  use crate::commands::shared::model::{GtrModelNameCli, ModelArgs, resolve_model};
  use crate::commands::shared::partition_rules::PartitionRule;
  use crate::yaml::yaml_read_str;
  use helpers::alignment;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime::gtr::get_gtr::GtrModel;
  use treetime::partition::resolve_error::{ResolveError, ResolveErrorKind};

  #[rustfmt::skip]
  #[rstest]
  #[case::params_only(        "{model_params: [kappa=8]}",              Some((GtrModelNameCli::HKY85, &["kappa=8"][..])))]
  #[case::model_only(         "{model: hky85}",                         Some((GtrModelNameCli::HKY85, &[][..])))]
  #[case::model_and_params(   "{model: jc69, model_params: [mu=2]}",    Some((GtrModelNameCli::JC69,  &["mu=2"][..])))]
  #[case::no_model_keys(      "{cds: each}",                            None)]
  #[trace]
  fn test_partition_rule_model_inherits_the_run_model(
    #[case] rule: &str,
    #[case] expected: Option<(GtrModelNameCli, &[&str])>,
  ) {
    let run = ModelArgs { model: Some(GtrModelNameCli::HKY85), model_params: vec!["kappa=4".to_owned()] };
    let rule: PartitionRule = yaml_read_str(rule).unwrap();
    let expected: Option<GtrModel> = expected.map(|(model, params)| {
      resolve_model(Some(model), &params.iter().map(|param| (*param).to_owned()).collect::<Vec<_>>()).unwrap()
    });
    let actual = rule.rule_spec(&alignment(), 1, &run).unwrap().model;
    assert_eq!(
      expected, actual,
      "model inheritance: the rule's model_params replace the run's; a rule model takes no run params; no model keys keep the run model"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::params_of_infer(     "{model_params: [kappa=8]}",              ResolveErrorKind::RuleModel, "alignment 1 ('sc2'), partition rule 2: model_params needs a named model: infer fits the model from the data and takes no parameters, but got 'kappa=8'")]
  #[case::noncoding_with_cds(  "{noncoding: true, cds: [S]}",            ResolveErrorKind::RuleForm,  "alignment 1 ('sc2'), partition rule 2: `noncoding: true` selects the sites outside every CDS, so it cannot go together with `cds`, `peptides` or `codon_positions`")]
  #[case::peptides_without_cds("{peptides: each}",                       ResolveErrorKind::RuleForm,  "alignment 1 ('sc2'), partition rule 2: `peptides` splits the CDSs of `cds`, so the rule needs `cds`")]
  #[trace]
  fn test_partition_rule_rejects_a_rule(#[case] rule: &str, #[case] kind: ResolveErrorKind, #[case] message: &str) {
    let run = ModelArgs { model: None, model_params: vec![] };
    let rule: PartitionRule = yaml_read_str(rule).unwrap();
    let expected = ResolveError::of_rule(kind, 1, 2, message.to_owned());
    assert_eq!(
      Err(expected),
      rule.rule_spec(&alignment(), 2, &run),
      "rule forms, and the model checks of --model-params on a rule"
    );
  }

  mod helpers {
    use treetime::partition::resolve::AlignmentLabel;

    pub(super) fn alignment() -> AlignmentLabel {
      AlignmentLabel {
        number: 1,
        name: Some("sc2".to_owned()),
      }
    }
  }
}
