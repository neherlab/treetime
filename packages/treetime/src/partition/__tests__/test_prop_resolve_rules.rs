#[cfg(test)]
mod tests {
  use crate::partition::resolve::RuleResolution;
  use crate::partition::resolve_error::ResolveError;
  use crate::partition::rules::{Axis, RuleSelection, RuleSpec};
  use generators::{config, gen_rules, gen_shuffled_rules};
  use helpers::{LENGTH, list_of_site_owners, resolve, shape};
  use proptest::prelude::*;

  proptest! {
    #![proptest_config(config())]

    #[test]
    fn test_prop_resolve_rules_put_each_site_in_one_partition_or_fail(rules in gen_rules()) {
      match resolve(&rules) {
        Ok(RuleResolution { partitions, .. }) => {
          let mut columns = partitions.iter().flat_map(|partition| partition.layout.columns.clone()).collect::<Vec<_>>();
          columns.sort_unstable();
          prop_assert_eq!((0..LENGTH).collect::<Vec<_>>(), columns);
        },
        Err(report) => prop_assert!(report.downcast_ref::<ResolveError>().is_some(), "not a resolver error: {report}"),
      }
    }

    #[test]
    fn test_prop_resolve_rules_rule_order_preserves_partitions((rules, shuffled) in gen_shuffled_rules()) {
      let original = resolve(&rules).map(|resolution| shape(&resolution));
      let permuted = resolve(&shuffled).map(|resolution| shape(&resolution));
      match (original, permuted) {
        (Ok(original), Ok(permuted)) => prop_assert_eq!(original, permuted),
        (Err(_), Err(_)) => {},
        (original, permuted) => prop_assert!(false, "one order fails: {original:?} and {permuted:?}"),
      }
    }

    #[test]
    fn test_prop_resolve_rules_each_matches_lists_of_site_owners(rules in gen_rules()) {
      let listed = rules
        .iter()
        .map(|rule| match &rule.selection {
          RuleSelection::Coding { cds: Axis::Each, peptides, codon_positions, sites } => RuleSpec {
            selection: RuleSelection::Coding {
              cds: list_of_site_owners(),
              peptides: peptides.clone(),
              codon_positions: codon_positions.clone(),
              sites: sites.clone(),
            },
            ..rule.clone()
          },
          RuleSelection::Coding { .. } | RuleSelection::Noncoding { .. } | RuleSelection::Sites(_) | RuleSelection::Fallback => rule.clone(),
        })
        .collect::<Vec<_>>();
      let each = resolve(&rules).map(|resolution| shape(&resolution));
      let lists = resolve(&listed).map(|resolution| shape(&resolution));
      match (each, lists) {
        (Ok(each), Ok(lists)) => prop_assert_eq!(each, lists),
        (Err(_), Err(_)) => {},
        (each, lists) => prop_assert!(false, "only one form fails: {each:?} and {lists:?}"),
      }
    }
  }

  mod generators {
    use super::helpers::LENGTH;
    use crate::partition::rules::{Axis, CodonPosition, RuleSelection, RuleSpec};
    use crate::partition::sites::SiteRange;
    use proptest::collection::vec;
    use proptest::prelude::*;
    use proptest::sample::subsequence;
    use proptest::test_runner::{Config, RngSeed};
    use std::fmt::Debug;

    pub(crate) fn config() -> Config {
      Config {
        cases: 100,
        rng_seed: RngSeed::Fixed(20_261_209),
        failure_persistence: None,
        ..Config::default()
      }
    }

    pub(crate) fn gen_rules() -> impl Strategy<Value = Vec<RuleSpec>> {
      vec(gen_rule(), 1..=4)
    }

    pub(crate) fn gen_shuffled_rules() -> impl Strategy<Value = (Vec<RuleSpec>, Vec<RuleSpec>)> {
      gen_rules().prop_flat_map(|rules| (Just(rules.clone()), Just(rules).prop_shuffle()))
    }

    fn gen_rule() -> impl Strategy<Value = RuleSpec> {
      let selection = prop_oneof![
        6 => gen_coding(),
        1 => gen_sites().prop_map(|sites| RuleSelection::Noncoding { sites }),
        1 => gen_sites().prop_filter_map("a site rule needs sites", |sites| sites.map(RuleSelection::Sites)),
        1 => Just(RuleSelection::Fallback),
      ];
      let name = prop_oneof![3 => Just(None), 1 => Just(Some("x")), 1 => Just(Some("y"))];
      (selection, name).prop_map(|(selection, name)| RuleSpec {
        name: name.map(|name| name.to_owned().try_into().unwrap()),
        selection,
        model: None,
        gamma_categories: None,
      })
    }

    fn gen_coding() -> impl Strategy<Value = RuleSelection> {
      let cds = gen_axis(vec!["A", "B", "C", "D"].into_iter().map(str::to_owned).collect());
      let peptides = prop::option::weighted(0.3, gen_axis(vec!["p1".to_owned(), "p2".to_owned()]));
      let codon_positions = gen_axis(CodonPosition::ALL.to_vec());
      (cds, peptides, codon_positions, prop::option::weighted(0.2, gen_range()))
        .prop_filter("at most one rest axis", |(cds, peptides, codon_positions, _)| {
          [
            cds.is_rest(),
            peptides.as_ref().is_some_and(Axis::is_rest),
            codon_positions.is_rest(),
          ]
          .into_iter()
          .filter(|rest| *rest)
          .count()
            <= 1
        })
        .prop_map(|(cds, peptides, codon_positions, range)| RuleSelection::Coding {
          cds,
          peptides,
          codon_positions,
          sites: range.map(|range| vec![range]),
        })
    }

    fn gen_axis<T: Clone + Debug + 'static>(values: Vec<T>) -> impl Strategy<Value = Axis<T>> {
      let count = values.len();
      let blocks = (subsequence(values, 1..=count), vec(0..2_usize, count)).prop_map(|(chosen, groups)| {
        let blocks = (0..2)
          .map(|group| {
            chosen
              .iter()
              .zip(&groups)
              .filter(|(_, own)| **own == group)
              .map(|(value, _)| value.clone())
              .collect::<Vec<_>>()
          })
          .filter(|block| !block.is_empty())
          .collect::<Vec<_>>();
        Axis::Blocks(blocks)
      });
      prop_oneof![
        Just(Axis::All),
        Just(Axis::Each),
        Just(Axis::Rest),
        Just(Axis::EachRest),
        blocks,
      ]
    }

    fn gen_sites() -> impl Strategy<Value = Option<Vec<SiteRange>>> {
      prop::option::weighted(0.6, gen_range().prop_map(|range| vec![range]))
    }

    fn gen_range() -> impl Strategy<Value = SiteRange> {
      (1..=LENGTH, 1..=LENGTH).prop_map(|(a, b)| format!("{}-{}", a.min(b), a.max(b)).parse().unwrap())
    }
  }

  mod helpers {
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::resolve::{AlignmentLabel, AlignmentRules, RuleResolution, RunDefaults, resolve_rules};
    use crate::partition::rules::{Axis, CodonPosition, RuleSpec};
    use crate::test_utils::{RULES_GFF3, gff3_coding_view};
    use eyre::Report;
    use std::collections::BTreeSet;
    use std::num::NonZeroUsize;

    pub(crate) const LENGTH: usize = 40;

    pub(crate) fn resolve(rules: &[RuleSpec]) -> Result<RuleResolution, Report> {
      let alignment = AlignmentLabel { number: 1, name: None };
      let view = gff3_coding_view(RULES_GFF3, LENGTH, &alignment);
      let run = RunDefaults {
        model: GtrModel::Infer,
        gamma_categories: NonZeroUsize::MIN,
        alphabet: None,
      };
      resolve_rules(
        &[AlignmentRules {
          alignment,
          length: LENGTH,
          coding: Some(&view),
          rules: Some(rules),
        }],
        &run,
      )
    }

    pub(crate) type Shape = Vec<(Option<String>, Vec<usize>, Option<BTreeSet<CodonPosition>>)>;

    pub(crate) fn shape(resolution: &RuleResolution) -> Shape {
      resolution
        .partitions
        .iter()
        .map(|partition| {
          let layout = &partition.layout;
          (
            layout.name.clone(),
            layout.columns.clone(),
            layout.origin.codon_positions.clone(),
          )
        })
        .collect()
    }

    pub(crate) fn list_of_site_owners() -> Axis<String> {
      Axis::Blocks(vec![vec!["A".to_owned()], vec!["C".to_owned()], vec!["D".to_owned()]])
    }
  }
}
