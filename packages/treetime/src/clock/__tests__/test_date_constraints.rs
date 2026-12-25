#[cfg(test)]
mod tests {
  use crate::clock::date_constraints::load_date_constraints;
  use crate::progress::NoopProgress;
  use crate::test_utils::dates_by_node;
  use eyre::Report;
  use helpers::{exact, range};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use treetime_distribution::Distribution;
  use treetime_graph::graph::Graph;
  use treetime_graph::keymap;
  use treetime_io::dates_csv::DateConstraint;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::exact_leaves(
    "(A:0.1,B:0.2,C:0.15)root:0.0;",
    vec![("A", exact(2020.0)), ("B", exact(2020.5)), ("C", exact(2020.75))],
    vec![("A", Distribution::point(2020.0, 0.0)), ("B", Distribution::point(2020.5, 0.0)), ("C", Distribution::point(2020.75, 0.0))],
  )]
  #[case::undated_leaf(
    "(A:0.1,B:0.2,C:0.15,D:0.18)root:0.0;",
    vec![("A", exact(2020.0)), ("B", exact(2020.5)), ("C", exact(2020.75))],
    vec![("A", Distribution::point(2020.0, 0.0)), ("B", Distribution::point(2020.5, 0.0)), ("C", Distribution::point(2020.75, 0.0))],
  )]
  #[case::leaf_range(
    "(A:0.1,B:0.2,C:0.15)root:0.0;",
    vec![("A", range(2020.0, 2020.25)), ("B", exact(2020.5)), ("C", exact(2020.75))],
    vec![("A", Distribution::range((2020.0, 2020.25), 0.0)), ("B", Distribution::point(2020.5, 0.0)), ("C", Distribution::point(2020.75, 0.0))],
  )]
  #[case::internal_node(
    "((A:0.1,B:0.2)AB:0.1,C:0.15)root:0.0;",
    vec![("A", exact(2020.0)), ("B", exact(2020.5)), ("C", exact(2020.75)), ("AB", range(2019.0, 2019.75))],
    vec![("A", Distribution::point(2020.0, 0.0)), ("AB", Distribution::range((2019.0, 2019.75), 0.0)), ("B", Distribution::point(2020.5, 0.0)), ("C", Distribution::point(2020.75, 0.0))],
  )]
  #[trace]
  fn test_load_date_constraints_maps_dates_to_distributions(
    #[case] newick: &str,
    #[case] dates: Vec<(&str, DateConstraint)>,
    #[case] expected: Vec<(&str, Distribution)>,
  ) -> Result<(), Report> {
    let NwkParse { names, graph, .. } = nwk_read(newick.as_bytes())?;
    let dates = dates.into_iter().map(|(name, date)| (name.to_owned(), Some(date)));

    let constraints = load_date_constraints(&dates_by_node(dates, &graph, &names), &graph, &NoopProgress)?;

    let actual: BTreeMap<String, Distribution> = graph
      .get_nodes()
      .filter_map(|node| {
        let dist = constraints.by_node[&node.key()].as_deref()?.clone();
        Some((names[node.key()].to_owned(), dist))
      })
      .collect();
    let expected: BTreeMap<String, Distribution> =
      expected.into_iter().map(|(name, dist)| (name.to_owned(), dist)).collect();
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_load_date_constraints_counts_a_leaf_with_two_parents_once() -> Result<(), Report> {
    let mut graph = Graph::new();
    let root = graph.add_node();
    let internal = graph.add_node();
    let shared = graph.add_node();
    let leaf = graph.add_node();
    graph.add_edge(root, internal)?;
    graph.add_edge(root, shared)?;
    graph.add_edge(internal, shared)?;
    graph.add_edge(internal, leaf)?;
    graph.build()?;
    let dates = keymap! {
      shared => DateConstraint::exact(2020.0),
      leaf => DateConstraint::exact(2021.0),
    };

    let result = load_date_constraints(&dates, &graph, &NoopProgress);

    assert_error!(
      result,
      "Insufficient dated leaves: found 2 out of 2 (100.0% coverage, minimum 3 required). Need 1 more dated leaves."
    );
    Ok(())
  }

  mod helpers {
    use treetime_io::dates_csv::{DateConstraint, DateRange, DateValue};

    pub(super) fn exact(value: f64) -> DateConstraint {
      DateConstraint::exact(value)
    }

    pub(super) fn range(start: f64, end: f64) -> DateConstraint {
      DateConstraint {
        raw: format!("{start}/{end}"),
        value: DateValue::Range(DateRange { start, end }),
      }
    }
  }
}
