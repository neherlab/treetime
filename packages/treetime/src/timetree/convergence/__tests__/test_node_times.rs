#[cfg(test)]
mod tests {
  use crate::test_utils::{empty_time_inference, find_node_key_by_name};
  use crate::timetree::convergence::node_times::{NodeTimeChange, capture_node_times, measure_node_time_change};
  use eyre::Report;
  use treetime_graph::keymap;

  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_utils::pretty_assert_ulps_eq;

  #[test]
  fn test_capture_node_times_maps_absent_and_non_finite_times_to_no_date() -> Result<(), Report> {
    let NwkParse { names, graph, .. } = nwk_read(b"((A:1.0,B:1.0)I:1.0,C:1.0)root;".as_slice())?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("fixture node must exist");
    let mut inference = empty_time_inference(&graph);
    for (name, time) in [
      ("A", Some(2010.0)),
      ("B", Some(f64::NAN)),
      ("C", Some(f64::INFINITY)),
      ("I", None),
      ("root", Some(2000.0)),
    ] {
      inference
        .posterior
        .get_mut(key(name))
        .expect("every fixture node has a posterior")
        .time = time;
    }

    let actual = capture_node_times(&graph, &inference);

    let expected = keymap! {
      key("A") => Some(2010.0),
      key("B") => None,
      key("C") => None,
      key("I") => None,
      key("root") => Some(2000.0),
    };
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_measure_node_time_change_compares_nodes_present_in_both_snapshots() -> Result<(), Report> {
    let NwkParse { names, graph, .. } = nwk_read(b"((A:1.0,B:1.0)I:1.0,C:1.0)root;".as_slice())?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("fixture node must exist");
    let previous = keymap! {
      key("A") => Some(2010.0),
      key("B") => Some(2000.0),
      key("I") => Some(1990.0),
      key("root") => None,
    };
    let current = keymap! {
      key("A") => Some(2012.0),
      key("B") => Some(1996.0),
      key("C") => Some(2020.0),
      key("root") => None,
    };

    let NodeTimeChange { max, rms, .. } = measure_node_time_change(&previous, &current);

    assert_eq!(Some(4.0), max);
    pretty_assert_ulps_eq!(10.0_f64.sqrt(), rms.expect("rms over the shared nodes"), max_ulps = 4);
    Ok(())
  }

  #[test]
  fn test_measure_node_time_change_is_empty_without_common_nodes() -> Result<(), Report> {
    let NwkParse { names, graph, .. } = nwk_read(b"(A:1.0,B:1.0)root;".as_slice())?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("fixture node must exist");
    let previous = keymap! { key("A") => Some(2010.0) };
    let current = keymap! { key("B") => Some(2012.0) };

    let actual = measure_node_time_change(&previous, &current);

    assert_eq!(NodeTimeChange::default(), actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::loses_date( (Some(1995.0), None        ))]
  #[case::gains_date( (None,         Some(1995.0)))]
  #[trace]
  fn test_measure_node_time_change_counts_a_node_that_gains_or_loses_its_date_apart_from_the_time_changes(
    #[case] (previous_a, current_a): (Option<f64>, Option<f64>),
  ) -> Result<(), Report> {
    let NwkParse { names, graph, .. } = nwk_read(b"(A:1.0,B:1.0)root;".as_slice())?;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("fixture node must exist");
    let previous = keymap! { key("A") => previous_a, key("root") => Some(1990.0) };
    let current = keymap! { key("A") => current_a, key("root") => Some(1990.5) };

    let actual = measure_node_time_change(&previous, &current);

    let expected = NodeTimeChange {
      max: Some(0.5),
      rms: Some(0.5),
      date_presence_changes: 1,
    };
    assert_eq!(expected, actual);
    Ok(())
  }
}
