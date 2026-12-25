#[cfg(test)]
mod tests {
  use crate::clock::date_constraints::DateConstraints;
  use crate::test_utils::{empty_time_inference, find_node_key_by_name};
  use crate::timetree::inference::result::{NodePosterior, given_times};
  use eyre::Report;
  use treetime_graph::keymap;

  use ndarray::array;
  use pretty_assertions::assert_eq;

  use std::sync::Arc;
  use treetime_distribution::Distribution;
  use treetime_io::nwk::nwk_read;
  use treetime_utils::assert_error;

  #[test]
  fn test_time_inference_given_times_names_node_with_nan_date_constraint() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:1.0,B:1.0)I:1.0)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let key = find_node_key_by_name(&graph, &names, "I").expect("internal node I not found");
    let mut constraints = DateConstraints::default();
    constraints
      .by_node
      .insert(key, Some(Arc::new(helpers::nan_distribution()?)));

    let expected = format!(
      "When finding the most likely time of node {key}: \
       Cannot find the most likely time of a distribution function: its values contain NaN"
    );
    assert_error!(given_times(&graph, &constraints), expected);
    Ok(())
  }

  #[test]
  fn test_time_inference_node_times_reads_the_committed_time_of_every_node() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"((A:1.0,B:1.0)I:1.0)root;".as_slice())?;
    let names = nwk_parsed.names.clone();
    let graph = nwk_parsed.graph;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).expect("fixture node must exist");
    let mut inference = empty_time_inference(&graph);
    for (name, time) in [
      ("A", Some(2010.0)),
      ("B", Some(2011.0)),
      ("I", Some(2005.0)),
      ("root", None),
    ] {
      inference.posterior.insert(
        key(name),
        NodePosterior {
          likely_time: Some(1900.0),
          time,
          ..NodePosterior::default()
        },
      );
    }

    let expected = keymap! {
      key("A") => Some(2010.0),
      key("B") => Some(2011.0),
      key("I") => Some(2005.0),
      key("root") => None,
    };
    assert_eq!(expected, inference.node_times());
    Ok(())
  }

  mod helpers {
    use super::{Distribution, Report, array};

    pub(super) fn nan_distribution() -> Result<Distribution, Report> {
      Distribution::function(array![0.0, 1.0, 2.0], array![1.0, f64::NAN, 2.0])
    }
  }
}
