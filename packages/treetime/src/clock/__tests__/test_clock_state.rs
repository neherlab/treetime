#[cfg(test)]
mod tests {
  use crate::clock::clock_state::{ClockInputs, ClockNodeInput};
  use crate::test_utils::find_node_key_by_name;
  use eyre::Report;
  use treetime_graph::keymap;

  use pretty_assertions::assert_eq;

  use treetime_io::nwk::nwk_read;

  #[test]
  fn test_clock_inputs_from_times_sources_times_and_defaults_the_rest() -> Result<(), Report> {
    let parsed = nwk_read(b"(A:0.1,B:0.2)root;".as_slice())?;
    let names = parsed.names.clone();
    let graph = parsed.graph;
    let key = |name: &str| find_node_key_by_name(&graph, &names, name).unwrap();
    let (a, b, root) = (key("A"), key("B"), key("root"));

    let times = keymap! {
      a => Some(2000.0),
      b => None,
    };

    let inputs = ClockInputs::from_times(&graph, &times);

    let node = |time| ClockNodeInput {
      time,
      bad_branch: false,
    };
    let expected_nodes = keymap! {
      a    => node(Some(2000.0)),
      b    => node(None),
      root => node(None),
    };
    assert_eq!(expected_nodes, inputs.nodes);

    Ok(())
  }
}
