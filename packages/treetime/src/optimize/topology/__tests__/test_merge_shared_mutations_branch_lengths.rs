#[cfg(test)]
mod tests {
  use crate::optimize::topology::__tests__::test_merge_shared_mutations::tests::helpers;
  use crate::optimize::topology::__tests__::test_merge_shared_mutations::tests::helpers::{
    input_name, make_partition, sub,
  };
  use crate::optimize::topology::merge_shared_mutations::merge_shared_mutation_branches;
  use crate::seq::mutation::Sub;
  use crate::test_utils::sparse_topology_partitions;
  use crate::test_utils::{deletion, find_edge_key};
  use eyre::Report;
  use rstest::rstest;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;
  use treetime_utils::pretty_assert_relative_eq;

  #[test]
  fn test_merge_branch_length_adjustment() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.1,B:0.2,C:0.3)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let shared = vec![sub(b'A', 0, b'T'), sub(b'G', 5, b'C')];
    let partition = make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "A", shared.clone()),
        ("root", "B", shared),
        ("root", "C", vec![sub(b'T', 10, b'A')]),
      ],
    )?;
    let mut partitions = sparse_topology_partitions(vec![partition]);

    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    let d = -0.75 * f64::ln(1.0 - 4.0 * 0.02 / 3.0);
    for edge in graph.get_edges() {
      let target = graph.get_node(edge.target()).unwrap();
      let target_name = input_name(&names, target.key());
      let bl = branch_lengths[&edge.key()];

      match target_name {
        None => pretty_assert_relative_eq!(bl.unwrap(), d, epsilon = 1e-15),
        Some("A") => pretty_assert_relative_eq!(bl.unwrap(), 0.0, epsilon = 1e-15),
        Some("B") => pretty_assert_relative_eq!(bl.unwrap(), 0.0, epsilon = 1e-15),
        Some("C") => pretty_assert_relative_eq!(bl.unwrap(), 0.3, epsilon = 1e-6),
        _ => {},
      }
    }

    Ok(())
  }

  #[test]
  fn test_merge_child_bl_zero_when_all_shared() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.05,B:0.2,C:0.3)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let shared: Vec<Sub> = (0..10).map(|i| sub(b'A', i, b'T')).collect();
    let partition = make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "A", shared.clone()),
        ("root", "B", shared),
        ("root", "C", vec![sub(b'T', 50, b'A')]),
      ],
    )?;
    let mut partitions = sparse_topology_partitions(vec![partition]);

    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    for edge in graph.get_edges() {
      let target = graph.get_node(edge.target()).unwrap();
      let target_name = input_name(&names, target.key());
      let bl = branch_lengths[&edge.key()];

      if target_name == Some("A") {
        pretty_assert_relative_eq!(bl.unwrap(), 0.0, epsilon = 1e-15);
      }
    }

    Ok(())
  }

  #[test]
  fn test_merge_branch_length_jc_correction_differs_from_raw() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.5,B:0.5,C:0.5)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let shared: Vec<Sub> = (0..10).map(|i| sub(b'A', i, b'T')).collect();
    let partition = make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "A", shared.clone()),
        ("root", "B", shared),
        ("root", "C", vec![sub(b'T', 50, b'A')]),
      ],
    )?;
    let mut partitions = sparse_topology_partitions(vec![partition]);

    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    let p = 0.10;
    let d = -0.75 * f64::ln(1.0 - 4.0 * p / 3.0);
    assert!(d > p * 1.05, "JC correction must exceed raw p by >5%: d={d} p={p}");
    for edge in graph.get_edges() {
      let target = graph.get_node(edge.target()).unwrap();
      let target_name = input_name(&names, target.key());
      let bl = branch_lengths[&edge.key()];

      match target_name {
        None => pretty_assert_relative_eq!(bl.unwrap(), d, epsilon = 1e-15),
        Some("A" | "B") => pretty_assert_relative_eq!(bl.unwrap(), 0.0, epsilon = 1e-15),
        _ => {},
      }
    }

    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::basic_remaining(       (2, 0, 1),  100, 0.2)]
  #[case::zero_remaining(        (2, 0, 0),  100, 0.2)]
  #[case::asymmetric_remaining(  (3, 2, 5), 1000, 0.5)]
  #[case::newick_bl_independent( (2, 0, 1),  100, 99.0)]
  #[trace]
  fn test_merge_child_bl(
    #[case] (n_shared, n_unique_a, n_unique_b): (usize, usize, usize),
    #[case] length: usize,
    #[case] newick_bl: f64,
  ) -> Result<(), Report> {
    let newick = format!("(A:{newick_bl},B:{newick_bl},C:{newick_bl})root;");
    let nwk_parsed = nwk_read(newick.as_bytes())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let edge_subs = helpers::build_shared_unique_subs(n_shared, n_unique_a, n_unique_b);
    let partition = make_partition(&graph, &names, length, &edge_subs)?;
    let mut partitions = sparse_topology_partitions(vec![partition]);

    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    let bls = helpers::extract_branch_lengths(&names, &graph, &branch_lengths);
    let expected_bl_a = helpers::expected_jc_bl(n_unique_a, length);
    let expected_bl_b = helpers::expected_jc_bl(n_unique_b, length);
    pretty_assert_relative_eq!(bls["A"], expected_bl_a, epsilon = 1e-15);
    pretty_assert_relative_eq!(bls["B"], expected_bl_b, epsilon = 1e-15);

    Ok(())
  }

  #[test]
  fn test_merge_child_bl_includes_indels_in_remaining() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.5,B:0.5,C:0.5)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;
    let shared = vec![sub(b'A', 0, b'T'), sub(b'G', 5, b'C')];
    let mut partition = make_partition(
      &graph,
      &names,
      100,
      &[
        ("root", "A", shared.clone()),
        ("root", "B", shared),
        ("root", "C", vec![sub(b'T', 20, b'A')]),
      ],
    )?;

    {
      let p = &mut partition;
      let edge_a = find_edge_key(&graph, &names, "root", "A").expect("edge root->A");
      p.obs_edges_mut().get_mut(edge_a).expect("partition edge A").indels =
        vec![deletion((10, 13), Seq::try_from_str("GTA").unwrap())];
    }

    let mut partitions = sparse_topology_partitions(vec![partition]);
    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    let bls = helpers::extract_branch_lengths(&names, &graph, &branch_lengths);
    pretty_assert_relative_eq!(bls["A"], helpers::expected_jc_bl(1, 100), epsilon = 1e-15);
    pretty_assert_relative_eq!(bls["B"], helpers::expected_jc_bl(0, 100), epsilon = 1e-15);

    Ok(())
  }

  #[test]
  fn test_merge_child_bl_across_partitions() -> Result<(), Report> {
    let nwk_parsed = nwk_read(b"(A:0.5,B:0.5,C:0.5)root;".as_slice())?;
    let mut names = nwk_parsed.names.clone();
    let mut graph = nwk_parsed.graph;
    let branch_lengths = nwk_parsed.branch_lengths;

    let p1 = make_partition(
      &graph,
      &names,
      100,
      &[
        (
          "root",
          "A",
          vec![sub(b'A', 0, b'T'), sub(b'G', 5, b'C'), sub(b'T', 10, b'A')],
        ),
        ("root", "B", vec![sub(b'A', 0, b'T'), sub(b'G', 5, b'C')]),
        ("root", "C", vec![sub(b'T', 20, b'A')]),
      ],
    )?;

    let p2 = helpers::make_second_partition(
      &graph,
      &names,
      200,
      &[
        (
          ("root", "A"),
          vec![sub(b'C', 50, b'G'), sub(b'G', 60, b'T'), sub(b'T', 70, b'A')],
        ),
        (("root", "B"), vec![sub(b'C', 50, b'G')]),
        (("root", "C"), vec![]),
      ],
    )?;

    let mut partitions = sparse_topology_partitions(vec![p1, p2]);
    let mut branch_lengths = branch_lengths;
    merge_shared_mutation_branches(&mut graph, &mut names, &mut partitions, &mut branch_lengths)?;
    graph.build()?;

    let bls = helpers::extract_branch_lengths(&names, &graph, &branch_lengths);
    pretty_assert_relative_eq!(bls["A"], helpers::expected_jc_bl(3, 300), epsilon = 1e-15);
    pretty_assert_relative_eq!(bls["B"], helpers::expected_jc_bl(0, 300), epsilon = 1e-15);

    Ok(())
  }
}
