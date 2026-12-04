#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::{
    NUC_ALPHABET, alternating_trait_values, annotated, dated_graph, dated_setup, mugration_graph, mugration_setup,
    mugration_setup_from, no_mutations, node_key, parent_edge, substitution, topology, topology_from,
  };
  use crate::annotated_graph::{AnnotatedGraph, AnnotatedTreeView, TreeSequences};
  use crate::command_outputs::CommandKind;
  use crate::nwk_comments::nwk_node_comments;
  use crate::output_plan::TreeWriteKind;
  use crate::tree_output::write_tree_outputs;
  use eyre::Report;
  use indoc::indoc;
  use maplit::btreemap;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeMap;
  use tempfile::TempDir;
  use treetime::progress::NoopProgress;
  use treetime::seq::mutation::{AlignedMutation, Mutation, MutationEvent, MutationTrack, PositionBase};
  use treetime_io::nwk::{NewickValue, NwkStyle};
  use treetime_primitives::Seq;
  use treetime_utils::io::fs::read_file_to_string;
  use treetime_utils::o;

  #[rustfmt::skip]
  #[rstest]
  #[case::one_based( PositionBase::One,  "A1T,C2-,G3-,G6C")]
  #[case::zero_based(PositionBase::Zero, "A0T,C1-,G2-,G5C")]
  #[trace]
  fn test_nwk_comments_mutations_follow_the_position_base_with_indels_expanded(
    #[case] positions: PositionBase,
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let mutations = vec![
      substitution(b'A', 0, b'T')?,
      substitution(b'G', 5, b'C')?,
      Mutation {
        track: MutationTrack::Nucleotide,
        event: MutationEvent::Deletion(AlignedMutation {
          range: (1, 3),
          sequence: Seq::try_from_str("CG")?,
        }),
      },
    ];

    let actual = helpers::leaf_comments(mutations, positions)?;

    assert_eq!(vec![(o!("mutations"), NewickValue::String(o!(expected)))], actual);
    Ok(())
  }

  #[test]
  fn test_nwk_comments_mutations_sorted_by_position() -> Result<(), Report> {
    let mutations = vec![
      substitution(b'C', 50, b'G')?,
      substitution(b'A', 10, b'T')?,
      substitution(b'G', 30, b'C')?,
    ];

    let actual = helpers::leaf_comments(mutations, PositionBase::One)?;

    assert_eq!(
      vec![(o!("mutations"), NewickValue::String(o!("A11T,G31C,C51G")))],
      actual
    );
    Ok(())
  }

  #[test]
  fn test_nwk_comments_edge_without_mutations_has_none() -> Result<(), Report> {
    assert_eq!(
      Vec::<(String, NewickValue)>::new(),
      helpers::leaf_comments(vec![], PositionBase::One)?
    );
    Ok(())
  }

  #[test]
  fn test_nwk_comments_root_has_no_mutation_comment() -> Result<(), Report> {
    let topology = topology_from("(A:0.1)root;")?;
    let mut edge_mutations = no_mutations(&topology);
    edge_mutations.insert(parent_edge(&topology, "A")?, vec![substitution(b'A', 0, b'T')?]);
    let root_sequence = Seq::try_from_str("ACGT")?;
    let graph = AnnotatedGraph {
      sequences: Some(TreeSequences {
        alphabet: &NUC_ALPHABET,
        root_sequence: &root_sequence,
        edge_mutations: &edge_mutations,
        amino_acids: None,
        comment_positions: PositionBase::One,
      }),
      ..annotated(&topology)
    };

    let comments = nwk_node_comments(&AnnotatedTreeView::new(&graph)?)?;

    assert_eq!(
      Vec::<(String, NewickValue)>::new(),
      comments[&node_key(&topology, "root")]
    );
    Ok(())
  }

  #[test]
  fn test_nwk_comments_dates_without_sequences_give_date_comments() -> Result<(), Report> {
    let setup = dated_setup()?;
    let graph = dated_graph(&setup, None);

    let comments = nwk_node_comments(&AnnotatedTreeView::new(&graph)?)?;

    let actual: BTreeMap<String, Vec<(String, NewickValue)>> = comments
      .into_iter()
      .map(|(key, comments)| (setup.topology.names[key].to_owned(), comments))
      .collect();
    let expected = btreemap! {
      o!("A") => vec![(o!("date"), NewickValue::NumberText(o!("2020.00")))],
      o!("B") => vec![(o!("date"), NewickValue::NumberText(o!("2021.00")))],
      o!("C") => vec![(o!("date"), NewickValue::NumberText(o!("2022.00")))],
      o!("root") => vec![(o!("date"), NewickValue::NumberText(o!("2023.00")))],
    };
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_nwk_comments_sequences_and_dates_give_both_comments() -> Result<(), Report> {
    let setup = dated_setup()?;
    let mut edge_mutations = no_mutations(&setup.topology);
    edge_mutations.insert(parent_edge(&setup.topology, "A")?, vec![substitution(b'A', 0, b'T')?]);
    let root_sequence = Seq::try_from_str("ACGT")?;
    let graph = AnnotatedGraph {
      sequences: Some(TreeSequences {
        alphabet: &NUC_ALPHABET,
        root_sequence: &root_sequence,
        edge_mutations: &edge_mutations,
        amino_acids: None,
        comment_positions: PositionBase::One,
      }),
      ..dated_graph(&setup, None)
    };

    let comments = nwk_node_comments(&AnnotatedTreeView::new(&graph)?)?;

    let expected = vec![
      (o!("mutations"), NewickValue::String(o!("A1T"))),
      (o!("date"), NewickValue::NumberText(o!("2020.00"))),
    ];
    assert_eq!(expected, comments[&node_key(&setup.topology, "A")]);
    Ok(())
  }

  #[test]
  fn test_nwk_comments_traits_give_trait_comments() -> Result<(), Report> {
    let setup = mugration_setup()?;
    let graph = mugration_graph(&setup, "country");

    let comments = nwk_node_comments(&AnnotatedTreeView::new(&graph)?)?;

    let actual: BTreeMap<String, Vec<(String, NewickValue)>> = comments
      .into_iter()
      .map(|(key, comments)| (setup.topology.names[key].to_owned(), comments))
      .collect();
    let expected = btreemap! {
      o!("A") => vec![(o!("country"), NewickValue::String(o!("CH")))],
      o!("B") => vec![(o!("country"), NewickValue::String(o!("US")))],
      o!("C") => vec![(o!("country"), NewickValue::String(o!("CH")))],
      o!("root") => vec![(o!("country"), NewickValue::String(o!("US")))],
    };
    assert_eq!(expected, actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::leading_zero("01",        r#""01""#)]
  #[case::nan_word(    "Nan",       r#""Nan""#)]
  #[case::inf_word(    "Inf",       r#""Inf""#)]
  #[case::exponent(    "1e3",       r#""1e3""#)]
  #[case::boolean_word("true",      r#""true""#)]
  #[case::comma(       "Congo, DR", r#""Congo, DR""#)]
  #[trace]
  fn test_nwk_comments_trait_values_keep_their_text(#[case] value: &str, #[case] expected: &str) -> Result<(), Report> {
    let topology = topology()?;
    let mut values = alternating_trait_values(&topology);
    values.insert(node_key(&topology, "A"), value);
    let setup = mugration_setup_from(topology, &["CH", "US", value], &values)?;
    let graph = mugration_graph(&setup, "country");
    let dir = TempDir::new()?;
    let path = dir.path().join("mugration.nwk");

    write_tree_outputs(
      &AnnotatedTreeView::new(&graph)?,
      &btreemap! { TreeWriteKind::Nwk(NwkStyle::Beast) => path.clone() },
      None,
      CommandKind::Mugration,
      &NoopProgress,
    )?;

    let actual = read_file_to_string(&path)?;
    let expected = format!(
      "(A[&country={expected}]:0.1,B[&country=\"US\"]:0,C[&country=\"CH\"]:0.5)root[&country=\"US\"];\n"
    );
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_nwk_comments_v0_order_puts_mutations_before_date() -> Result<(), Report> {
    let setup = dated_setup()?;
    let mut edge_mutations = no_mutations(&setup.topology);
    edge_mutations.insert(
      parent_edge(&setup.topology, "A")?,
      vec![substitution(b'A', 54, b'G')?, substitution(b'T', 92, b'C')?],
    );
    let root_sequence = Seq::try_from_str("ACGT")?;
    let graph = AnnotatedGraph {
      sequences: Some(TreeSequences {
        alphabet: &NUC_ALPHABET,
        root_sequence: &root_sequence,
        edge_mutations: &edge_mutations,
        amino_acids: None,
        comment_positions: PositionBase::One,
      }),
      ..dated_graph(&setup, None)
    };
    let dir = TempDir::new()?;
    let path = dir.path().join("timetree.nwk");

    write_tree_outputs(
      &AnnotatedTreeView::new(&graph)?,
      &btreemap! { TreeWriteKind::Nwk(NwkStyle::Beast) => path.clone() },
      None,
      CommandKind::Timetree,
      &NoopProgress,
    )?;

    let actual = read_file_to_string(&path)?;
    let expected =
      "(A[&mutations=\"A55G,T93C\",date=2020.00]:0.1,B[&date=2021.00]:0,C[&date=2022.00]:0.5)root[&date=2023.00];\n";
    assert_eq!(expected, actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::plain(TreeWriteKind::Nwk(NwkStyle::Plain), "(A:0.1,B:0,C:0.5)root;\n")]
  #[case::beast(TreeWriteKind::Nwk(NwkStyle::Beast), "(A[&mutations=\"A55G\",date=2020.00]:0.1,B[&date=2021.00]:0,C[&date=2022.00]:0.5)root[&date=2023.00];\n")]
  #[case::nhx(  TreeWriteKind::Nwk(NwkStyle::Nhx),   "(A[&&NHX:mutations=A55G:date=2020.00]:0.1,B[&&NHX:date=2021.00]:0,C[&&NHX:date=2022.00]:0.5)root[&&NHX:date=2023.00];\n")]
  #[case::nexus(TreeWriteKind::Nexus,                indoc! {r#"
    #NEXUS

    Begin Taxa;
      Dimensions NTax=3;
      TaxLabels
        A
        B
        C
      ;
    End;

    Begin Trees;
      Tree tree1 = (A[&mutations="A55G",date=2020.00]:0.1,B[&date=2021.00]:0,C[&date=2022.00]:0.5)root[&date=2023.00];
    End;
  "#})]
  #[trace]
  fn test_nwk_comments_written_by_each_tree_kind(#[case] kind: TreeWriteKind, #[case] expected: &str) -> Result<(), Report> {
    let setup = dated_setup()?;
    let mut edge_mutations = no_mutations(&setup.topology);
    edge_mutations.insert(parent_edge(&setup.topology, "A")?, vec![substitution(b'A', 54, b'G')?]);
    let root_sequence = Seq::try_from_str("ACGT")?;
    let graph = AnnotatedGraph {
      sequences: Some(TreeSequences {
        alphabet: &NUC_ALPHABET,
        root_sequence: &root_sequence,
        edge_mutations: &edge_mutations,
        amino_acids: None,
        comment_positions: PositionBase::One,
      }),
      ..dated_graph(&setup, None)
    };
    let dir = TempDir::new()?;
    let path = dir.path().join("tree");

    write_tree_outputs(
      &AnnotatedTreeView::new(&graph)?,
      &btreemap! { kind => path.clone() },
      None,
      CommandKind::Timetree,
      &NoopProgress,
    )?;

    assert_eq!(expected, read_file_to_string(&path)?);
    Ok(())
  }

  mod helpers {
    use crate::__tests__::test_support::tests::{
      NUC_ALPHABET, annotated, no_mutations, node_key, parent_edge, topology_from,
    };
    use crate::annotated_graph::{AnnotatedGraph, AnnotatedTreeView, TreeSequences};
    use crate::nwk_comments::nwk_node_comments;
    use eyre::Report;
    use treetime::seq::mutation::{Mutation, PositionBase};
    use treetime_io::nwk::NewickValue;
    use treetime_primitives::Seq;

    pub(super) fn leaf_comments(
      mutations: Vec<Mutation>,
      positions: PositionBase,
    ) -> Result<Vec<(String, NewickValue)>, Report> {
      let topology = topology_from("(A:0.1)root;")?;
      let mut edge_mutations = no_mutations(&topology);
      edge_mutations.insert(parent_edge(&topology, "A")?, mutations);
      let root_sequence = Seq::try_from_str("ACGT")?;
      let graph = AnnotatedGraph {
        sequences: Some(TreeSequences {
          alphabet: &NUC_ALPHABET,
          root_sequence: &root_sequence,
          edge_mutations: &edge_mutations,
          amino_acids: None,
          comment_positions: positions,
        }),
        ..annotated(&topology)
      };
      let mut comments = nwk_node_comments(&AnnotatedTreeView::new(&graph)?)?;
      Ok(comments.remove(node_key(&topology, "A")).unwrap_or_default())
    }
  }
}
