#[cfg(test)]
mod tests {
  use helpers::{Roundtrip, TreeFormat, roundtrip};
  use proptest::prelude::{prop_assert_eq, proptest};

  proptest! {
    #[test]
    fn test_prop_nwk_branch_lengths_roundtrip(lengths in generators::gen_branch_lengths()) {
      let Roundtrip { written, read } = roundtrip(lengths, TreeFormat::Newick).expect("the tree writes and reads back");
      prop_assert_eq!(written, read);
    }

    #[test]
    fn test_prop_nex_branch_lengths_roundtrip(lengths in generators::gen_branch_lengths()) {
      let Roundtrip { written, read } = roundtrip(lengths, TreeFormat::Nexus).expect("the tree writes and reads back");
      prop_assert_eq!(written, read);
    }
  }

  mod generators {
    use proptest::array::uniform4;
    use proptest::prelude::{Just, Strategy, prop_oneof};

    const SMALLEST_NORMAL_BITS: u64 = 0x0010_0000_0000_0000;

    const INFINITY_BITS: u64 = 0x7FF0_0000_0000_0000;

    pub(super) fn gen_branch_lengths() -> impl Strategy<Value = [f64; 4]> {
      uniform4(gen_branch_length())
    }

    fn gen_branch_length() -> impl Strategy<Value = f64> {
      prop_oneof![
        Just(0.0),
        (1..SMALLEST_NORMAL_BITS).prop_map(f64::from_bits),
        (-1e-6..1e-6_f64).prop_map(|offset| 1.0 + offset),
        (SMALLEST_NORMAL_BITS..INFINITY_BITS).prop_map(f64::from_bits),
      ]
    }
  }

  mod helpers {
    use crate::nex::nex_write;
    use crate::nwk::{NwkParse, NwkWriteOptions, TREE_DIALECT_DEFAULT, nwk_read, nwk_write};
    use crate::tree::tree_read;
    use eyre::Report;
    use std::collections::BTreeMap;
    use treetime_graph::graph::Graph;
    use treetime_graph::key_map::EdgeMap;
    use treetime_graph::keymap;
    use treetime_graph::node_names::NodeNames;
    use treetime_graph::schedule::GraphSchedule;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum TreeFormat {
      Newick,
      Nexus,
    }

    pub(super) type LengthBits = BTreeMap<String, Option<u64>>;

    pub(super) fn roundtrip(lengths: [f64; 4], format: TreeFormat) -> Result<Roundtrip, Report> {
      let NwkParse { graph, names, .. } = nwk_read(b"((A:1,B:1)AB:1,C:1)root;".as_slice())?;
      let weights: EdgeMap<Option<f64>> = graph
        .get_edges()
        .zip(lengths)
        .map(|(edge, length)| (edge.key(), Some(length)))
        .collect();
      let tree = GraphSchedule::new(&graph)?.into_tree()?;
      let options = NwkWriteOptions::default();
      let mut text = Vec::new();
      match format {
        TreeFormat::Newick => nwk_write(&mut text, &tree, &names, &weights, &options, &keymap! {})?,
        TreeFormat::Nexus => nex_write(&mut text, &tree, &names, &weights, &options, &keymap! {})?,
      }
      let read = tree_read(text.as_slice(), TREE_DIALECT_DEFAULT)?;
      Ok(Roundtrip {
        written: length_bits(&graph, &names, &weights),
        read: length_bits(&read.graph, &read.names, &read.branch_lengths),
      })
    }

    pub(super) struct Roundtrip {
      pub(super) written: LengthBits,
      pub(super) read: LengthBits,
    }

    fn length_bits(graph: &Graph, names: &NodeNames, lengths: &EdgeMap<Option<f64>>) -> LengthBits {
      graph
        .get_edges()
        .map(|edge| {
          let name = names[edge.target()].to_owned();
          (name, lengths[&edge.key()].map(f64::to_bits))
        })
        .collect()
    }
  }
}
