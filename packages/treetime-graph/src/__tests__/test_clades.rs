#[cfg(test)]
mod tests {
  use crate::clades::{CladeNode, TipIds, clade_keys, first_node_by_key};
  use maplit::btreemap;
  use pretty_assertions::assert_eq;

  #[test]
  fn test_clades_first_node_by_key_takes_the_first_node_in_preorder() {
    let nodes = [
      CladeNode {
        parent: None,
        tip: None,
      },
      CladeNode {
        parent: Some(0),
        tip: None,
      },
      CladeNode {
        parent: Some(1),
        tip: Some("A"),
      },
      CladeNode {
        parent: Some(0),
        tip: Some("B"),
      },
    ];
    let mut ids = TipIds::default();

    let keys = clade_keys(nodes, &mut ids);
    let first = first_node_by_key(keys.iter().map(Vec::as_slice).enumerate());

    let expected_keys = vec![vec![0, 1], vec![0], vec![0], vec![1]];
    let expected_first = btreemap! {
      [0, 1].as_slice() => 0,
      [0].as_slice()    => 1,
      [1].as_slice()    => 3,
    };
    assert_eq!((&expected_keys, expected_first), (&keys, first));
  }

  #[test]
  fn test_clades_keys_keep_a_tip_once_per_occurrence() {
    let nodes = [
      CladeNode {
        parent: None,
        tip: None,
      },
      CladeNode {
        parent: Some(0),
        tip: Some("A"),
      },
      CladeNode {
        parent: Some(0),
        tip: Some("A"),
      },
    ];
    let mut ids = TipIds::default();

    let keys = clade_keys(nodes, &mut ids);

    assert_eq!(vec![vec![0, 0], vec![0], vec![0]], keys);
  }

  #[test]
  #[should_panic(expected = "node 1 has parent 2, which does not precede it in preorder")]
  fn test_clades_keys_reject_nodes_out_of_preorder() {
    let nodes = [
      CladeNode {
        parent: None,
        tip: None,
      },
      CladeNode {
        parent: Some(2),
        tip: Some("A"),
      },
      CladeNode {
        parent: Some(0),
        tip: None,
      },
    ];
    clade_keys(nodes, &mut TipIds::default());
  }
}
