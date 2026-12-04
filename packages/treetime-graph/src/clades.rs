use indexmap::IndexSet;
use itertools::Itertools;
use std::collections::BTreeMap;

pub fn clade_keys<'a>(nodes: impl IntoIterator<Item = CladeNode<'a>>, ids: &mut TipIds<'a>) -> Vec<Vec<usize>> {
  let nodes = nodes.into_iter().collect_vec();
  let mut keys = nodes
    .iter()
    .map(|node| node.tip.map_or_else(Vec::new, |name| vec![ids.id(name)]))
    .collect_vec();
  for (index, node) in nodes.iter().enumerate().rev() {
    keys[index].sort_unstable();
    if let Some(parent) = node.parent {
      assert!(
        parent < index,
        "node {index} has parent {parent}, which does not precede it in preorder"
      );
      let (head, tail) = keys.split_at_mut(index);
      head[parent].extend_from_slice(&tail[0]);
    }
  }
  keys
}

pub fn first_node_by_key<'k, N>(keys: impl IntoIterator<Item = (N, &'k [usize])>) -> BTreeMap<&'k [usize], N> {
  let mut first = BTreeMap::new();
  for (node, key) in keys {
    first.entry(key).or_insert(node);
  }
  first
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CladeNode<'a> {
  pub parent: Option<usize>,
  pub tip: Option<&'a str>,
}

#[derive(Clone, Debug, Default)]
pub struct TipIds<'a>(IndexSet<&'a str>);

impl<'a> TipIds<'a> {
  pub fn id(&mut self, name: &'a str) -> usize {
    self.0.insert_full(name).0
  }
}
