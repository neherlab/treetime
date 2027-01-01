use crate::build::costs::ProfiledCosts;
use crate::build::query::Query;
use crate::make_internal_report;
use crate::seq::mutation::{Sub, compose_substitutions};
use eyre::Report;
use itertools::{EitherOrBoth, Itertools};
use maplit::btreemap;
use std::collections::BTreeMap;
use std::mem::take;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, Seq, StateSet};

/// 512-bit bitset sketch of genome positions substituted anywhere in a node's subtree.
///
/// Used by `place_exhaustive` as a sound upper bound on how many of a query's differing sites can
/// possibly be resolved below a node: hash collisions can only over-estimate potential gain, never
/// cause false prunes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct SiteSketch([u64; 8]);

impl SiteSketch {
  #[inline]
  pub(crate) const fn slot(pos: usize) -> (usize, u64) {
    // Odd multiplicative mix spreads contiguous and codon-periodic positions evenly across 512 bits.
    let h = (pos.wrapping_mul(2_654_435_761) >> 23) & 511;
    (h >> 6, 1_u64 << (h & 63))
  }

  /// Sets the bit for `pos`, returning `true` if the bit was newly set (`false` on collision/duplicate).
  #[inline]
  pub(crate) fn insert(&mut self, pos: usize) -> bool {
    let (word, mask) = Self::slot(pos);
    let before = self.0[word];
    let after = before | mask;
    self.0[word] = after;
    after != before
  }

  /// Number of bits set in `self & other` (8 hardware `AND` + `POPCNT` operations).
  #[inline]
  pub(crate) fn intersection_count(&self, other: &Self) -> usize {
    let mut count = 0_u32;
    for (&a, &b) in self.0.iter().zip(&other.0) {
      count += (a & b).count_ones();
    }
    usize::try_from(count).unwrap_or(usize::MAX)
  }

  /// Unions `other` into `self`, returning `true` iff any new bit was set.
  #[inline]
  pub(crate) fn union_with(&mut self, other: &Self) -> bool {
    let mut changed = false;
    for (dst, &src) in self.0.iter_mut().zip(&other.0) {
      let before = *dst;
      *dst = before | src;
      if *dst != before {
        changed = true;
      }
    }
    changed
  }
}

#[derive(Clone, Debug)]
pub(crate) struct Mat {
  graph: Graph,
  root: GraphNodeKey,
  reference: Arc<Seq>,
  subs: Vec<Vec<Sub>>,
  samples: BTreeMap<GraphNodeKey, usize>,
  parsimony: usize,
  depth: Vec<usize>,
  sketch: Vec<SiteSketch>,
}

impl Mat {
  pub(crate) fn new(reference: impl Into<Arc<Seq>>) -> Self {
    let mut graph = Graph::new();
    let root = graph.add_node();
    Self {
      graph,
      root,
      reference: reference.into(),
      subs: vec![],
      samples: BTreeMap::new(),
      parsimony: 0,
      depth: vec![0],
      sketch: vec![SiteSketch::default()],
    }
  }

  pub(crate) fn from_parts(
    graph: Graph,
    root: GraphNodeKey,
    reference: impl Into<Arc<Seq>>,
    subs: Vec<Vec<Sub>>,
    samples: BTreeMap<GraphNodeKey, usize>,
  ) -> Self {
    let parsimony = graph
      .get_edges()
      .map(|edge| subs.get(edge.key().as_usize()).map_or(0, Vec::len))
      .sum();
    let mut mat = Self {
      graph,
      root,
      reference: reference.into(),
      subs,
      samples,
      parsimony,
      depth: vec![],
      sketch: vec![],
    };
    for node in mat.preorder().into_iter().rev() {
      let mut depth = 0_usize;
      let mut sketch = SiteSketch::default();
      for (child, edge) in mat.children(node) {
        let edge_subs = mat.edge_subs(edge);
        depth = depth.max(mat.depth_below(child) + edge_subs.len());
        sketch.union_with(&mat.sketch_below(child));
        for sub in edge_subs {
          sketch.insert(sub.pos());
        }
      }
      mat.set_depth(node, depth);
      mat.set_sketch(node, sketch);
    }
    mat
  }

  pub(crate) fn preorder(&self) -> Vec<GraphNodeKey> {
    let mut preorder = vec![];
    let mut stack = vec![self.root];
    while let Some(node) = stack.pop() {
      preorder.push(node);
      stack.extend(self.children(node).map(|(child, _)| child));
    }
    preorder
  }

  pub(crate) fn depth_below(&self, node: GraphNodeKey) -> usize {
    self.depth.get(node.as_usize()).copied().unwrap_or(0)
  }

  pub(crate) fn sketch_below(&self, node: GraphNodeKey) -> SiteSketch {
    self.sketch.get(node.as_usize()).copied().unwrap_or_default()
  }

  fn set_depth(&mut self, node: GraphNodeKey, depth: usize) {
    let index = node.as_usize();
    if self.depth.len() <= index {
      self.depth.resize(index + 1, 0);
    }
    self.depth[index] = depth;
  }

  fn set_sketch(&mut self, node: GraphNodeKey, sketch: SiteSketch) {
    let index = node.as_usize();
    if self.sketch.len() <= index {
      self.sketch.resize(index + 1, SiteSketch::default());
    }
    self.sketch[index] = sketch;
  }

  fn union_sketch(&mut self, node: GraphNodeKey, added: &SiteSketch) -> bool {
    let index = node.as_usize();
    if self.sketch.len() <= index {
      self.sketch.resize(index + 1, SiteSketch::default());
    }
    self.sketch[index].union_with(added)
  }

  fn raise_sketch(&mut self, mut node: GraphNodeKey, mut added: SiteSketch) {
    while self.union_sketch(node, &added) {
      let Some((parent, edge)) = self.parent(node) else {
        break;
      };
      for sub in self.edge_subs(edge) {
        added.insert(sub.pos());
      }
      node = parent;
    }
  }

  fn raise_depth(&mut self, mut node: GraphNodeKey, mut depth: usize) {
    while depth > self.depth_below(node) {
      self.set_depth(node, depth);
      let Some((parent, edge)) = self.parent(node) else {
        break;
      };
      depth += self.edge_subs(edge).len();
      node = parent;
    }
  }

  pub(crate) fn root(&self) -> GraphNodeKey {
    self.root
  }

  pub(crate) fn reference(&self) -> &Seq {
    &self.reference
  }

  pub(crate) fn parsimony(&self) -> usize {
    self.parsimony
  }

  pub(crate) fn samples(&self) -> &BTreeMap<GraphNodeKey, usize> {
    &self.samples
  }

  pub(crate) fn sample_of(&self, node: GraphNodeKey) -> Option<usize> {
    self.samples.get(&node).copied()
  }

  pub(crate) fn edge_subs(&self, edge: GraphEdgeKey) -> &[Sub] {
    self.subs.get(edge.as_usize()).map_or(&[], Vec::as_slice)
  }

  pub(crate) fn has_edge(&self, edge: GraphEdgeKey) -> bool {
    self.graph.get_edge(edge).is_some()
  }

  pub(crate) fn has_node(&self, node: GraphNodeKey) -> bool {
    self.graph.get_node(node).is_some()
  }

  pub(crate) fn is_leaf(&self, node: GraphNodeKey) -> bool {
    self.samples.contains_key(&node)
  }

  pub(crate) fn parent(&self, node: GraphNodeKey) -> Option<(GraphNodeKey, GraphEdgeKey)> {
    let &edge = self.graph.get_node(node)?.inbound().first()?;
    Some((self.graph[edge].source(), edge))
  }

  pub(crate) fn children(&self, node: GraphNodeKey) -> impl Iterator<Item = (GraphNodeKey, GraphEdgeKey)> + '_ {
    self
      .graph
      .get_node(node)
      .map(|node| node.outbound())
      .unwrap_or_default()
      .iter()
      .map(|&edge| (self.graph[edge].target(), edge))
  }

  pub(crate) fn n_children(&self, node: GraphNodeKey) -> usize {
    self.graph.get_node(node).map_or(0, |node| node.outbound().len())
  }

  pub(crate) fn edge_endpoints(&self, edge: GraphEdgeKey) -> (GraphNodeKey, GraphNodeKey) {
    let edge = &self.graph[edge];
    (edge.source(), edge.target())
  }

  pub(crate) fn node_state(&self, node: GraphNodeKey) -> Vec<(usize, AsciiChar)> {
    let mut path = vec![];
    let mut current = node;
    while let Some((parent, edge)) = self.parent(current) {
      path.push(edge);
      current = parent;
    }
    let mut state = vec![];
    for &edge in path.iter().rev() {
      self.apply_subs(&mut state, self.edge_subs(edge));
    }
    state
  }

  pub(crate) fn apply_subs<'a>(&self, state: &mut Vec<(usize, AsciiChar)>, subs: impl IntoIterator<Item = &'a Sub>) {
    for sub in subs {
      let index = state.partition_point(|&(pos, _)| pos < sub.pos());
      let present = state.get(index).is_some_and(|&(pos, _)| pos == sub.pos());
      let back_to_reference = sub.qry() == self.reference[sub.pos()];
      match (present, back_to_reference) {
        (true, true) => {
          state.remove(index);
        },
        (true, false) => state[index].1 = sub.qry(),
        (false, false) => state.insert(index, (sub.pos(), sub.qry())),
        (false, true) => {},
      }
    }
  }

  pub(crate) fn relative_state(
    &self,
    state: &[(usize, AsciiChar)],
    frame: &[(usize, AsciiChar)],
  ) -> Vec<(usize, AsciiChar)> {
    state
      .iter()
      .merge_join_by(frame, |a, b| a.0.cmp(&b.0))
      .filter_map(|entry| match entry {
        EitherOrBoth::Both(&(pos, own), &(_, other)) => (own != other).then_some((pos, own)),
        EitherOrBoth::Left(&(pos, own)) => Some((pos, own)),
        EitherOrBoth::Right(&(pos, _)) => Some((pos, self.reference[pos])),
      })
      .collect()
  }

  pub(crate) fn splice(
    &mut self,
    top: GraphNodeKey,
    members: &[GraphNodeKey],
    interior: &[GraphNodeKey],
    local: &Self,
    leaves: &[GraphNodeKey],
  ) -> Result<(), Report> {
    for &member in members {
      if let Some((_, edge)) = self.parent(member) {
        self.take_subs(edge);
        self.graph.remove_edge(edge)?;
      }
    }
    for &node in interior {
      self.graph.remove_node(node)?;
    }
    let mut map: BTreeMap<GraphNodeKey, GraphNodeKey> = btreemap! {local.root => top};
    for (&leaf, &index) in &local.samples {
      map.insert(leaf, leaves[index]);
    }
    for node in local.preorder() {
      let target = *map.entry(node).or_insert_with(|| self.graph.add_node());
      if let Some((parent, edge)) = local.parent(node) {
        self.connect(map[&parent], target, local.edge_subs(edge).to_vec())?;
      }
    }
    Ok(())
  }

  pub(crate) fn subs_to_query(
    &self,
    node_state: &[(usize, AsciiChar)],
    query: &Query,
    costs: &ProfiledCosts,
  ) -> Result<Vec<Sub>, Report> {
    query
      .entries()
      .iter()
      .merge_join_by(node_state, |a, b| a.0.cmp(&b.0))
      .filter_map(|entry| {
        let (pos, from, states) = match entry {
          EitherOrBoth::Both(&(pos, states), &(_, from)) => (pos, from, Some(states)),
          EitherOrBoth::Left(&(pos, states)) => (pos, self.reference[pos], Some(states)),
          EitherOrBoth::Right(&(pos, from)) => (pos, from, query.states(pos, &self.reference)),
        };
        let states = states?;
        if states.contains(from) {
          return None;
        }
        let to = if costs.is_uniform() {
          states.iter().next()?
        } else {
          states
            .iter()
            .min_by_key(|&cand| costs.transition_penalty(pos, from, cand))?
        };
        Some(Sub::new(from, pos, to))
      })
      .collect()
  }

  pub(crate) fn plurality_sets(&self, node: GraphNodeKey, state: &[(usize, AsciiChar)]) -> Vec<(usize, StateSet)> {
    let own = |pos: usize| {
      state
        .binary_search_by_key(&pos, |&(p, _)| p)
        .map_or(self.reference[pos], |index| state[index].1)
    };
    let edges = self.children(node).map(|(_, edge)| edge).collect_vec();
    edges
      .iter()
      .flat_map(|&edge| self.edge_subs(edge).iter().map(Sub::pos))
      .sorted_unstable()
      .dedup()
      .filter_map(|pos| {
        let children = edges
          .iter()
          .map(|&edge| {
            let subs = self.edge_subs(edge);
            let child = subs
              .binary_search_by_key(&pos, Sub::pos)
              .map_or_else(|_| own(pos), |index| subs[index].qry());
            StateSet::from_char(child)
          })
          .collect_vec();
        let set = StateSet::from_plurality(&children);
        (set != StateSet::from_char(own(pos))).then_some((pos, set))
      })
      .collect()
  }

  /// Computes the exact `(delta_score, delta_parsimony)` that `restate(node, old_state, allows)`
  /// would cause on `node`'s direct child edges if `node`'s state changes from `old_state` to
  /// `new_state`, without mutating `self`.
  pub(crate) fn simulated_restate_delta(
    &self,
    node: GraphNodeKey,
    old_state: &[(usize, AsciiChar)],
    new_state: &[(usize, AsciiChar)],
    allows: &impl Fn(usize, usize, AsciiChar) -> bool,
    costs: &ProfiledCosts,
  ) -> Result<(i64, isize), Report> {
    let changes = state_changes(old_state, new_state, &self.reference);
    if changes.is_empty() {
      return Ok((0, 0));
    }
    let mut delta_score = 0_i64;
    let mut delta_parsimony = 0_isize;
    for (child, edge) in self.children(node) {
      let old_subs = self.edge_subs(edge);
      let old_cost = costs.edge_cost(old_subs);
      let old_count = old_subs.len();
      let mut new_subs: BTreeMap<usize, Sub> = old_subs.iter().map(|sub| (sub.pos(), sub.clone())).collect();
      let sample = self.sample_of(child);
      for &(pos, old, new) in &changes {
        let child_state = new_subs.remove(&pos).map_or(old, |sub| sub.qry());
        let free = sample.is_some_and(|sample| allows(sample, pos, new));
        if child_state != new && !free {
          new_subs.insert(pos, Sub::new(new, pos, child_state)?);
        }
      }
      let new_subs_vec = new_subs.into_values().collect_vec();
      let new_cost = costs.edge_cost(&new_subs_vec);
      let new_count = new_subs_vec.len();
      delta_score = delta_score.saturating_add(new_cost.saturating_sub(old_cost));
      delta_parsimony += isize::try_from(new_count).unwrap_or(isize::MAX)
        - isize::try_from(old_count).unwrap_or(isize::MAX);
    }
    Ok((delta_score, delta_parsimony))
  }

  pub(crate) fn restate(
    &mut self,
    node: GraphNodeKey,
    old_state: &[(usize, AsciiChar)],
    allows: impl Fn(usize, usize, AsciiChar) -> bool,
  ) -> Result<(), Report> {
    let new_state = self.node_state(node);
    let changes = state_changes(old_state, &new_state, &self.reference);
    if changes.is_empty() {
      return Ok(());
    }
    for (child, edge) in self.children(node).collect_vec() {
      let mut subs: BTreeMap<usize, Sub> = self.take_subs(edge).into_iter().map(|sub| (sub.pos(), sub)).collect();
      let sample = self.sample_of(child);
      for &(pos, old, new) in &changes {
        let child_state = subs.remove(&pos).map_or(old, |sub| sub.qry());
        let free = sample.is_some_and(|sample| allows(sample, pos, new));
        if child_state != new && !free {
          subs.insert(pos, Sub::new(new, pos, child_state)?);
        }
      }
      let subs = subs.into_values().collect_vec();
      let depth = self.depth_below(child) + subs.len();
      let mut added = self.sketch_below(child);
      for sub in &subs {
        added.insert(sub.pos());
      }
      self.set_subs(edge, subs);
      self.raise_depth(node, depth);
      self.raise_sketch(node, added);
    }
    Ok(())
  }

  fn set_subs(&mut self, edge: GraphEdgeKey, subs: Vec<Sub>) {
    let index = edge.as_usize();
    if self.subs.len() <= index {
      self.subs.resize_with(index + 1, Vec::new);
    }
    self.parsimony += subs.len();
    self.parsimony -= self.subs[index].len();
    self.subs[index] = subs;
  }

  fn take_subs(&mut self, edge: GraphEdgeKey) -> Vec<Sub> {
    let subs = self.subs.get_mut(edge.as_usize()).map(take).unwrap_or_default();
    self.parsimony -= subs.len();
    subs
  }

  fn connect(&mut self, parent: GraphNodeKey, child: GraphNodeKey, subs: Vec<Sub>) -> Result<GraphEdgeKey, Report> {
    let edge = self.graph.add_edge(parent, child)?;
    let depth = self.depth_below(child) + subs.len();
    let mut added = self.sketch_below(child);
    for sub in &subs {
      added.insert(sub.pos());
    }
    self.set_subs(edge, subs);
    self.raise_depth(parent, depth);
    self.raise_sketch(parent, added);
    Ok(edge)
  }

  pub(crate) fn add_sample(
    &mut self,
    parent: GraphNodeKey,
    subs: Vec<Sub>,
    sample: usize,
  ) -> Result<GraphNodeKey, Report> {
    let leaf = self.graph.add_node();
    self.connect(parent, leaf, subs)?;
    self.samples.insert(leaf, sample);
    Ok(leaf)
  }

  pub(crate) fn attach(&mut self, parent: GraphNodeKey, child: GraphNodeKey, subs: Vec<Sub>) -> Result<(), Report> {
    self.connect(parent, child, subs)?;
    Ok(())
  }

  pub(crate) fn split_edge(&mut self, edge: GraphEdgeKey, upper: &[usize]) -> Result<GraphNodeKey, Report> {
    let (parent, child) = self.edge_endpoints(edge);
    let (upper_subs, lower_subs): (Vec<Sub>, Vec<Sub>) = self
      .take_subs(edge)
      .into_iter()
      .partition(|sub| upper.binary_search(&sub.pos()).is_ok());
    self.graph.remove_edge(edge)?;
    let node = self.graph.add_node();
    self.connect(parent, node, upper_subs)?;
    self.connect(node, child, lower_subs)?;
    Ok(node)
  }

  pub(crate) fn detach_with_undo(
    &mut self,
    subtree: GraphNodeKey,
    costs: &ProfiledCosts,
  ) -> Result<DetachUndo, Report> {
    let (parent, edge) = self
      .parent(subtree)
      .ok_or_else(|| make_internal_report!("Cannot detach the root {subtree}"))?;
    let old_edge_subs = self.take_subs(edge);
    let mut delta_score = -costs.edge_cost(&old_edge_subs);
    self.graph.remove_edge(edge)?;
    let (collapsed, reattach_hint) = match self.collapse_unary_with_undo(parent, costs)? {
      Some((collapsed, collapse_delta)) => {
        delta_score = delta_score.saturating_add(collapse_delta);
        let hint = [Some(collapsed.grandparent), Some(collapsed.sibling)];
        (Some(collapsed), hint)
      },
      None => (None, [Some(parent), None]),
    };
    Ok(DetachUndo {
      parent,
      old_edge_subs,
      collapsed,
      reattach_hint,
      delta_score,
    })
  }

  /// Restores the exact topology, node keys, and edge substitutions prior to
  /// `detach_with_undo(subtree, ...)`, without allocating new node keys.
  pub(crate) fn restore_detach(&mut self, subtree: GraphNodeKey, undo: DetachUndo) -> Result<(), Report> {
    let parent = match undo.collapsed {
      Some(collapsed) => {
        self.take_subs(collapsed.merged_edge);
        self.graph.remove_edge(collapsed.merged_edge)?;
        self.connect(collapsed.grandparent, collapsed.node, collapsed.upper_subs)?;
        self.connect(collapsed.node, collapsed.sibling, collapsed.lower_subs)?;
        collapsed.node
      },
      None => undo.parent,
    };
    self.connect(parent, subtree, undo.old_edge_subs)?;
    Ok(())
  }

  /// Finalizes a `detach_with_undo` once the move is accepted, retiring any tentatively suppressed
  /// unary parent node.
  pub(crate) fn commit_detach(&mut self, undo: DetachUndo) -> Result<(), Report> {
    if let Some(collapsed) = undo.collapsed {
      self.graph.remove_node(collapsed.node)?;
    }
    Ok(())
  }

  fn collapse_unary_with_undo(
    &mut self,
    node: GraphNodeKey,
    costs: &ProfiledCosts,
  ) -> Result<Option<(CollapsedUnary, i64)>, Report> {
    if self.is_leaf(node) || self.n_children(node) != 1 {
      return Ok(None);
    }
    let Some((grandparent, upper_edge)) = self.parent(node) else {
      return Ok(None);
    };
    let Some((sibling, lower_edge)) = self.children(node).next() else {
      return Ok(None);
    };
    let upper_subs = self.take_subs(upper_edge);
    let lower_subs = self.take_subs(lower_edge);
    let old_score = costs.edge_cost(&upper_subs).saturating_add(costs.edge_cost(&lower_subs));
    let composed = compose_substitutions(&upper_subs, &lower_subs)?;
    let new_score = costs.edge_cost(&composed);
    // Temporarily disconnect `node` without removing it from `self.graph`, so `restore_detach`
    // can reconnect it under its original `GraphNodeKey` if the SPR move is rejected.
    self.graph.remove_edge(upper_edge)?;
    self.graph.remove_edge(lower_edge)?;
    let merged_edge = self.connect(grandparent, sibling, composed)?;
    Ok(Some((
      CollapsedUnary {
        node,
        grandparent,
        sibling,
        upper_subs,
        lower_subs,
        merged_edge,
      },
      new_score.saturating_sub(old_score),
    )))
  }

  pub(crate) fn collapse_empty_internal_edges(&mut self) -> Result<usize, Report> {
    let empty = self
      .graph
      .get_edges()
      .filter(|edge| self.edge_subs(edge.key()).is_empty() && !self.is_leaf(edge.target()))
      .map(|edge| edge.key())
      .collect_vec();
    let mut collapsed = 0;
    for edge in empty {
      if !self.has_edge(edge) {
        continue;
      }
      let (parent, child) = self.edge_endpoints(edge);
      let grandchildren = self.children(child).map(|(_, edge)| edge).collect_vec();
      for grandchild_edge in grandchildren {
        self.graph.reparent_edge(grandchild_edge, parent)?;
      }
      self.graph.remove_node(child)?;
      collapsed += 1;
    }
    Ok(collapsed)
  }

  pub(crate) fn into_parts(self) -> (Graph, Vec<Vec<Sub>>, BTreeMap<GraphNodeKey, usize>) {
    (self.graph, self.subs, self.samples)
  }
}

fn state_changes(
  old_state: &[(usize, AsciiChar)],
  new_state: &[(usize, AsciiChar)],
  reference: &Seq,
) -> Vec<(usize, AsciiChar, AsciiChar)> {
  old_state
    .iter()
    .merge_join_by(new_state, |a, b| a.0.cmp(&b.0))
    .filter_map(|entry| {
      let (pos, old, new) = match entry {
        EitherOrBoth::Both(&(pos, old), &(_, new)) => (pos, old, new),
        EitherOrBoth::Left(&(pos, old)) => (pos, old, reference[pos]),
        EitherOrBoth::Right(&(pos, new)) => (pos, reference[pos], new),
      };
      (old != new).then_some((pos, old, new))
    })
    .collect_vec()
}

#[derive(Clone, Debug)]
pub(crate) struct CollapsedUnary {
  pub(crate) node: GraphNodeKey,
  pub(crate) grandparent: GraphNodeKey,
  pub(crate) sibling: GraphNodeKey,
  pub(crate) upper_subs: Vec<Sub>,
  pub(crate) lower_subs: Vec<Sub>,
  pub(crate) merged_edge: GraphEdgeKey,
}

#[derive(Clone, Debug)]
pub(crate) struct DetachUndo {
  pub(crate) parent: GraphNodeKey,
  pub(crate) old_edge_subs: Vec<Sub>,
  pub(crate) collapsed: Option<CollapsedUnary>,
  pub(crate) reattach_hint: [Option<GraphNodeKey>; 2],
  pub(crate) delta_score: i64,
}
