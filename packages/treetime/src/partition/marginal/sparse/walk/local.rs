//! Experimental SPR screen. Only the comparison harness needs a grouped walk.
//! Each direction of an edge carries likelihoods without a prior. Under a
//! reversible model the prior can be applied once, at the proposed split.
mod product;

use super::{Key, edge_length};
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::sparse::attach::{KeyedMessage, keyed_sites};
use crate::partition::marginal::sparse::backward::leaf_message;
use crate::partition::marginal::sparse::message::{combine_messages, propagate_raw};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, ProfilePath};
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::{Report, ensure};
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, aview1};
use product::Full;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey as Edge;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey as Node;
use treetime_graph::schedule::{GraphSchedule, TreeSchedule};
use treetime_primitives::AsciiChar;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;

#[derive(Default, Debug)]
pub(crate) struct Score {
  pub(crate) conditional: f64,
  pub(crate) fixed: usize,
  pub(crate) explicit: usize,
  pub(crate) empty_edges: usize,
}

type Direction = (Node, Edge); // sender and edge
type Cache = BTreeMap<Direction, Side>;

struct Side {
  at_node: SparseSeqDistribution,
  across: SparseSeqDistribution,
  missing: Vec<(usize, usize)>,
  key: Key,
}

impl Side {
  fn keyed<'a>(&'a self, message: &'a SparseSeqDistribution, key: &'a [(usize, AsciiChar)]) -> KeyedMessage<'a> {
    KeyedMessage {
      message,
      key,
      no_data: &self.missing,
    }
  }

  fn at(&self, pos: usize, state: AsciiChar) -> &[f64] {
    self
      .at_node
      .variable
      .get(pos)
      .map_or_else(|| self.at_node.fixed[state].dis.as_slice(), |v| v.dis)
  }
}

pub(crate) struct Screen<'a> {
  graph: &'a Graph,
  tree: TreeSchedule<'a>,
  lengths: &'a EdgeMap<f64>,
  parts: Vec<Part<'a>>,
  pub(crate) share_from: usize,
}

struct Part<'a> {
  partition: &'a PartitionMarginalSparse,
  gtr: &'a GTR,
  path: ProfilePath,
  original: Cache,
  products: BTreeMap<Node, Full>,
}

impl<'a> Screen<'a> {
  pub(crate) fn new(
    graph: &'a Graph,
    lengths: &'a EdgeMap<f64>,
    partitions: impl IntoIterator<Item = (&'a PartitionMarginalSparse, &'a GTR)>,
  ) -> Result<Self, Report> {
    let tree = GraphSchedule::new(graph)?.into_tree()?;
    let parts = partitions
      .into_iter()
      .map(|(partition, gtr)| {
        Ok(Part {
          partition,
          gtr,
          path: ProfilePath::new(partition, tree.schedule())?,
          original: Cache::new(),
          products: BTreeMap::new(),
        })
      })
      .collect::<Result<Vec<_>, Report>>()?;
    ensure!(!parts.is_empty(), "No partitions for local scoring");
    Ok(Self {
      graph,
      lengths,
      share_from: 8,
      tree,
      parts,
    })
  }

  // The first entry is always home. Targets are edges of the remaining
  // tree, supplied e.g. by a parsimony screen. No placement scores are input.
  pub(crate) fn scores(&mut self, pruned: Edge, targets: &[Edge]) -> Result<Vec<Score>, Report> {
    let (parent, query) = self.graph.edge_endpoints(pruned)?;
    let mut ancestors = BTreeSet::new();
    let mut node = query;
    while let Some((above, edge)) = self.tree.parent(node) {
      ancestors.insert(edge);
      node = above;
    }
    let home = self
      .tree
      .children(parent)
      .iter()
      .find(|&&(_, e)| e != pruned)
      .ok_or_else(|| eyre::eyre!("No sibling for pruned edge {pruned}"))?
      .1;
    let mut scores = (0..=targets.len()).map(|_| Score::default()).collect_vec();
    for part in &mut self.parts {
      let mut search = Search {
        tree: &self.tree,
        lengths: self.lengths,
        part,
        pruned,
        ancestors: &ancestors,
        changed: Cache::new(),
        products: BTreeMap::new(),
        cut: (parent, query),
        share_from: self.share_from,
      };
      search.prepare((query, pruned))?;
      for (j, (&edge, score)) in std::iter::once(&home).chain(targets).zip(&mut scores).enumerate() {
        let (upper, lower) = self.graph.edge_endpoints(edge)?;
        ensure!(edge != pruned, "Cannot target the pruned edge");
        search.prepare((upper, edge))?;
        search.prepare((lower, edge))?;
        search.score(query, upper, lower, edge, j == 0, score)?;
      }
    }
    Ok(scores)
  }
}

struct Search<'a, 't> {
  tree: &'a TreeSchedule<'t>,
  lengths: &'a EdgeMap<f64>,
  part: &'a mut Part<'t>,
  pruned: Edge,
  ancestors: &'a BTreeSet<Edge>,
  changed: Cache,
  products: BTreeMap<Node, Full>,
  cut: (Node, Node),
  share_from: usize,
}

impl Search<'_, '_> {
  fn transition(&self, length: f64) -> Array2<f64> {
    self
      .part
      .gtr
      .expQt(fix_branch_length(self.part.partition.total_length, length))
  }

  // Only the direction whose component contains the query changes.
  fn changed(&self, (node, edge): Direction) -> bool {
    let upwards = self.tree.parent(node).is_some_and(|(_, e)| e == edge);
    edge != self.pruned && upwards == self.ancestors.contains(&edge)
  }

  fn cache(&self, d: Direction) -> &Cache {
    if self.changed(d) {
      &self.changed
    } else {
      &self.part.original
    }
  }

  fn side(&self, d: Direction) -> &Side {
    &self.cache(d)[&d]
  }

  fn inputs(&self, node: Node, exclude: Edge) -> impl Iterator<Item = Direction> + '_ {
    self
      .tree
      .children(node)
      .iter()
      .copied()
      .chain(self.tree.parent(node))
      .filter(move |&(_, e)| e != exclude && e != self.pruned)
  }

  fn reverse(&self, (node, edge): Direction) -> Direction {
    if let Some(parent) = self.tree.parent(node)
      && parent.1 == edge
    {
      return parent;
    }
    self.tree.children(node)[self.tree.schedule().child_slot(edge)]
  }

  // For a prune directly at this node both excluded arms belong to the
  // original tree. For a distant prune one input has changed, so the full
  // product is local to this search. Never mix the two.
  fn product(&self, d: Direction) -> Option<&Full> {
    if self.changed(d) && d.0 != self.cut.0 {
      self.products.get(&d.0)
    } else {
      self.part.products.get(&d.0)
    }
  }

  fn build_product(&mut self, node: Node) {
    let sides = self
      .tree
      .children(node)
      .iter()
      .copied()
      .chain(self.tree.parent(node))
      .map(|input| (input.1, self.side(input)))
      .collect_vec();
    let product = Full::new(&self.part.path.frame(node), &self.part.partition.alphabet, &sides);
    if node == self.cut.0 {
      self.part.products.insert(node, product);
    } else {
      self.products.insert(node, product);
    }
  }

  // Lazy postorder. Reuse unaffected directions across all prunes, and
  // recompute the other direction once per visited edge within a prune.
  fn prepare(&mut self, start: Direction) -> Result<(), Report> {
    let mut stack = vec![(start, false)];
    while let Some((d @ (node, edge), ready)) = stack.pop() {
      if self.cache(d).contains_key(&d) {
        continue;
      }
      let wide = self.tree.children(node).len() >= self.share_from;
      // Only expand *all* inputs when the receiver lies away from the cut.
      // The reverse direction is then unaffected and cannot depend on us.
      let shared = wide && (self.changed(d) || self.product(d).is_some());
      if !ready && !(shared && self.product(d).is_some()) {
        stack.push((d, true));
        let exclude = if shared { self.pruned } else { edge };
        stack.extend(self.inputs(node, exclude).map(|input| (input, false)));
        continue;
      }
      if shared && self.product(d).is_none() {
        self.build_product(node);
      }
      let partition = self.part.partition;
      let alphabet = &partition.alphabet;
      let frame = self.part.path.frame(node);
      let (at_node, missing) = if shared {
        let receiver = self.reverse(d);
        let full = self.product(d).unwrap();
        if node == self.cut.0 {
          full.without(&[
            (edge, self.side(receiver)),
            (self.pruned, self.side((self.cut.1, self.pruned))),
          ])
        } else if self.changed(d) {
          full.without(&[(edge, self.side(receiver))])
        } else {
          full.without(&[(edge, &self.part.original[&receiver])])
        }
      } else if self.tree.children(node).is_empty() {
        let obs = &partition.obs_nodes[&node];
        (leaf_message(obs, alphabet)?, obs.non_char.clone())
      } else {
        let sides = self.inputs(node, edge).map(|input| self.side(input)).collect_vec();
        let missing = if sides.is_empty() {
          vec![(0, partition.length)]
        } else {
          range_intersection_iter(sides.iter().map(|s| &s.missing)).collect()
        };
        let messages = sides.iter().map(|s| s.keyed(&s.across, &s.key)).collect_vec();
        let sites = keyed_sites(&frame, &messages, alphabet);
        let profiles = messages.iter().map(|m| m.message).collect_vec();
        // Empty specs: one shared profile per letter. The absolute normaliser
        // and multiplicities are unused. Count support at the split instead.
        (
          combine_messages(frame.composition(), &profiles, &sites, alphabet, None, &frame, [])?,
          missing,
        )
      };
      let upwards = self.tree.parent(node).is_some_and(|(_, e)| e == edge);
      let key = self
        .part
        .path
        .changes(edge)
        .iter()
        .map(|&(p, a, b)| (p, if upwards { b } else { a }))
        .collect();
      let across = propagate_raw(
        &self.transition(edge_length(self.lengths, edge)?).t().to_owned(),
        &at_node,
      );
      let side = Side {
        at_node,
        across,
        missing,
        key,
      };
      let cache = if self.changed(d) {
        &mut self.changed
      } else {
        &mut self.part.original
      };
      cache.insert(d, side);
    }
    Ok(())
  }

  fn query_key(&self, query: Node, mut target: Node) -> Result<Key, Report> {
    let mut positions = BTreeSet::new();
    while let Some((parent, edge)) = self.tree.parent(target) {
      if self.ancestors.contains(&edge) {
        break;
      }
      positions.extend(self.part.path.changes(edge).iter().map(|c| c.0));
      target = parent;
    }
    ensure!(target != query, "Cannot attach inside the moved subtree");
    let mut node = query;
    while node != target {
      let (parent, edge) = self.tree.parent(node).unwrap();
      positions.extend(self.part.path.changes(edge).iter().map(|c| c.0));
      node = parent;
    }
    Ok(
      self
        .part
        .path
        .frame(query)
        .sites(&positions.into_iter().map(|p| (p, p + 1)).collect_vec()),
    )
  }

  // On an unsupported stretch only one direction supplies evidence.
  // Follow it to the first informative fork (or tip), in either orientation.
  // Reversibility lets us propagate the likelihood over the whole distance.
  fn evidence(
    &self,
    mut d: Direction,
    mut state: AsciiChar,
    mut length: f64,
    matrix: &Array2<f64>,
    pos: usize,
    score: &mut Score,
  ) -> Result<Array1<f64>, Report> {
    let mut skipped = false;
    loop {
      let side = self.side(d);
      if range_contains(&side.missing, pos) {
        return Ok(Array1::ones(matrix.nrows()));
      }
      let mut inputs = self
        .inputs(d.0, d.1)
        .filter(|&input| !range_contains(&self.side(input).missing, pos));
      if let Some(next) = inputs.next()
        && inputs.next().is_none()
      {
        let changes = &self.side(next).key;
        if let Ok(index) = changes.binary_search_by_key(&pos, |&(p, _)| p) {
          state = changes[index].1;
        }
        length += fix_branch_length(self.part.partition.total_length, edge_length(self.lengths, next.1)?);
        score.empty_edges += 1;
        skipped = true;
        d = next;
        continue;
      }
      let profile = aview1(side.at(pos, state));
      return Ok(if skipped {
        self.transition(length).t().dot(&profile)
      } else {
        matrix.t().dot(&profile)
      });
    }
  }

  fn score(
    &self,
    query: Node,
    upper: Node,
    lower: Node,
    edge: Edge,
    home: bool,
    score: &mut Score,
  ) -> Result<(), Report> {
    let moved = &self.part.original[&(query, self.pruned)];
    let up = self.side((upper, edge));
    let down = self.side((lower, edge));
    let frame = self.part.path.frame(lower);
    let key = self.query_key(query, lower)?;
    let partition = self.part.partition;
    let alphabet = &partition.alphabet;
    let pi = self.part.gtr.pi();
    let messages = [
      up.keyed(&up.at_node, &up.key),
      down.keyed(&down.at_node, &[]),
      moved.keyed(&moved.at_node, &key),
    ];
    let sites = keyed_sites(&frame, &messages, alphabet);
    let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
    let length = edge_length(self.lengths, edge)?;
    let half = if home {
      0.0
    } else {
      fix_branch_length(partition.total_length, length / 2.0)
    };
    let child_length = if home {
      fix_branch_length(partition.total_length, length)
    } else {
      half
    };
    let left = if home {
      Array2::eye(pi.len())
    } else {
      self.transition(half)
    };
    let right = if home {
      self.transition(child_length)
    } else {
      left.clone()
    };

    // Conditional on the pruned tree. Only the coverage of the three arms
    // matters for implicit columns. Query-only sites use the stationary prior.
    let covered = range_difference(&[(0, partition.length)], &moved.missing);
    let above = range_difference(&covered, &up.missing);
    let below = range_difference(&covered, &down.missing);
    let overlap = range_difference(&above, &down.missing);
    let count = |ranges: &[_]| frame.count_states(alphabet, ranges, &listed);
    let mut add = |state: AsciiChar, n: usize, prediction: &Array1<f64>| {
      if n != 0 {
        let q = aview1(&moved.across.fixed[state].dis);
        score.conditional += n.to_f64_exact() * (prediction.dot(&q) / prediction.sum()).ln();
        score.fixed += n;
      }
    };
    let neither = range_difference(&range_difference(&covered, &above), &below);
    for (state, both, alone) in izip!(alphabet.canonical(), count(&overlap), count(&neither)) {
      add(state, alone, pi);
      if both > 0 {
        let u = left.t().dot(&aview1(&up.at_node.fixed[state].dis));
        let v = right.t().dot(&aview1(&down.at_node.fixed[state].dis));
        add(state, both, &(pi * &u * v));
      }
    }

    // A match with only one supported arm also pays for the empty path.
    // Follow runs to their first fork without enumerating site patterns.
    // At a polytomy stop at the shared profile to bound the branching work.
    let mut runs = vec![
      ((upper, edge), half, range_difference(&above, &below)),
      ((lower, edge), child_length, range_difference(&below, &above)),
    ];
    while let Some((d, distance, mut ranges)) = runs.pop() {
      if ranges.is_empty() {
        continue;
      }
      let mut inputs = self.inputs(d.0, d.1);
      let mut follow = |next: Direction, spans: Vec<_>| -> Result<(), Report> {
        if !spans.is_empty() {
          let length = fix_branch_length(partition.total_length, edge_length(self.lengths, next.1)?);
          runs.push((next, distance + length, spans));
        }
        Ok(())
      };
      match (inputs.next(), inputs.next(), inputs.next()) {
        (Some(next), None, _) => {
          follow(next, ranges)?;
          continue;
        },
        (Some(a), Some(b), None) => {
          // Each site has support here, so absence on one side implies
          // support on the other.
          let without_a = &self.side(a).missing;
          let without_b = &self.side(b).missing;
          follow(a, range_intersection_iter([&ranges, without_b].into_iter()).collect())?;
          follow(b, range_intersection_iter([&ranges, without_a].into_iter()).collect())?;
          ranges = range_difference(&range_difference(&ranges, without_a), without_b);
        },
        _ => {},
      }
      if ranges.is_empty() {
        continue;
      }
      let side = self.side(d);
      let matrix = if distance == 0.0 {
        Array2::eye(pi.len())
      } else {
        self.transition(distance)
      };
      for (state, n) in izip!(alphabet.canonical(), count(&ranges)) {
        if n > 0 {
          let prediction = pi * &matrix.t().dot(&aview1(&side.at_node.fixed[state].dis));
          add(state, n, &prediction);
        }
      }
    }

    let pendant_length = fix_branch_length(partition.total_length, edge_length(self.lengths, self.pruned)?);
    let pendant = self.transition(pendant_length);
    for (pos, state, refs) in sites.iter() {
      if range_contains(&moved.missing, pos) {
        continue;
      }
      let q = self.evidence(
        (query, self.pruned),
        refs[2].unwrap_or(state),
        pendant_length,
        &pendant,
        pos,
        score,
      )?;
      let u = self.evidence((upper, edge), refs[0].unwrap_or(state), half, &left, pos, score)?;
      let v = self.evidence((lower, edge), state, child_length, &right, pos, score)?;
      let prediction = pi * &u * v;
      score.conditional += (prediction.dot(&q) / prediction.sum()).ln();
      score.explicit += 1;
    }
    ensure!(
      score.conditional.is_finite(),
      "Invalid conditional score on edge {edge}"
    );
    Ok(())
  }
}
