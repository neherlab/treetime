//! Moves of the placement walk applied to the tree and to the sparse partitions in place.
//!
//! A move reuses the nodes and edges of the tree where it can and rewrites only what changes: the edges it joins,
//! splits or adds, from the events of the tree before it, and the observations of the nodes whose subtrees change. Its
//! work follows the events of the edges it changes and the ranges whose observations change: no sequence is built, no
//! partition is rebuilt and nothing walks the whole tree. A batch of moves that do not overlap leaves the messages to
//! one run of the passes.
//!
//! The new vertex takes the states of the upper end of the target edge, except where the target child and the subtree
//! share a state that the upper end lacks: there it takes that state, so that one event on the upper half replaces one
//! on each edge below. The pendant edge carries the difference between the vertex and the subtree.
//!
//! No edge carries an event at a position where its child has no data: such an event would count as evidence. A node
//! reads the states of its parent there, so when a move changes the states a node passes on at such positions, the
//! nodes below follow.

use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::{compose_path, sparse_alignment_groups};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::placement::Lengths;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseEdgeObs, SparseNodeState};
use crate::seq::composition::Composition;
use crate::seq::indel::{InDel, InDelKind, SplitFrom, sort_indels};
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::{range_intersection, range_intersection_iter};
use treetime_utils::interval::range_union::range_union;
use treetime_utils::make_internal_report;

/// The subtree below `pruned` attached on `target`, at the three lengths of the vertex.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Move {
  pub(crate) pruned: GraphEdgeKey,
  pub(crate) target: GraphEdgeKey,
  pub(crate) lengths: Lengths,
}

/// Where the subtree hangs before the move, which decides what the move reuses.
#[derive(Clone, Copy)]
enum Site {
  /// Below a node with one other child and a parent: the node becomes the vertex, and the edge into the other child
  /// joins the edge above, at the sum of the lengths they propagate at.
  Binary {
    above: GraphEdgeKey,
    grandparent: GraphNodeKey,
    sibling_edge: GraphEdgeKey,
  },
  /// Below a root with one other child: the other child becomes the root and the root becomes the vertex.
  Root { sibling_edge: GraphEdgeKey },
  /// Below a node with at least two other children, which stays: a new node becomes the vertex.
  Polytomy,
}

/// Moves applied one after another to the tree and to the partitions in place, whose messages the passes rebuild once
/// for all of them. Each move reads the tree as the moves before it left it.
pub(crate) struct MoveBatch {
  partitions: Vec<SparseReconstruction>,
  roots: Vec<RootCounts>,
  groups: Vec<AlignmentGroup>,
  rerooted: bool,
}

impl MoveBatch {
  pub(crate) fn new(mut partitions: Vec<SparseReconstruction>) -> Result<Self, Report> {
    for part in &mut partitions {
      part.partition.invalidate_composition();
      for (_, obs) in part.partition.obs_edges_mut() {
        if !obs.fitch_subs().is_sorted_by_key(Sub::pos) {
          let mut subs = obs.fitch_subs().to_vec();
          subs.sort_by_key(Sub::pos);
          obs.set_fitch_subs(subs);
        }
      }
    }
    let roots = partitions
      .iter()
      .map(|part| RootCounts::new(part.partition.root_sequence()))
      .collect();
    let groups = sparse_alignment_groups(&partitions)?;
    Ok(Self {
      partitions,
      roots,
      groups,
      rerooted: false,
    })
  }

  /// The partitions with their messages dropped, for the passes to rebuild.
  pub(crate) fn finish(self, graph: &mut Graph) -> Result<Vec<SparseReconstruction>, Report> {
    if self.rerooted {
      graph.build()?;
    }
    let schedule = GraphSchedule::new(graph)?;
    self
      .partitions
      .into_iter()
      .map(|part| {
        let SparseReconstruction {
          mut partition,
          gtr,
          node_states,
          layout,
          ..
        } = part;
        drop(partition.rebuild_composition(&schedule)?);
        Ok(SparseReconstruction::seeded(partition, gtr, node_states).keeping_layout(layout))
      })
      .collect()
  }

  /// Whether the move applies to the tree as the moves before it left it: both its edges are still there, the target
  /// lies outside the subtree, and attaching the subtree there changes the tree.
  pub(crate) fn applies(graph: &Graph, Move { pruned, target, .. }: Move) -> Result<bool, Report> {
    if graph.get_edge(pruned).is_none() || graph.get_edge(target).is_none() {
      return Ok(false);
    }
    if !Self::prunable(graph, pruned)? {
      return Ok(false);
    }
    let (parent, subtree) = graph.edge_endpoints(pruned)?;
    let (target_parent, _) = graph.edge_endpoints(target)?;
    let rejoined = match site(graph, parent, pruned)? {
      Site::Binary {
        above, sibling_edge, ..
      } => vec![above, sibling_edge],
      Site::Root { sibling_edge } => vec![sibling_edge],
      Site::Polytomy => vec![],
    };
    Ok(target != pruned && !rejoined.contains(&target) && !below(graph, target_parent, subtree)?)
  }

  pub(crate) fn prunable(graph: &Graph, pruned: GraphEdgeKey) -> Result<bool, Report> {
    let (parent, _) = graph.edge_endpoints(pruned)?;
    let node = graph
      .get_node(parent)
      .ok_or_else(|| make_internal_report!("Node {parent} not found"))?;
    Ok(graph.children_of(node).any(|(_, edge)| edge.key() != pruned))
  }

  /// Applies the move to the graph, the branch lengths and every partition. A move that does not apply
  /// (`fn applies()`) is an error.
  pub(crate) fn apply(&mut self, graph: &mut Graph, lengths: &mut EdgeMap<f64>, next: Move) -> Result<(), Report> {
    let Move {
      pruned,
      target,
      lengths: at,
    } = next;
    let (parent, subtree) = graph.edge_endpoints(pruned)?;
    let (target_parent, target_child) = graph.edge_endpoints(target)?;
    let site = site(graph, parent, pruned)?;
    // The edges that join, or turn around at the root, when the subtree leaves.
    let rejoined = match site {
      Site::Binary {
        above, sibling_edge, ..
      } => vec![above, sibling_edge],
      Site::Root { sibling_edge } => vec![sibling_edge],
      Site::Polytomy => vec![],
    };
    if !Self::applies(graph, next)? {
      return Err(make_internal_report!(
        "The subtree below edge {pruned} cannot move onto edge {target}"
      ));
    }
    let path = path_between(graph, target_parent, parent)?;

    // What the move rewrites is read from the tree before it.
    let changed_edges = path
      .iter()
      .map(|&(edge, _)| edge)
      .chain([pruned, target])
      .chain(rejoined.iter().copied())
      .collect_vec();
    let before = self
      .partitions
      .iter()
      .map(|part| Before::read(&part.partition, graph, site, subtree, target, &changed_edges))
      .collect::<Result<Vec<_>, Report>>()?;
    let joined = self.joined(graph, site)?;

    let length = |edge: GraphEdgeKey| {
      lengths
        .get(edge)
        .copied()
        .ok_or_else(|| make_internal_report!("Edge {edge} has no length"))
    };
    let (vertex, upper) = match site {
      Site::Binary {
        above,
        grandparent,
        sibling_edge,
      } => {
        // Each edge propagates at no less than the shortest length, and the scores of the moves join them so.
        let total_length = self.partitions.first().map_or(0, |part| part.partition.total_length);
        let summed =
          fix_branch_length(total_length, length(above)?) + fix_branch_length(total_length, length(sibling_edge)?);
        graph.reparent_edge(sibling_edge, grandparent)?;
        graph.reparent_edge(above, target_parent)?;
        graph.reparent_edge(target, parent)?;
        lengths.insert(sibling_edge, summed);
        for (part, joined) in izip!(&mut self.partitions, joined) {
          part.partition.obs_edges_mut().insert(sibling_edge, joined);
        }
        (parent, above)
      },
      Site::Root { sibling_edge } => {
        for (part, roots) in izip!(&mut self.partitions, &mut self.roots) {
          let across = part
            .partition
            .obs_edges_mut()
            .remove(sibling_edge)
            .ok_or_else(|| make_internal_report!("Edge {sibling_edge} has no observation"))?;
          apply_to_root(&mut part.partition, roots, &across);
        }
        graph.remove_edge(sibling_edge)?;
        lengths.remove(sibling_edge);
        let upper = graph.add_edge(target_parent, parent)?;
        graph.reparent_edge(target, parent)?;
        self.rerooted = true;
        (parent, upper)
      },
      Site::Polytomy => {
        let vertex = graph.add_node();
        let upper = graph.add_edge(target_parent, vertex)?;
        graph.reparent_edge(target, vertex)?;
        graph.reparent_edge(pruned, vertex)?;
        (vertex, upper)
      },
    };
    lengths.insert(upper, at.above);
    lengths.insert(target, at.below);
    lengths.insert(pruned, at.pendant);

    let graph: &Graph = graph;
    let mut touched = vec![];
    let mut pendant_identities = vec![];
    for (part, roots, before) in izip!(&mut self.partitions, &mut self.roots, before) {
      let mut editor = Editor {
        partition: &mut part.partition,
        graph,
        roots,
        pruned,
        touched: BTreeSet::from([upper, target, pruned]),
        pendant_identities: vec![],
        vertex,
        vertex_rewrites: vec![],
      };
      editor.attach(
        &Attachment {
          site,
          parent,
          vertex,
          upper,
          target,
          target_parent,
          target_child,
        },
        &before,
      )?;
      touched.push(editor.touched);
      pendant_identities.push(editor.pendant_identities);
      part.node_states.entry(vertex).or_insert_with(SparseNodeState::default);
    }
    self.normalize(&touched, pruned, &pendant_identities)
  }

  /// Below a node with one other child, the edge that joins the edge above the node and the edge into the other child,
  /// per partition, without events where the other child has no data; otherwise empty edges.
  fn joined(&self, graph: &Graph, site: Site) -> Result<Vec<SparseEdgeObs>, Report> {
    let mut joined = vec![SparseEdgeObs::default(); self.partitions.len()];
    let Site::Binary {
      above, sibling_edge, ..
    } = site
    else {
      return Ok(joined);
    };
    let (_, sibling) = graph.edge_endpoints(sibling_edge)?;
    for group in &self.groups {
      let unknown = group.layout.assemble_ranges(
        &group
          .members(&self.partitions)
          .iter()
          .map(|part| part.partition.obs_nodes()[&sibling].ranges.unknown.as_slice())
          .collect_vec(),
      )?;
      let composed = compose_path(
        group,
        &self.partitions,
        &[(above, false), (sibling_edge, false)],
        &unknown,
      )?;
      for (&index, edge) in izip!(&group.partitions, composed) {
        joined[index] = edge;
      }
    }
    Ok(joined)
  }

  /// The indels of the edges a move rewrote, in every alignment that partitions divide, assembled over the alignment
  /// and split again, so that every piece knows the indel of the alignment it belongs to: a piece that the move wrote
  /// knows none, and pieces that do and pieces that do not cannot be assembled together. Pieces in different partitions
  /// join where they meet: deletions always, as in one partition, and insertions when they are one indel by
  /// `enum Identity`. Pieces in one partition stay apart, as distinct events.
  fn normalize(
    &mut self,
    touched: &[BTreeSet<GraphEdgeKey>],
    pendant: GraphEdgeKey,
    pendant_identities: &[Vec<Identity>],
  ) -> Result<(), Report> {
    for group in &self.groups {
      if group.layout.is_whole() {
        continue;
      }
      let edges = group
        .partitions
        .iter()
        .flat_map(|&index| touched[index].iter().copied())
        .collect::<BTreeSet<_>>();
      for edge in edges {
        let mut runs: Vec<Run> = vec![];
        for (member, &index) in group.partitions.iter().enumerate() {
          let Some(obs) = self.partitions[index].partition.obs_edges().get(edge) else {
            continue;
          };
          for (number, indel) in obs.indels.iter().enumerate() {
            let identity = if edge == pendant {
              pendant_identities[index]
                .get(number)
                .copied()
                .unwrap_or(Identity::Unlinked)
            } else {
              indel
                .split_from
                .map_or(Identity::Unlinked, |split| Identity::Linked(split.index))
            };
            let mut current: Option<Run> = None;
            for (local, &state) in izip!(indel.range.0..indel.range.1, indel.seq.iter()) {
              let column = group.layout.column(member, local)?;
              match &mut current {
                Some(run) if run.range.1 == column => {
                  run.range.1 += 1;
                  run.seq.push(state);
                },
                _ => {
                  runs.extend(current.take());
                  current = Some(Run {
                    kind: indel.kind,
                    range: (column, column + 1),
                    seq: Seq::from_iter([state]),
                    member,
                    identity,
                  });
                },
              }
            }
            runs.extend(current);
          }
        }
        runs.sort_by_key(|run| (run.kind == InDelKind::Insertion, run.range));
        let mut joined: Vec<Run> = Vec::with_capacity(runs.len());
        for next in runs {
          if let Some(run) = joined.last_mut() {
            #[expect(
              clippy::suspicious_operation_groupings,
              reason = "runs join when the end of one equals the start of the next"
            )]
            let meets = run.range.1 == next.range.0 && run.kind == next.kind && run.member != next.member;
            if meets && (next.kind == InDelKind::Deletion || run.identity == next.identity) {
              run.range.1 = next.range.1;
              run.seq.extend(next.seq.iter().copied());
              run.member = next.member;
              continue;
            }
          }
          joined.push(next);
        }
        let assembled = joined
          .into_iter()
          .map(|run| InDel {
            range: run.range,
            seq: run.seq,
            kind: run.kind,
            split_from: None,
          })
          .sorted_by_key(|indel| indel.range)
          .collect_vec();
        for (&index, mut indels) in izip!(&group.partitions, group.layout.split_indels(&assembled)?) {
          sort_indels(&mut indels);
          self.partitions[index]
            .partition
            .obs_edges_mut()
            .entry(edge)
            .or_default()
            .indels = indels;
        }
      }
    }
    Ok(())
  }
}

/// A run of an indel piece over consecutive columns of the alignment.
struct Run {
  kind: InDelKind,
  range: (usize, usize),
  seq: Seq,
  member: usize,
  identity: Identity,
}

/// What a move reads from one partition before it changes the tree.
struct Before {
  /// The states of the subtree where the edges the move changes have events, which the pendant edge is built from.
  subtree_states: Vec<Stretch>,
  subtree_unknown: Vec<(usize, usize)>,
  /// Where the vertex takes the state that the target child and the subtree share.
  resolved: Vec<Resolved>,
  /// Below a node with one other child, the states the grandparent passes on where the joined edge leaves out events
  /// because the other child has no data there, at the positions where they differ from the states of that child.
  sibling_reads: Vec<Stretch>,
}

impl Before {
  fn read(
    partition: &PartitionMarginalSparse,
    graph: &Graph,
    site: Site,
    subtree: GraphNodeKey,
    target: GraphEdgeKey,
    changed_edges: &[GraphEdgeKey],
  ) -> Result<Self, Report> {
    let events = event_ranges(partition, changed_edges);
    let subtree_states = owned(partition, &read_states(partition, graph, subtree, &events)?);
    let subtree_unknown = partition.obs_nodes()[&subtree].ranges.unknown.clone();
    let resolved = resolve(partition, graph, target, &subtree_states, &subtree_unknown)?;
    let sibling_reads = match site {
      Site::Binary {
        above,
        grandparent,
        sibling_edge,
      } => {
        let (_, sibling) = graph.edge_endpoints(sibling_edge)?;
        let at = range_intersection(&[
          event_ranges(partition, &[above, sibling_edge]),
          partition.obs_nodes()[&sibling].ranges.unknown.clone(),
        ]);
        differing(partition, graph, grandparent, sibling, &at)?
      },
      Site::Root { .. } | Site::Polytomy => vec![],
    };
    Ok(Self {
      subtree_states,
      subtree_unknown,
      resolved,
      sibling_reads,
    })
  }
}

/// A position where the vertex takes the state that the target child and the subtree share, instead of the state of
/// the upper end of the target edge.
struct Resolved {
  pos: usize,
  upper: AsciiChar,
  shared: AsciiChar,
  origin: Option<Origin>,
}

/// Where the target child and the subtree share a state that the upper end of the target edge lacks: a canonical state
/// against another canonical state or a gap. A tie of three keeps the state of the upper end, and a position where the
/// subtree has no data is no evidence. Read at the events of the target edge, before the move.
fn resolve(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  target: GraphEdgeKey,
  subtree_states: &[Stretch],
  subtree_unknown: &[(usize, usize)],
) -> Result<Vec<Resolved>, Report> {
  let (upper_end, lower_end) = graph.edge_endpoints(target)?;
  let events = event_ranges(partition, &[target]);
  if events.is_empty() {
    return Ok(vec![]);
  }
  let upper_states = owned(partition, &read_states(partition, graph, upper_end, &events)?);
  let lower_states = owned(partition, &read_states(partition, graph, lower_end, &events)?);
  let alphabet = &partition.alphabet;
  let mut resolved = vec![];
  for pos in events.iter().flat_map(|&(start, end)| start..end) {
    if range_contains(subtree_unknown, pos) {
      continue;
    }
    let upper = lookup(&upper_states, pos)?.state(pos);
    let lower = lookup(&lower_states, pos)?;
    let shared = lower.state(pos);
    if shared == lookup(subtree_states, pos)?.state(pos)
      && shared != upper
      && alphabet.is_canonical(shared)
      && (alphabet.is_canonical(upper) || upper == alphabet.gap())
    {
      resolved.push(Resolved {
        pos,
        upper,
        shared,
        origin: lower.origin,
      });
    }
  }
  Ok(resolved)
}

/// The states of `from` at the positions of the ranges where they differ from the states of `to`.
fn differing(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  from: GraphNodeKey,
  to: GraphNodeKey,
  ranges: &[(usize, usize)],
) -> Result<Vec<Stretch>, Report> {
  if ranges.is_empty() {
    return Ok(vec![]);
  }
  let from_states = owned(partition, &read_states(partition, graph, from, ranges)?);
  let to_states = owned(partition, &read_states(partition, graph, to, ranges)?);
  let mut differ: Vec<Stretch> = vec![];
  for pos in ranges.iter().flat_map(|&(start, end)| start..end) {
    let state = lookup(&from_states, pos)?.state(pos);
    if state == lookup(&to_states, pos)?.state(pos) {
      continue;
    }
    match differ.last_mut() {
      Some(Stretch {
        range,
        states: States::Seq(states),
        ..
      }) if range.1 == pos => {
        range.1 += 1;
        states.push(state);
      },
      _ => differ.push(Stretch {
        range: (pos, pos + 1),
        states: States::Seq(Seq::from_iter([state])),
        origin: None,
      }),
    }
  }
  Ok(differ)
}

/// The nodes and edges of the attachment, after the move.
struct Attachment {
  site: Site,
  /// The node the subtree hung from.
  parent: GraphNodeKey,
  vertex: GraphNodeKey,
  upper: GraphEdgeKey,
  target: GraphEdgeKey,
  target_parent: GraphNodeKey,
  target_child: GraphNodeKey,
}

/// A node whose observation ranges a move changed: its ranges before, and the gaps it takes that its edges do not
/// describe yet.
struct Changed {
  node: GraphNodeKey,
  old: ObservationRanges,
  gapped: Vec<(usize, usize)>,
}

/// Rewrites one partition after the graph has moved.
struct Editor<'a> {
  partition: &'a mut PartitionMarginalSparse,
  graph: &'a Graph,
  roots: &'a mut RootCounts,
  pruned: GraphEdgeKey,
  touched: BTreeSet<GraphEdgeKey>,
  pendant_identities: Vec<Identity>,
  vertex: GraphNodeKey,
  /// Where the states of the vertex changed after it took those of the upper end of the target edge.
  vertex_rewrites: Vec<(usize, usize)>,
}

impl Editor<'_> {
  fn attach(&mut self, attachment: &Attachment, before: &Before) -> Result<(), Report> {
    let Attachment {
      site,
      parent,
      vertex,
      upper,
      target,
      target_parent,
      target_child,
    } = *attachment;
    let mut obs = self
      .partition
      .obs_nodes()
      .get(target_parent)
      .cloned()
      .ok_or_else(|| make_internal_report!("Node {target_parent} has no observation"))?;
    obs.fitch = FitchSeqDistribution::default();
    self.partition.obs_nodes_mut().insert(vertex, obs);
    self
      .partition
      .obs_edges_mut()
      .insert(upper, SparseEdgeObs::default());
    self.resolve_vertex(vertex, upper, target, &before.resolved)?;
    if let Site::Binary { sibling_edge, .. } = site {
      let (_, sibling) = self.graph.edge_endpoints(sibling_edge)?;
      self.inherit(sibling, &before.sibling_reads)?;
    }

    // The nodes whose children changed: the vertex, which its parent sees in place of the target child, and the node
    // the subtree left, which stays below a polytomy and is the grandparent below a node with one other child.
    let mut seeds = vec![(vertex, Some(self.partition.obs_nodes()[&target_child].ranges.clone()))];
    match site {
      Site::Binary { grandparent, .. } => seeds.push((grandparent, None)),
      Site::Polytomy => seeds.push((parent, None)),
      Site::Root { .. } => {},
    }
    let (_, subtree) = self.graph.edge_endpoints(self.pruned)?;
    let changed = self.refresh(seeds)?;
    for change in &changed {
      self.update_composition(change)?;
    }
    for change in changed.iter().rev() {
      self.rewrite(change)?;
    }

    let events = range_union(&[before.subtree_states.iter().map(|stretch| stretch.range).collect_vec()]);
    self.inherit_into_subtree(subtree, &events, before)?;
    let vertex_states = owned(
      self.partition,
      &read_states(self.partition, self.graph, vertex, &events)?,
    );
    let (pendant, identities) = pendant(
      &self.partition.alphabet,
      &vertex_states,
      &before.subtree_states,
      &before.subtree_unknown,
    )?;
    self.pendant_identities = identities;
    debug_assert_eq!(
      before.subtree_unknown,
      self.partition.obs_nodes()[&subtree].ranges.unknown,
      "a move does not change the subtree it moves"
    );
    self.partition.obs_edges_mut().insert(self.pruned, pendant);
    Ok(())
  }

  /// Where the subtree has no data, it reads the states of the vertex now, which differ from those it read before where
  /// the edges the move changed had events and where the states of the vertex changed since it took those of the upper
  /// end of the target edge: elsewhere both read the states of that end before the move.
  fn inherit_into_subtree(
    &mut self,
    subtree: GraphNodeKey,
    events: &[(usize, usize)],
    before: &Before,
  ) -> Result<(), Report> {
    let unknown = &before.subtree_unknown;
    let rewritten = range_union(&[std::mem::take(&mut self.vertex_rewrites)]);
    let elsewhere = range_intersection(&[range_difference(&rewritten, events), unknown.clone()]);
    let mut reads = owned(
      self.partition,
      &read_states(self.partition, self.graph, self.vertex, &elsewhere)?,
    );
    let at_events = range_intersection(&[events.to_vec(), unknown.clone()]);
    let now = owned(
      self.partition,
      &read_states(self.partition, self.graph, self.vertex, &at_events)?,
    );
    for pos in at_events.iter().flat_map(|&(start, end)| start..end) {
      let state = lookup(&now, pos)?.state(pos);
      if state != lookup(&before.subtree_states, pos)?.state(pos) {
        reads.push(Stretch {
          range: (pos, pos + 1),
          states: States::Fill(state),
          origin: None,
        });
      }
    }
    reads.sort_by_key(|stretch| stretch.range.0);
    self.inherit(subtree, &reads)
  }

  /// Moves the events that the target child and the subtree share to the upper half of the target edge.
  fn resolve_vertex(
    &mut self,
    vertex: GraphNodeKey,
    upper: GraphEdgeKey,
    target: GraphEdgeKey,
    resolved: &[Resolved],
  ) -> Result<(), Report> {
    if resolved.is_empty() {
      return Ok(());
    }
    let gap = self.partition.alphabet.gap();
    let positions = range_union(&[resolved.iter().map(|r| (r.pos, r.pos + 1)).collect_vec()]);
    self.drop_events(target, &positions);
    let mut subs = vec![];
    let mut insertions = vec![];
    let mut gained = vec![];
    for r in resolved {
      if r.upper == gap {
        push_run(&mut insertions, InDelKind::Insertion, r.pos, r.shared, r.origin);
        if let Some((last, _)) = insertions.last_mut() {
          last.split_from = r
            .origin
            .and_then(|(_, _, split)| split)
            .map(|index| SplitFrom { index, range: (0, 0) });
        }
        gained.push((r.pos, r.pos + 1));
      } else {
        subs.push(Sub::new(r.upper, r.pos, r.shared)?);
      }
    }
    let edge = self.partition.obs_edges_mut().entry(upper).or_default();
    edge.set_fitch_subs(subs);
    edge.indels = insertions.into_iter().map(|(indel, _)| indel).collect();
    self.set_gaps(vertex, &range_union(&[gained]), false);
    if let Some(obs) = self.partition.obs_nodes_mut().get_mut(vertex) {
      for r in resolved {
        obs.composition.adjust_count(r.upper, -1);
        obs.composition.adjust_count(r.shared, 1);
      }
    }
    Ok(())
  }

  /// The observation ranges of the nodes whose subtrees changed, from their children as the Fitch passes find them,
  /// deepest first so that a node follows all its changed children, and up only while they change. A node has no data
  /// where no child has, unless every child gapped there has an observed gap, a gap outside its unknown ranges, which
  /// makes the node a gap. The node above the changes keeps the leaves below it and so its ranges, which ends the walk.
  fn refresh(&mut self, seeds: Vec<(GraphNodeKey, Option<ObservationRanges>)>) -> Result<Vec<Changed>, Report> {
    let mut queue = BTreeSet::new();
    let mut seen_as = BTreeMap::new();
    for (node, reference) in seeds {
      queue.insert((Reverse(depth(self.graph, node)?), node));
      if let Some(reference) = reference {
        seen_as.insert(node, reference);
      }
    }
    let mut changed = vec![];
    while let Some((Reverse(at_depth), node)) = queue.pop_first() {
      let children = children(self.graph, node);
      if children.is_empty() {
        continue;
      }
      let obs_nodes = self.partition.obs_nodes();
      let non_char =
        range_intersection_iter(children.iter().map(|(child, _)| &obs_nodes[child].ranges.non_char)).collect_vec();
      let observed = range_union(
        &children
          .iter()
          .map(|(child, _)| {
            let ranges = &obs_nodes[child].ranges;
            range_difference(&ranges.gaps, &ranges.unknown)
          })
          .collect_vec(),
      );
      let gaps = range_intersection(&[non_char.clone(), observed]);
      let unknown = range_difference(&non_char, &gaps);
      let obs = self
        .partition
        .obs_nodes_mut()
        .get_mut(node)
        .ok_or_else(|| make_internal_report!("Node {node} has no observation"))?;
      let old = obs.ranges.clone();
      let gapped = range_difference(&gaps, &old.gaps);
      obs.ranges = ObservationRanges::new(unknown, range_union(&[old.gaps.clone(), gaps]));
      let ranges = obs.ranges.clone();
      let reference = seen_as.remove(&node).unwrap_or_else(|| old.clone());
      if ranges != old {
        changed.push(Changed { node, old, gapped });
      }
      if ranges != reference
        && let Some((above, _)) = self.graph.node_parent(node)?
      {
        queue.insert((Reverse(at_depth.saturating_sub(1)), above));
      }
    }
    Ok(changed)
  }

  /// The composition of a node whose ranges changed, by the states it gains and loses, before any state moves: where
  /// it lost its data its states count as unknown, where it gained data its states count, and where it became a gap
  /// its states count as gaps.
  fn update_composition(&mut self, change: &Changed) -> Result<(), Report> {
    let Changed { node, old, gapped } = change;
    let unknown = self.partition.obs_nodes()[node].ranges.unknown.clone();
    let lost = range_difference(&unknown, &old.unknown);
    let gained = range_difference(&old.unknown, &unknown);
    let (unknown_state, gap) = (self.partition.alphabet.unknown(), self.partition.alphabet.gap());
    let mut composition = self.partition.obs_nodes()[node].composition.clone();
    self.count_states(&mut composition, *node, &lost, -1)?;
    composition.adjust_count(unknown_state, signed(range_length(&lost))?);
    composition.adjust_count(unknown_state, -signed(range_length(&gained))?);
    self.count_states(&mut composition, *node, &gained, 1)?;
    self.count_states(&mut composition, *node, gapped, -1)?;
    composition.adjust_count(gap, signed(range_length(gapped))?);
    if let Some(obs) = self.partition.obs_nodes_mut().get_mut(node) {
      obs.composition = composition;
    }
    Ok(())
  }

  /// The states and edges below a node whose ranges changed. Where it lost its data, its edge loses its events and the
  /// node inherits the states of its parent; where it became a gap, its edge deletes the states of its parent, or the
  /// root sequence takes the gaps, and the edges below it lose their events there.
  fn rewrite(&mut self, change: &Changed) -> Result<(), Report> {
    let Changed { node, old, gapped } = change;
    let parent = self.graph.node_parent(*node)?;
    if let Some((above, edge)) = parent {
      let lost = range_difference(&self.partition.obs_nodes()[node].ranges.unknown, &old.unknown);
      let at = range_intersection(&[event_ranges(self.partition, &[edge]), lost.clone()]);
      if !at.is_empty() {
        let reads = owned(self.partition, &read_states(self.partition, self.graph, above, &at)?);
        self.drop_events(edge, &lost);
        self.inherit(*node, &reads)?;
      }
    }
    if gapped.is_empty() {
      return Ok(());
    }
    if *node == self.vertex {
      self.vertex_rewrites.extend(gapped.iter().copied());
    }
    let gap = self.partition.alphabet.gap();
    if let Some((above, edge)) = parent {
      let parent_states = owned(self.partition, &read_states(self.partition, self.graph, above, gapped)?);
      self.drop_events(edge, gapped);
      self.add_deletions(edge, deletions(&parent_states, gap));
    } else {
      for &(start, end) in gapped {
        for pos in start..end {
          write_root(self.partition, self.roots, pos, gap);
        }
      }
    }
    let reads = gapped
      .iter()
      .map(|&range| Stretch {
        range,
        states: States::Fill(gap),
        origin: None,
      })
      .collect_vec();
    self.inherit_children(*node, &reads)
  }

  /// Where a node has no data, it reads the states of its parent, and so do the nodes below it without data there:
  /// `reads` gives those states where they change. A node without data at a position takes the state as its own, a gap
  /// included, and passes it on; a node gapped there with data elsewhere below keeps its gap, and a deletion on its
  /// edge removes the state. The walk leaves out the pruned subtree, which the move rewrites on its own.
  fn inherit(&mut self, node: GraphNodeKey, reads: &[Stretch]) -> Result<(), Report> {
    self.walk_down(vec![(node, reads.to_vec())])
  }

  /// The edges below `node` where its states change to `reads`, and the nodes below them, as `fn inherit()` rewrites
  /// them.
  fn inherit_children(&mut self, node: GraphNodeKey, reads: &[Stretch]) -> Result<(), Report> {
    let mut stack = vec![];
    self.rewrite_children(node, reads, &mut stack)?;
    self.walk_down(stack)
  }

  /// `fn inherit()` for each node and its reads, and then for the nodes below them, from an explicit stack, so that
  /// the depth of the tree does not bound it.
  fn walk_down(&mut self, mut stack: Vec<(GraphNodeKey, Vec<Stretch>)>) -> Result<(), Report> {
    let gap = self.partition.alphabet.gap();
    while let Some((node, reads)) = stack.pop() {
      if reads.is_empty() {
        continue;
      }
      if node == self.vertex {
        self.vertex_rewrites.extend(reads.iter().map(|stretch| stretch.range));
      }
      let (mut gapped, mut filled) = (vec![], vec![]);
      for stretch in &reads {
        match &stretch.states {
          States::Fill(state) if *state == gap => gapped.push(stretch.range),
          States::Fill(_) => filled.push(stretch.range),
          States::Seq(states) => {
            for (pos, &state) in izip!(stretch.range.0.., states.iter()) {
              if state == gap {
                gapped.push((pos, pos + 1));
              } else {
                filled.push((pos, pos + 1));
              }
            }
          },
        }
      }
      self.set_gaps(node, &range_union(&[gapped]), true);
      self.set_gaps(node, &range_union(&[filled]), false);
      self.rewrite_children(node, &reads, &mut stack)?;
    }
    Ok(())
  }

  /// Rewrites the edges below `node` where its states change to `reads`, and pushes each child with the reads where it
  /// has no data.
  fn rewrite_children(
    &mut self,
    node: GraphNodeKey,
    reads: &[Stretch],
    stack: &mut Vec<(GraphNodeKey, Vec<Stretch>)>,
  ) -> Result<(), Report> {
    let gap = self.partition.alphabet.gap();
    let rewritten = range_union(&[reads.iter().map(|stretch| stretch.range).collect_vec()]);
    for (child, edge) in children(self.graph, node) {
      if edge == self.pruned {
        continue;
      }
      let ranges = self.partition.obs_nodes()[&child].ranges.clone();
      let with_data = range_difference(&rewritten, &ranges.non_char);
      if let Some(&(pos, _)) = with_data.first() {
        return Err(make_internal_report!(
          "Node {child} has data at position {pos}, where its parent {node} has none"
        ));
      }
      self.drop_events(edge, &rewritten);
      let gapped = restrict(reads, &range_difference(&ranges.gaps, &ranges.unknown));
      self.add_deletions(edge, deletions(&gapped, gap));
      stack.push((child, restrict(reads, &ranges.unknown)));
    }
    Ok(())
  }

  /// Removes the events of the edge inside the ranges.
  fn drop_events(&mut self, edge: GraphEdgeKey, ranges: &[(usize, usize)]) {
    if ranges.is_empty() {
      return;
    }
    let Some(obs) = self.partition.obs_edges_mut().get_mut(edge) else {
      return;
    };
    let subs = obs
      .fitch_subs()
      .iter()
      .filter(|sub| !range_contains(ranges, sub.pos()))
      .cloned()
      .collect_vec();
    obs.set_fitch_subs(subs);
    obs.indels = obs.indels.iter().flat_map(|indel| outside(indel, ranges)).collect();
    self.touched.insert(edge);
  }

  /// Adds the deletions to the indels of the edge, joining deletions that meet into one, as the Fitch passes build them.
  fn add_deletions(&mut self, edge: GraphEdgeKey, added: Vec<InDel>) {
    if added.is_empty() {
      return;
    }
    let obs = self.partition.obs_edges_mut().entry(edge).or_default();
    let mut indels = obs.indels.drain(..).chain(added).collect_vec();
    sort_indels(&mut indels);
    obs.indels = join_deletions(indels);
    self.touched.insert(edge);
  }

  /// Adds the ranges to the gaps of the node, or removes them.
  fn set_gaps(&mut self, node: GraphNodeKey, ranges: &[(usize, usize)], gapped: bool) {
    if ranges.is_empty() {
      return;
    }
    if let Some(obs) = self.partition.obs_nodes_mut().get_mut(node) {
      let gaps = if gapped {
        range_union(&[obs.ranges.gaps.clone(), ranges.to_vec()])
      } else {
        range_difference(&obs.ranges.gaps, ranges)
      };
      obs.ranges.set_gaps(gaps);
    }
  }

  /// Adds, or with a negative sign subtracts, the counts of the states of the node on the ranges.
  fn count_states(
    &self,
    composition: &mut Composition,
    node: GraphNodeKey,
    ranges: &[(usize, usize)],
    sign: isize,
  ) -> Result<(), Report> {
    if ranges.is_empty() {
      return Ok(());
    }
    for part in read_states(self.partition, self.graph, node, ranges)? {
      match part.piece {
        Piece::Fill(state) => composition.adjust_count(state, sign * signed(part.range.1 - part.range.0)?),
        Piece::Slice(states) => {
          for &state in states {
            composition.adjust_count(state, sign);
          }
        },
        Piece::Root => {
          for (state, count) in self.roots.count(self.partition.root_sequence(), part.range) {
            composition.adjust_count(state, sign * signed(count)?);
          }
        },
      }
    }
    Ok(())
  }
}

/// The edge from the vertex to the subtree: the differences of their states where the edges the move changed had
/// events, and nowhere the subtree has no data. A run of insertions breaks where the inserted states come from another
/// insertion.
fn pendant(
  alphabet: &crate::alphabet::alphabet::Alphabet,
  vertex_states: &[Stretch],
  subtree_states: &[Stretch],
  subtree_unknown: &[(usize, usize)],
) -> Result<(SparseEdgeObs, Vec<Identity>), Report> {
  let gap = alphabet.gap();
  let mut subs = vec![];
  let mut indels: Vec<(InDel, Option<Origin>)> = vec![];
  for stretch in subtree_states {
    let (start, end) = stretch.range;
    for pos in start..end {
      let to = stretch.state(pos);
      let from = lookup(vertex_states, pos)?.state(pos);
      if from == to || range_contains(subtree_unknown, pos) {
        continue;
      }
      match (from == gap, to == gap) {
        (false, false) => subs.push(Sub::new(from, pos, to)?),
        (false, true) => push_run(&mut indels, InDelKind::Deletion, pos, from, None),
        (true, false) => push_run(&mut indels, InDelKind::Insertion, pos, to, stretch.origin),
        (true, true) => {},
      }
    }
  }
  let identities = indels
    .iter()
    .map(|(_, origin)| match origin {
      Some((edge, _, split)) => Identity::From(*edge, *split),
      None => Identity::Unlinked,
    })
    .collect();
  let mut edge = SparseEdgeObs::default();
  edge.set_fitch_subs(subs);
  edge.indels = indels.into_iter().map(|(indel, _)| indel).collect();
  Ok((edge, identities))
}

/// What makes insertion pieces of one edge in different partitions of an alignment one indel when they meet. Deletions
/// that meet are one indel whatever their identities.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Identity {
  /// Pieces split from one indel of the alignment.
  Linked(usize),
  /// Pieces that know no indel of the alignment, which join where they meet, as the pieces of the passes do.
  Unlinked,
  /// Insertions on the pendant edge, by the insertion their states come from: its edge, and the indel of the
  /// alignment it was split from, if any.
  From(GraphEdgeKey, Option<usize>),
}

/// Appends the event at `pos` to the run it continues, or starts a run: deletions that meet join, insertions only when
/// their states come from the same insertion.
fn push_run(
  indels: &mut Vec<(InDel, Option<Origin>)>,
  kind: InDelKind,
  pos: usize,
  state: AsciiChar,
  origin: Option<Origin>,
) {
  match indels.last_mut() {
    Some((last, last_origin))
      if last.kind == kind && last.range.1 == pos && (kind == InDelKind::Deletion || *last_origin == origin) =>
    {
      last.range.1 += 1;
      last.seq.push(state);
    },
    _ => indels.push((
      InDel {
        range: (pos, pos + 1),
        seq: Seq::from_iter([state]),
        kind,
        split_from: None,
      },
      origin,
    )),
  }
}

/// The deletions that remove the states of the stretches, where they are not gaps.
fn deletions(stretches: &[Stretch], gap: AsciiChar) -> Vec<InDel> {
  let mut runs = vec![];
  for stretch in stretches {
    let (start, end) = stretch.range;
    match &stretch.states {
      States::Fill(state) if *state == gap => {},
      States::Fill(state) => runs.push((
        InDel {
          range: (start, end),
          seq: Seq::from_iter(std::iter::repeat_n(*state, end - start)),
          kind: InDelKind::Deletion,
          split_from: None,
        },
        None,
      )),
      States::Seq(states) => {
        for (pos, &state) in izip!(start.., states.iter()) {
          if state != gap {
            push_run(&mut runs, InDelKind::Deletion, pos, state, None);
          }
        }
      },
    }
  }
  join_deletions(runs.into_iter().map(|(indel, _)| indel).collect())
}

/// The indels, in order, with deletions that meet joined. Insertions that meet stay apart: they can be distinct.
fn join_deletions(indels: Vec<InDel>) -> Vec<InDel> {
  let mut joined: Vec<InDel> = Vec::new();
  for indel in indels {
    let (start, kind) = (indel.range.0, indel.kind);
    match joined.last_mut() {
      Some(last) if kind == InDelKind::Deletion && last.kind == kind && last.range.1 == start => {
        last.range.1 = indel.range.1;
        last.seq.extend(indel.seq.iter().copied());
      },
      _ => joined.push(indel),
    }
  }
  joined
}

/// The parts of the indel outside the ranges.
fn outside(indel: &InDel, ranges: &[(usize, usize)]) -> Vec<InDel> {
  if range_difference(&[indel.range], ranges) == [indel.range] {
    return vec![indel.clone()];
  }
  range_difference(&[indel.range], ranges)
    .into_iter()
    .map(|(start, end)| InDel {
      range: (start, end),
      seq: (&indel.seq[start - indel.range.0..end - indel.range.0]).into(),
      kind: indel.kind,
      split_from: indel.split_from,
    })
    .collect()
}

/// The ranges of the events of the edges.
fn event_ranges(partition: &PartitionMarginalSparse, edges: &[GraphEdgeKey]) -> Vec<(usize, usize)> {
  let ranges = edges
    .iter()
    .filter_map(|&edge| partition.obs_edges().get(edge))
    .flat_map(|obs| {
      obs
        .fitch_subs()
        .iter()
        .map(|sub| (sub.pos(), sub.pos() + 1))
        .chain(obs.indels.iter().map(|indel| indel.range))
    })
    .collect_vec();
  range_union(&[ranges])
}

/// An insertion that the states it gains come from: its edge, its index there, and the index of the indel of the
/// alignment it was split from, if any.
type Origin = (GraphEdgeKey, usize, Option<usize>);

/// A stretch of states of a node, borrowed from the partition.
#[derive(Clone, Copy)]
#[expect(
  variant_size_differences,
  reason = "parts live only while one read of the states is consumed, so the size of the slice costs nothing"
)]
enum Piece<'a> {
  Fill(AsciiChar),
  Slice(&'a [AsciiChar]),
  /// The states of the root sequence there.
  Root,
}

struct Part<'a> {
  range: (usize, usize),
  piece: Piece<'a>,
  origin: Option<Origin>,
}

/// The states of a node on the ranges, in order, read up the graph: each edge on the way claims the positions of its
/// events that no edge below claimed, and the root sequence gives the rest. A node without data at a position reads
/// the state its ancestors pass on, and a deletion reads as gaps. The work follows the events of the edges on the way,
/// not the length of the ranges.
fn read_states<'a>(
  partition: &'a PartitionMarginalSparse,
  graph: &Graph,
  node: GraphNodeKey,
  ranges: &[(usize, usize)],
) -> Result<Vec<Part<'a>>, Report> {
  let gap = partition.alphabet.gap();
  let mut remaining = range_union(&[ranges.to_vec()]);
  let mut parts: Vec<Part<'a>> = vec![];
  // Positions that substitutions claimed, whose insertion, if any, lies further up.
  let mut untagged: Vec<usize> = vec![];
  let mut at = node;
  while !remaining.is_empty() || !untagged.is_empty() {
    let Some((above, edge)) = graph.node_parent(at)? else {
      break;
    };
    if let Some(obs) = partition.obs_edges().get(edge) {
      for (index, indel) in obs.indels.iter().enumerate() {
        let (start, end) = indel.range;
        let deletion = indel.is_deletion();
        let origin = (!deletion).then_some((edge, index, indel.split_from.map(|split| split.index)));
        untagged.retain(|&claimed| {
          let pos = parts[claimed].range.0;
          if (start..end).contains(&pos) {
            parts[claimed].origin = origin;
            false
          } else {
            true
          }
        });
        for hit in claim(&mut remaining, indel.range) {
          parts.push(Part {
            range: hit,
            piece: if deletion {
              Piece::Fill(gap)
            } else {
              Piece::Slice(&indel.seq[hit.0 - start..hit.1 - start])
            },
            origin,
          });
        }
      }
      let subs = obs.fitch_subs();
      let mut points = vec![];
      for &(start, end) in &remaining {
        let first = subs.partition_point(|sub| sub.pos() < start);
        for sub in subs[first..].iter().take_while(|sub| sub.pos() < end) {
          untagged.push(parts.len());
          parts.push(Part {
            range: (sub.pos(), sub.pos() + 1),
            piece: Piece::Fill(sub.qry()),
            origin: None,
          });
          points.push((sub.pos(), sub.pos() + 1));
        }
      }
      if !points.is_empty() {
        remaining = range_difference(&remaining, &points);
      }
    }
    at = above;
  }
  parts.extend(remaining.into_iter().map(|range| Part {
    range,
    piece: Piece::Root,
    origin: None,
  }));
  parts.sort_unstable_by_key(|part| part.range.0);
  Ok(parts)
}

/// Removes from `remaining` its parts inside the range, and returns them.
fn claim(remaining: &mut Vec<(usize, usize)>, (start, end): (usize, usize)) -> Vec<(usize, usize)> {
  let first = remaining.partition_point(|&(_, remaining_end)| remaining_end <= start);
  let hits = remaining[first..]
    .iter()
    .take_while(|&&(remaining_start, _)| remaining_start < end)
    .map(|&(remaining_start, remaining_end)| (remaining_start.max(start), remaining_end.min(end)))
    .collect_vec();
  if !hits.is_empty() {
    *remaining = range_difference(remaining, &hits);
  }
  hits
}

/// States read from a partition and kept, for when the partition changes.
#[derive(Clone, Debug)]
enum States {
  Fill(AsciiChar),
  Seq(Seq),
}

#[derive(Clone, Debug)]
struct Stretch {
  range: (usize, usize),
  states: States,
  origin: Option<Origin>,
}

impl Stretch {
  fn state(&self, pos: usize) -> AsciiChar {
    match &self.states {
      States::Fill(state) => *state,
      States::Seq(states) => states[pos - self.range.0],
    }
  }

  fn within(&self, (start, end): (usize, usize)) -> Self {
    let range = (self.range.0.max(start), self.range.1.min(end));
    let states = match &self.states {
      States::Fill(state) => States::Fill(*state),
      States::Seq(states) => States::Seq((&states[range.0 - self.range.0..range.1 - self.range.0]).into()),
    };
    Self {
      range,
      states,
      origin: self.origin,
    }
  }
}

fn owned(partition: &PartitionMarginalSparse, parts: &[Part<'_>]) -> Vec<Stretch> {
  parts
    .iter()
    .map(|part| Stretch {
      range: part.range,
      states: match part.piece {
        Piece::Fill(state) => States::Fill(state),
        Piece::Slice(states) => States::Seq(states.into()),
        Piece::Root => States::Seq((&partition.root_sequence()[part.range.0..part.range.1]).into()),
      },
      origin: part.origin,
    })
    .collect()
}

/// The stretch that covers the position.
fn lookup(stretches: &[Stretch], pos: usize) -> Result<&Stretch, Report> {
  let index = stretches.partition_point(|stretch| stretch.range.1 <= pos);
  stretches
    .get(index)
    .filter(|stretch| stretch.range.0 <= pos)
    .ok_or_else(|| make_internal_report!("No state was read at position {pos}"))
}

/// The parts of the stretches inside the ranges.
fn restrict(stretches: &[Stretch], ranges: &[(usize, usize)]) -> Vec<Stretch> {
  let mut restricted = vec![];
  let mut first = 0;
  for stretch in stretches {
    while first < ranges.len() && ranges[first].1 <= stretch.range.0 {
      first += 1;
    }
    for &range in ranges[first..].iter().take_while(|range| range.0 < stretch.range.1) {
      restricted.push(stretch.within(range));
    }
  }
  restricted
}

fn range_length(ranges: &[(usize, usize)]) -> usize {
  ranges.iter().map(|(start, end)| end - start).sum()
}

fn signed(count: usize) -> Result<isize, Report> {
  Ok(isize::try_from(count)?)
}

/// Counts of the states of the root sequence on ranges, kept per block of sites in Fenwick trees, so that a count
/// costs the sites at the ends of a range and the logarithm of the number of blocks, whatever the length of the range.
/// The moves of a batch keep it in step with the root sequence.
struct RootCounts {
  index: AsciiTable<Option<usize>>,
  states: Vec<AsciiChar>,
  trees: Vec<Vec<usize>>,
  n_blocks: usize,
}

impl RootCounts {
  const BLOCK: usize = 64;

  fn new(sequence: &[AsciiChar]) -> Self {
    let n_blocks = sequence.len().div_ceil(Self::BLOCK);
    let mut counts = Self {
      index: AsciiTable::default(),
      states: vec![],
      trees: vec![],
      n_blocks,
    };
    for (block, chunk) in sequence.chunks(Self::BLOCK).enumerate() {
      for &state in chunk {
        let slot = counts.slot(state);
        counts.trees[slot][block + 1] += 1;
      }
    }
    for tree in &mut counts.trees {
      for node in 1..=n_blocks {
        let next = node + node.isolate_lowest_one();
        if next <= n_blocks {
          tree[next] += tree[node];
        }
      }
    }
    counts
  }

  fn slot(&mut self, state: AsciiChar) -> usize {
    if let Some(slot) = self.index[state] {
      return slot;
    }
    let slot = self.states.len();
    self.index[state] = Some(slot);
    self.states.push(state);
    self.trees.push(vec![0; self.n_blocks + 1]);
    slot
  }

  fn add(&mut self, pos: usize, state: AsciiChar, change: isize) {
    let slot = self.slot(state);
    let tree = &mut self.trees[slot];
    let mut node = pos.div_euclid(Self::BLOCK) + 1;
    while node <= self.n_blocks {
      tree[node] = tree[node].saturating_add_signed(change);
      node += node.isolate_lowest_one();
    }
  }

  fn prefix(&self, slot: usize, blocks: usize) -> usize {
    let mut sum = 0;
    let mut node = blocks;
    while node > 0 {
      sum += self.trees[slot][node];
      node -= node.isolate_lowest_one();
    }
    sum
  }

  fn count(&self, sequence: &[AsciiChar], (start, end): (usize, usize)) -> Vec<(AsciiChar, usize)> {
    let mut counts = vec![0; self.states.len()];
    let mut scan = |from: usize, to: usize| {
      for &state in &sequence[from..to] {
        if let Some(slot) = self.index[state] {
          counts[slot] += 1;
        }
      }
    };
    let first_block = start.div_ceil(Self::BLOCK);
    let last_block = end.div_euclid(Self::BLOCK);
    if first_block >= last_block {
      scan(start, end);
    } else {
      scan(start, first_block * Self::BLOCK);
      scan(last_block * Self::BLOCK, end);
      for (slot, count) in counts.iter_mut().enumerate() {
        *count += self.prefix(slot, last_block) - self.prefix(slot, first_block);
      }
    }
    izip!(self.states.iter().copied(), counts)
      .filter(|&(_, count)| count > 0)
      .collect()
  }
}

/// Writes a state of the root sequence and keeps the counts in step.
fn write_root(partition: &mut PartitionMarginalSparse, roots: &mut RootCounts, pos: usize, state: AsciiChar) {
  let old = partition.root_sequence()[pos];
  if old != state {
    roots.add(pos, old, -1);
    roots.add(pos, state, 1);
    partition.root_sequence_mut()[pos] = state;
  }
}

/// Applies the events of the edge from the root to its child to the root sequence, which becomes that of the child.
fn apply_to_root(partition: &mut PartitionMarginalSparse, roots: &mut RootCounts, edge: &SparseEdgeObs) {
  let gap = partition.alphabet.gap();
  for sub in edge.fitch_subs() {
    write_root(partition, roots, sub.pos(), sub.qry());
  }
  for indel in &edge.indels {
    for (pos, &state) in izip!(indel.range.0..indel.range.1, indel.seq.iter()) {
      write_root(partition, roots, pos, if indel.is_deletion() { gap } else { state });
    }
  }
}

/// The children of the node, with the edges into them.
fn children(graph: &Graph, node: GraphNodeKey) -> Vec<(GraphNodeKey, GraphEdgeKey)> {
  graph
    .get_node(node)
    .map(|node| {
      graph
        .children_of(node)
        .map(|(child, edge)| (child.key(), edge.key()))
        .collect_vec()
    })
    .unwrap_or_default()
}

/// The number of edges from the node up to the root.
fn depth(graph: &Graph, node: GraphNodeKey) -> Result<usize, Report> {
  let mut depth = 0;
  let mut at = node;
  while let Some((above, _)) = graph.node_parent(at)? {
    depth += 1;
    at = above;
  }
  Ok(depth)
}

/// Where the subtree below `pruned` hangs from `parent`.
fn site(graph: &Graph, parent: GraphNodeKey, pruned: GraphEdgeKey) -> Result<Site, Report> {
  let node = graph
    .get_node(parent)
    .ok_or_else(|| make_internal_report!("Node {parent} not found"))?;
  let others = graph
    .children_of(node)
    .map(|(_, edge)| edge.key())
    .filter(|&edge| edge != pruned)
    .collect_vec();
  Ok(match (graph.node_parent(parent)?, others.as_slice()) {
    (_, []) => {
      return Err(make_internal_report!(
        "Node {parent} has no other child than the pruned subtree"
      ));
    },
    (Some((grandparent, above)), &[sibling_edge]) => Site::Binary {
      above,
      grandparent,
      sibling_edge,
    },
    (None, &[sibling_edge]) => Site::Root { sibling_edge },
    _ => Site::Polytomy,
  })
}
fn path_between(graph: &Graph, from: GraphNodeKey, to: GraphNodeKey) -> Result<Vec<(GraphEdgeKey, bool)>, Report> {
  let ancestors = |node: GraphNodeKey| -> Result<Vec<(GraphNodeKey, Option<GraphEdgeKey>)>, Report> {
    let mut path = vec![];
    let mut at = Some((node, None));
    while let Some((node, edge)) = at {
      path.push((node, edge));
      at = graph.node_parent(node)?.map(|(above, edge)| (above, Some(edge)));
    }
    Ok(path)
  };
  let (up, down) = (ancestors(from)?, ancestors(to)?);
  // Both lists end at the root: from there they agree up to the last common ancestor.
  let shared = izip!(up.iter().rev(), down.iter().rev())
    .take_while(|((node, _), (other, _))| node == other)
    .count();
  if shared == 0 {
    return Err(make_internal_report!("Nodes {from} and {to} share no ancestor"));
  }
  let (common, below_common) = (up.len() - shared, down.len() - shared);
  // The edge into each node of an ancestor list is listed with the node above it.
  let upward = up[1..=common]
    .iter()
    .filter_map(|&(_, edge)| edge)
    .map(|edge| (edge, true));
  let downward = down[1..=below_common]
    .iter()
    .rev()
    .filter_map(|&(_, edge)| edge)
    .map(|edge| (edge, false));
  Ok(upward.chain(downward).collect())
}
fn below(graph: &Graph, node: GraphNodeKey, top: GraphNodeKey) -> Result<bool, Report> {
  let mut at = Some(node);
  while let Some(node) = at {
    if node == top {
      return Ok(true);
    }
    at = graph.node_parent(node)?.map(|(above, _)| above);
  }
  Ok(false)
}

#[cfg(test)]
mod tests {
  use super::{RootCounts, States, Stretch, pendant};
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rand::RngExt;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::{AsciiChar, Seq};
  use treetime_utils::sync::random::get_random_number_generator;

  /// The counts of ranges of the root sequence agree with counting the states one by one, across blocks and after
  /// changes.
  #[test]
  fn test_root_counts_count_ranges_as_the_states_do() -> Result<(), Report> {
    let mut rng = get_random_number_generator(7);
    let letters = Seq::try_from_str("ACGT-N")?;
    let mut sequence = std::iter::repeat_with(|| letters[rng.random_range(0..letters.len())])
      .take(1000)
      .collect::<Seq>();
    let mut counts = RootCounts::new(&sequence);
    for round in 0..200 {
      let pos = rng.random_range(0..sequence.len());
      let state = letters[rng.random_range(0..letters.len())];
      counts.add(pos, sequence[pos], -1);
      counts.add(pos, state, 1);
      sequence[pos] = state;
      let start = rng.random_range(0..sequence.len());
      let end = rng.random_range(start..=sequence.len());
      let mut naive = letters
        .iter()
        .map(|&letter| {
          (
            letter,
            sequence[start..end].iter().filter(|&&state| state == letter).count(),
          )
        })
        .filter(|&(_, count)| count > 0)
        .collect::<Vec<(AsciiChar, usize)>>();
      let mut counted = counts.count(&sequence, (start, end));
      naive.sort();
      counted.sort();
      assert_eq!(naive, counted, "round {round}, range {start}..{end}");
    }
    Ok(())
  }

  /// Insertions that meet on the pendant edge stay apart when their states come from different insertions, and join
  /// when they come from one.
  #[test]
  fn test_pendant_insertions_keep_their_origins() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let gap = alphabet.gap();
    let stretch = |range: (usize, usize),
                   states: &str,
                   origin: Option<(GraphEdgeKey, usize, Option<usize>)>|
     -> Result<Stretch, Report> {
      Ok(Stretch {
        range,
        states: States::Seq(Seq::try_from_str(states)?),
        origin,
      })
    };
    let vertex = [Stretch {
      range: (0, 6),
      states: States::Fill(gap),
      origin: None,
    }];
    let graph = nwk_read(&b"((A,B)C,D)E;"[..])?.graph;
    let Some((one, other)) = graph.get_edges().map(|edge| edge.key()).take(2).collect_tuple() else {
      return Err(eyre::eyre!("the tree has no two edges"));
    };
    let subtree = [
      stretch((0, 2), "AC", Some((one, 0, None)))?,
      stretch((2, 3), "G", Some((one, 0, None)))?,
      stretch((3, 6), "TTA", Some((other, 0, None)))?,
    ];
    let (edge, _) = pendant(&alphabet, &vertex, &subtree, &[])?;
    let runs = edge
      .indels
      .iter()
      .map(|indel| (indel.range, indel.seq.to_string()))
      .collect::<Vec<_>>();
    assert_eq!(vec![((0, 3), "ACG".to_owned()), ((3, 6), "TTA".to_owned())], runs);
    Ok(())
  }
}
