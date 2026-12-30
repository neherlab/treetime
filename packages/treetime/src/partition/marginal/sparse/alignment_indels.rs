use crate::partition::assembly::{AlignmentGroup, alignment_groups};
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::sparse::SparseEdgeObs;
use crate::seq::indel::{InDel, InDelKind, sort_indels};
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{EitherOrBoth, Itertools, izip};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::reroot::EdgeMergeInfo;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;

pub(crate) fn assembled_edge_indels(
  group: &AlignmentGroup,
  partitions: &[SparseReconstruction],
  edge_key: GraphEdgeKey,
) -> Result<Vec<InDel>, Report> {
  group.layout.assemble_indels(&edge_pieces(group, partitions, edge_key))
}

pub(crate) fn store_edge_indels(
  group: &AlignmentGroup,
  partitions: &mut [SparseReconstruction],
  edge_key: GraphEdgeKey,
  indels: &[InDel],
) -> Result<(), Report> {
  let pieces = group.layout.split_indels(indels)?;
  store_edge_pieces(group, partitions, edge_key, pieces);
  Ok(())
}

pub(crate) fn merge_sparse_edges(
  partitions: &mut [SparseReconstruction],
  merges: &[EdgeMergeInfo],
) -> Result<(), Report> {
  let groups = sparse_alignment_groups(partitions)?;
  for merge in merges {
    merge_edge_pair(partitions, &groups, merge)?;
  }
  Ok(())
}

pub(crate) fn sparse_alignment_groups(partitions: &[SparseReconstruction]) -> Result<Vec<AlignmentGroup>, Report> {
  alignment_groups(
    partitions
      .iter()
      .map(|partition| (partition.layout(), partition.partition.length)),
  )
}

pub(crate) fn merge_edge_pair(
  partitions: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  merge: &EdgeMergeInfo,
) -> Result<(), Report> {
  for group in groups {
    let merged = compose_edges(
      group,
      partitions,
      merge.parent_edge_key,
      merge.child_edge_key,
      &[],
      Source::Fitch,
    )?;
    for (&index, edge) in izip!(&group.partitions, merged) {
      let edges = partitions[index].partition.obs_edges_mut();
      edges.remove(merge.parent_edge_key);
      edges.remove(merge.child_edge_key);
      edges.insert(merge.merged_edge_key, edge);
    }
  }
  Ok(())
}

pub(crate) fn chain_into_child(
  group: &AlignmentGroup,
  partitions: &mut [SparseReconstruction],
  parent: GraphEdgeKey,
  child: GraphEdgeKey,
  target: GraphNodeKey,
) -> Result<(), Report> {
  let members = group.members(partitions);
  let unknown = group.layout.assemble_ranges(
    &members
      .iter()
      .map(|part| part.partition.obs_nodes()[&target].ranges.unknown.as_slice())
      .collect_vec(),
  )?;
  let merged = compose_edges(group, partitions, parent, child, &unknown, Source::Fitch)?;
  let estimated = members
    .iter()
    .all(|part| part.edges.estimates.contains_key(parent) && part.edges.estimates.contains_key(child));
  if estimated {
    let estimates = compose_edges(group, partitions, parent, child, &unknown, Source::Marginal)?;
    for (&index, estimate) in izip!(&group.partitions, estimates) {
      let (subs, indels) = estimate.into_parts();
      let edges = &mut partitions[index].edges;
      edges.estimates.insert(child, subs);
      if let Some(forward) = edges.forward.get_mut(child) {
        forward.resolved_indels = Some(indels.into_boxed_slice());
      }
    }
  }
  for (&index, edge) in izip!(&group.partitions, merged) {
    let part = &mut partitions[index];
    if !estimated {
      part.edges.estimates.remove(child);
      part.edges.forward.remove(child);
    }
    part.partition.obs_edges_mut().insert(child, edge);
  }
  Ok(())
}

fn compose_edges(
  group: &AlignmentGroup,
  partitions: &[SparseReconstruction],
  parent: GraphEdgeKey,
  child: GraphEdgeKey,
  unknown: &[(usize, usize)],
  source: Source,
) -> Result<Vec<SparseEdgeObs>, Report> {
  let merged = compose_edge_edits(
    &assembled_edge(group, partitions, parent, source)?,
    &assembled_edge(group, partitions, child, source)?,
    unknown,
  )?;
  split_edge(group, merged)
}

/// The events of the path of edges, each crossed from its parent to its child or, when marked, from its child to its
/// parent, as one edge from the first node of the path to the last, split into the partitions of the group. Changes
/// inside `unknown` are left out.
pub(crate) fn compose_path(
  group: &AlignmentGroup,
  partitions: &[SparseReconstruction],
  path: &[(GraphEdgeKey, bool)],
  unknown: &[(usize, usize)],
) -> Result<Vec<SparseEdgeObs>, Report> {
  let mut merged = SparseEdgeObs::default();
  for &(key, upward) in path {
    let mut edge = assembled_edge(group, partitions, key, Source::Fitch)?;
    if upward {
      edge.invert_fitch_subs();
      for indel in &mut edge.indels {
        indel.invert();
      }
    }
    merged = compose_edge_edits(&merged, &edge, unknown)?;
  }
  split_edge(group, merged)
}

/// The events of an edge over the alignment of the group.
fn assembled_edge(
  group: &AlignmentGroup,
  partitions: &[SparseReconstruction],
  key: GraphEdgeKey,
  source: Source,
) -> Result<SparseEdgeObs, Report> {
  let empty = SparseEdgeObs::default();
  let (subs, indels): (Vec<_>, Vec<_>) = group
    .partitions
    .iter()
    .map(|&index| {
      let part = &partitions[index];
      match source {
        Source::Fitch => {
          let obs = part.partition.obs_edges().get(key).unwrap_or(&empty);
          (obs.fitch_subs().to_vec(), obs.indels.clone())
        },
        Source::Marginal => (part.edges.estimates[&key].clone(), part.resolved_indels(key).to_vec()),
      }
    })
    .unzip();
  let mut indels = group.layout.assemble_indels(&indels)?;
  sort_indels(&mut indels);
  Ok(SparseEdgeObs::new(group.layout.assemble_substitutions(&subs)?, indels))
}

/// The events of an edge over the alignment of the group, split into its partitions.
fn split_edge(group: &AlignmentGroup, edge: SparseEdgeObs) -> Result<Vec<SparseEdgeObs>, Report> {
  let (subs, indels) = edge.into_parts();
  Ok(
    izip!(
      group.layout.split_substitutions(subs)?,
      group.layout.split_indels(&indels)?
    )
    .map(|(subs, indels)| SparseEdgeObs::new(subs, indels))
    .collect(),
  )
}

#[derive(Clone, Copy)]
enum Source {
  Fitch,
  Marginal,
}

pub(crate) fn compose_edge_edits(
  parent: &SparseEdgeObs,
  child: &SparseEdgeObs,
  unknown: &[(usize, usize)],
) -> Result<SparseEdgeObs, Report> {
  let mut merged = SparseEdgeObs::default();
  let mut subs = vec![];
  let mut last_insertion = None;
  for edits in changes(parent).merge_join_by(changes(child), |a, b| a.pos.cmp(&b.pos)) {
    let edit = match edits {
      EitherOrBoth::Left(edit) | EitherOrBoth::Right(edit) => edit,
      EitherOrBoth::Both(first, last) => Change { to: last.to, ..first },
    };
    let Change {
      pos,
      from,
      to,
      insertion,
    } = edit;
    if from == to || range_contains(unknown, pos) {
      continue;
    }
    let (kind, state) = match (from, to) {
      (Some(a), Some(b)) => {
        subs.push(Sub::new(a, pos, b)?);
        continue;
      },
      (Some(a), None) => (InDelKind::Deletion, a),
      (None, Some(b)) => (InDelKind::Insertion, b),
      (None, None) => continue,
    };
    match merged.indels.last_mut() {
      Some(last) if last.kind == kind && last.range.1 == pos && insertion == last_insertion => {
        last.range.1 += 1;
        last.seq.push(state);
      },
      _ => merged.indels.push(InDel {
        range: (pos, pos + 1),
        seq: Seq::from_iter([state]),
        kind,
        split_from: None,
      }),
    }
    last_insertion = insertion;
  }
  merged.set_fitch_subs(subs);
  Ok(merged)
}

fn changes(edge: &SparseEdgeObs) -> impl Iterator<Item = Change> {
  let subs = edge.fitch_subs().iter().map(|sub| Change {
    pos: sub.pos(),
    from: Some(sub.reff()),
    to: Some(sub.qry()),
    insertion: None,
  });
  let gaps = edge.indels.iter().flat_map(|indel| {
    let deletion = indel.is_deletion();
    indel.seq.iter().enumerate().map(move |(offset, &state)| Change {
      pos: indel.range.0 + offset,
      from: deletion.then_some(state),
      to: (!deletion).then_some(state),
      insertion: (!deletion).then_some(indel.range.0),
    })
  });
  subs.merge_by(gaps, |a, b| a.pos < b.pos)
}

struct Change {
  pos: usize,
  from: Option<AsciiChar>,
  to: Option<AsciiChar>,
  insertion: Option<usize>,
}

fn store_edge_pieces(
  group: &AlignmentGroup,
  partitions: &mut [SparseReconstruction],
  edge_key: GraphEdgeKey,
  pieces: Vec<Vec<InDel>>,
) {
  for (&index, pieces) in izip!(&group.partitions, pieces) {
    partitions[index]
      .partition
      .obs_edges_mut()
      .entry(edge_key)
      .or_default()
      .indels = pieces;
  }
}

fn edge_pieces(group: &AlignmentGroup, partitions: &[SparseReconstruction], edge_key: GraphEdgeKey) -> Vec<Vec<InDel>> {
  group
    .members(partitions)
    .into_iter()
    .map(|partition| {
      partition
        .partition
        .obs_edges()
        .get(edge_key)
        .map_or_else(Vec::new, |edge| edge.indels.clone())
    })
    .collect()
}
