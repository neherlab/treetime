//! Path histories for an alignment split over several model partitions.
//! Compose before projecting so separated columns do not become adjacent
//! events and a split payload is never compared to a different column.
use super::super::super::alignment_indels::{assembled_edge_indels, sparse_alignment_groups};
use super::*;
use crate::partition::assembly::AlignmentGroup;
use std::sync::Arc;

#[derive(Clone, Copy)]
pub(super) struct Member<'a> {
  group: &'a AlignmentGroup,
  fits: &'a [SparseReconstruction],
  slot: usize,
  pub(super) merged: Option<&'a SparseEdgeObs>,
}

pub(super) fn shared_events(target: &[InDel], path: &[InDel]) -> Vec<InDel> {
  target
    .iter()
    .filter(|event| {
      let start = path.partition_point(|e| e.range < event.range);
      path[start..]
        .iter()
        .take_while(|e| e.range == event.range)
        .any(|e| e.kind == event.kind)
    })
    .cloned()
    .collect()
}

impl Member<'_> {
  pub(super) fn has_indels(&self, edge: GraphEdgeKey) -> bool {
    self
      .group
      .partitions
      .iter()
      .any(|&i| !self.fits[i].partition.obs_edges[&edge].indels.is_empty())
  }

  pub(super) fn shared(&self, edge: GraphEdgeKey, path: &Changes) -> Result<Vec<InDel>, Report> {
    let target = assembled_edge_indels(self.group, self.fits, edge)?;
    let net = path.whole.as_ref().ok_or_eyre("Missing alignment path")?;
    let shared = shared_events(&target, &net.indels);
    Ok(self.group.layout.split_indels(&shared)?.swap_remove(self.slot))
  }

  pub(super) fn cross(&self, path: &mut Changes, edge: GraphEdgeKey, down: bool) -> Result<(), Report> {
    let layout = &self.group.layout;
    let pieces = self
      .group
      .partitions
      .iter()
      .map(|&index| self.fits[index].partition.obs_edges[&edge].fitch_subs().to_vec())
      .collect::<Vec<_>>();
    let subs = layout.assemble_substitutions(&pieces)?;
    let mut indels = assembled_edge_indels(self.group, self.fits, edge)?;
    if subs.is_empty() && indels.is_empty() {
      return Ok(());
    }
    sort_indels(&mut indels);
    let mut step = SparseEdgeObs::new(subs, indels);
    if down {
      step.invert_fitch_subs();
      for event in &mut step.indels {
        event.invert();
      }
    }
    let net = match &path.whole {
      None => step,
      Some(tail) => compose_edge_edits(&step, tail, &[])?,
    };
    let mut subs = layout.split_substitutions(net.fitch_subs().to_vec())?;
    path.subs = subs
      .swap_remove(self.slot)
      .into_iter()
      .map(|sub| (sub.pos(), sub))
      .collect();
    path.indels = layout.split_indels(&net.indels)?.swap_remove(self.slot);
    path.whole = Some(net);
    Ok(())
  }
}

impl Budgets {
  // The best of the three representations this trial scored.
  pub(super) fn best(&self) -> f64 {
    [Some(self.split), self.at_parent, self.at_child]
      .into_iter()
      .flatten()
      .fold(f64::NEG_INFINITY, f64::max)
  }

  fn add(&mut self, other: Self) -> Result<(), Report> {
    self.split += other.split;
    for (sum, value) in [
      (&mut self.at_parent, other.at_parent),
      (&mut self.at_child, other.at_child),
    ] {
      match (sum, value) {
        (Some(sum), Some(value)) => *sum += value,
        (None, None) => {},
        _ => eyre::bail!("SPR endpoint mismatch across partitions"),
      }
    }
    Ok(())
  }
}

// Fixed-length reference. Geometry and physical lengths are shared.
// Each partition contributes its own transition model and site counts.
pub(super) struct PartitionWalk<'a> {
  fits: &'a [SparseReconstruction],
  schedule: &'a TreeSchedule<'a>,
  lengths: &'a EdgeMap<f64>,
  groups: Vec<AlignmentGroup>,
  paths: Vec<PathStates<'a>>,
  counts: Vec<Arc<FitchCounts>>,
}

pub(super) struct Scores {
  pub(super) trials: Vec<(GraphNodeKey, usize, Budgets)>,
  pub(super) work: Vec<Work>,
  // Row locality by distance from the stay, summed over partitions.
  pub(super) rows: BTreeMap<usize, Census>,
}

impl<'a> PartitionWalk<'a> {
  pub(super) fn new(
    fits: &'a [SparseReconstruction],
    schedule: &'a TreeSchedule<'a>,
    lengths: &'a EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<Self, Report> {
    ensure!(!fits.is_empty(), "SPR needs a fitted partition");
    let groups = sparse_alignment_groups(fits)?;
    let paths: Vec<_> = fits
      .iter()
      .map(|fit| PathStates::new(&fit.partition, schedule.schedule()))
      .collect::<Result<_, _>>()?;
    // Interleaving can hide a boundary between independent events
    // inside one partition's uninterrupted gap. Project event endpoints
    // once per fit and reuse each count tree that already has these cuts.
    let mut counts = fits
      .iter()
      .map(|fit| fit.counts.clone().ok_or_eyre("SPR requires fitted counts"))
      .collect::<Result<Vec<_>, _>>()?;
    // A gap inside a longer non-character run only needs separate
    // boundaries for SPR recovery. Ordinary fits keep the coarser index.
    let mut extra: Vec<Vec<usize>> = fits
      .iter()
      .map(|fit| {
        fit
          .partition
          .obs_nodes
          .values()
          .flat_map(|obs| obs.ranges.gaps.iter().copied().flat_map(<[usize; 2]>::from))
          .collect()
      })
      .collect();
    for group in groups.iter().filter(|group| !group.layout.is_whole()) {
      let mut cuts = std::collections::BTreeSet::new();
      for &key in schedule.schedule().preorder() {
        cancel.check()?;
        let Some((_, edge)) = schedule.parent(key) else {
          continue;
        };
        if group
          .partitions
          .iter()
          .all(|&i| fits[i].partition.obs_edges[&edge].indels.is_empty())
        {
          continue;
        }
        for event in assembled_edge_indels(group, fits, edge)? {
          cuts.extend(<[usize; 2]>::from(event.range));
        }
      }
      for &index in &group.partitions {
        let fit = &fits[index];
        let columns = &fit.layout().ok_or_eyre("Missing split layout")?.columns;
        extra[index].extend(cuts.iter().map(|end| columns.partition_point(|pos| pos < end)));
      }
    }
    for (index, mut cuts) in extra.into_iter().enumerate() {
      cancel.check()?;
      cuts.sort_unstable();
      cuts.dedup();
      cuts.retain(|&pos| !counts[index].has_boundary(pos));
      if !cuts.is_empty() {
        counts[index] = FitchCounts::prepare_index(
          &fits[index].partition,
          schedule.schedule(),
          &paths[index],
          None,
          cancel,
          &cuts,
        )?;
      }
    }
    Ok(Self {
      fits,
      schedule,
      lengths,
      groups,
      paths,
      counts,
    })
  }

  pub(super) fn score(
    &self,
    detached: GraphNodeKey,
    radius: usize,
    cancel: &dyn Cancel,
    verify: bool,
    method: Method,
    measure: bool,
  ) -> Result<Scores, Report> {
    self.replay(detached, radius, cancel, verify, method, measure, None)
  }

  pub(super) fn replay(
    &self,
    detached: GraphNodeKey,
    radius: usize,
    cancel: &dyn Cancel,
    verify: bool,
    method: Method,
    measure: bool,
    plan: Option<&search::Plan>,
  ) -> Result<Scores, Report> {
    let Self {
      counts,
      fits,
      schedule,
      lengths,
      groups,
      paths,
    } = self;
    let prune = Prune::new(schedule, detached)?;
    let merged = prune
      .suppressed
      .as_ref()
      .map(|cut| cut.histories(fits, groups))
      .transpose()?;
    let mut sums: Vec<(GraphNodeKey, usize, Budgets)> = Vec::new();
    let mut rows: BTreeMap<usize, Census> = BTreeMap::new();
    let mut work = Vec::with_capacity(fits.len());
    let mut first = true;
    for group in groups {
      for (slot, &index) in group.partitions.iter().enumerate() {
        cancel.check()?;
        let fit = &fits[index];
        let member = Member {
          group,
          fits,
          slot,
          merged: merged.as_ref().map(|edges| &edges[index]),
        };
        if let Some(plan) = plan {
          plan.reset();
        }
        let walk = Walk {
          plan,
          fit,
          schedule,
          lengths,
          paths: &paths[index],
          extension: None,
          member: (!group.layout.is_whole()).then_some(member),
          counts: &counts[index],
          cancel,
          verify,
          method,
          measure,
        };
        let mut n = 0;
        let measured = walk.visit(detached, radius, |trial| {
          rows.entry(trial.distance).or_default().add(&trial.rows);
          if first {
            sums.push((trial.child, trial.distance, trial.budget));
          } else {
            let (child, distance, budget) = sums.get_mut(n).ok_or_eyre("Extra partition trial")?;
            ensure!(
              (*child, *distance) == (trial.child, trial.distance),
              "SPR traversal mismatch"
            );
            budget.add(trial.budget)?;
          }
          n += 1;
          Ok(())
        })?;
        work.push(measured);
        ensure!(n == sums.len(), "Missing partition trials");
        first = false;
      }
    }
    Ok(Scores {
      trials: sums,
      work,
      rows,
    })
  }
}

#[test]
fn equal_ranges_match_by_kind() -> Result<(), Report> {
  use crate::test_utils::{deletion, insertion};
  let seq = treetime_primitives::Seq::try_from_str("AC")?;
  let path = [deletion((0, 2), seq.clone()), insertion((0, 2), seq)];
  assert_eq!(shared_events(&path, &path).len(), 2);
  Ok(())
}

#[test]
fn only_placement_indexes_gap_inside_unknown_run() -> Result<(), Report> {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::test_utils::{make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;
  let tree = "(A:0.1,B:0.1,C:0.1)R;";
  let (_, fit) =
    run_sparse_marginal_with_newick(tree, ">A\nAN--NA\n>B\nACGTAA\n>C\nAGGTAA\n", &make_nonuniform_gtr()?)?;
  let parsed = nwk_read(tree.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let walk = PartitionWalk::new(std::slice::from_ref(&fit), &schedule, &lengths, &NoopCancel)?;
  for pos in [2, 4] {
    assert!(!fit.counts.as_ref().unwrap().has_boundary(pos));
    assert!(walk.counts[0].has_boundary(pos));
  }
  Ok(())
}
