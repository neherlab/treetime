//! Reference walk for a binary cut on fully covered edges. The immutable
//! reconstruction supplies the side of each edge away from the cut. Rebuild
//! the other side from fresh inputs or replace its one changed factor.
use super::super::candidate_sites::{Candidate, CandidateSites};
use super::super::counts::FitchCounts;
use super::super::layout::{Layout, group_specs};
use super::super::message::{combine_messages, propagate_inherited};
use super::super::path_states::PathStates;
use super::{Placement, Split, Transitions};
use crate::cancel::Cancel;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::sparse::{SiteProfile, SparseSeqDistribution};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report, ensure};
use std::collections::BTreeMap;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::TreeSchedule;

// The reference is the current node. Crossing the same edge backwards
// restores the map, including substitutions that cancelled on the way out.
#[derive(Default)]
struct Changes(BTreeMap<usize, Sub>);

impl Changes {
  fn cross(&mut self, subs: &[Sub], down: bool) -> Result<(), Report> {
    for sub in subs {
      let pos = sub.pos();
      let (from, to) = if down {
        (sub.reff(), sub.qry())
      } else {
        (sub.qry(), sub.reff())
      };
      let detached = if let Some(old) = self.0.remove(&pos) {
        ensure!(old.reff() == from, "Discontinuous Fitch path at site {pos}");
        old.qry()
      } else {
        from
      };
      if to != detached {
        self.0.insert(pos, Sub::new(to, pos, detached)?);
      }
    }
    Ok(())
  }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Method {
  Fresh,
  Replace,
}

// Avoid amplification of near-zero entries. A failed check chooses a
// fresh product for the whole frame. This is a comparison threshold,
// not a guarantee that a previously folded product can be recovered.
fn reciprocal(message: &SparseSeqDistribution) -> Option<SparseSeqDistribution> {
  let unsafe_row = |row: &[f64]| row.iter().any(|&v| !v.is_finite() || v <= f64::EPSILON);
  if message
    .fixed
    .iter()
    .chain(message.partial.iter().flat_map(|g| g.fixed.iter()))
    .any(|row| unsafe_row(&row.dis))
  {
    return None;
  }
  let invert = |row: &[f64]| -> SiteProfile { row.iter().map(|v| v.recip()).collect() };
  let mut variable = VarPosMap::with_capacity(message.variable.len());
  for (&pos, site) in &message.variable {
    if unsafe_row(site.dis) {
      return None;
    }
    variable.insert(pos, site.state, &invert(site.dis));
  }
  Some(SparseSeqDistribution {
    log_lh: treetime_primitives::LogLh::new(-message.log_lh),
    variable,
    fixed: message.fixed.map_dis(|row| invert(row)),
    partial: message
      .partial
      .map_fixed(|group| group.fixed.map_dis(|row| invert(row))),
  })
}

struct Frame {
  key: GraphNodeKey,
  from: GraphEdgeKey,
  // Already propagated to key, still indexed by the edge's child.
  incoming: SparseSeqDistribution,
  inverse: Option<SparseSeqDistribution>,
  next: usize,
}

struct Input<'a> {
  message: &'a SparseSeqDistribution,
  subs: &'a [Sub],
  reverse: bool,
}

struct Walk<'a> {
  fit: &'a SparseReconstruction,
  schedule: &'a TreeSchedule<'a>,
  paths: &'a PathStates<'a>,
  counts: &'a FitchCounts,
  lengths: &'a EdgeMap<f64>,
  cancel: &'a dyn Cancel,
  verify: bool,
  method: Method,
}

// A fallback reports the method actually used even when its factor
// count happens to equal that of a successful replacement.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TrialKind {
  Stay,
  Fresh,
  Replaced,
  Fallback,
}

struct Cut {
  detached: GraphNodeKey,
  stem: GraphEdgeKey,
  changes: Changes,
  scratch: Vec<Sub>,
}

struct Step {
  node: GraphNodeKey,
  edge: GraphEdgeKey,
  down: bool,
}

impl Frame {
  fn next_step(&mut self, schedule: &TreeSchedule<'_>) -> Option<Step> {
    let parent = schedule.parent(self.key);
    loop {
      let slot = self.next;
      self.next += 1;
      let (node, edge, down) = if let (0, Some((node, edge))) = (slot, parent) {
        (node, edge, false)
      } else {
        let &(node, edge) = schedule.children(self.key).get(slot - usize::from(parent.is_some()))?;
        (node, edge, true)
      };
      if edge != self.from {
        return Some(Step { node, edge, down });
      }
    }
  }
}

struct Trial {
  kind: TrialKind,
  child: GraphNodeKey,
  distance: usize,
  budget: f64,
  // Factors in the outgoing product, excluding propagation and reindexing.
  factors: usize,
}

impl Walk<'_> {
  fn covered(&self, key: GraphNodeKey) -> Result<(), Report> {
    ensure!(
      self.counts.missing(key).is_empty(),
      "Walk requires full coverage at node {key}"
    );
    Ok(())
  }

  fn product(&self, key: GraphNodeKey, inputs: &[Input<'_>], prior: bool) -> Result<SparseSeqDistribution, Report> {
    let messages = inputs.iter().map(|input| input.message).collect::<Vec<_>>();
    let sites = CandidateSites::from_children(inputs.iter().enumerate().map(|(i, input)| {
      let subs = input.subs.iter().map(move |sub| {
        let (state, reference) = if input.reverse {
          (sub.qry(), sub.reff())
        } else {
          (sub.reff(), sub.qry())
        };
        Candidate::substitution(sub.pos(), state, i, reference)
      });
      let rows = input
        .message
        .variable
        .iter()
        .map(move |(&pos, row)| Candidate::explicit(pos, row.state, i));
      (subs, rows)
    }));
    let masks = vec![&[][..]; inputs.len()];
    let specs = group_specs(&messages, &masks, &[]);
    let groups = self.counts.groups(key, specs, |lo, hi| sites.in_range(lo, hi));
    let alphabet = &self.fit.partition.alphabet;
    let layout = Layout::new(alphabet, self.counts.observed(key), &sites, groups)?;
    combine_messages(&messages, alphabet, prior.then(|| self.fit.gtr.pi()), layout)
  }

  fn propagate(&self, message: &SparseSeqDistribution, t: f64, down: bool) -> SparseSeqDistribution {
    let mut matrix = self
      .fit
      .gtr
      .expQt(fix_branch_length(self.fit.partition.total_length, t));
    if !down {
      matrix.swap_axes(0, 1);
    }
    propagate_inherited(&matrix, message, &[])
  }

  fn frame(&self, key: GraphNodeKey, from: GraphEdgeKey, incoming: SparseSeqDistribution) -> Result<Frame, Report> {
    for &(child, _) in self.schedule.children(key) {
      self.covered(child)?;
    }
    let inverse = if self.method == Method::Fresh || self.schedule.children(key).is_empty() {
      None
    } else if self.schedule.parent(key).is_some_and(|(_, edge)| edge == from) {
      reciprocal(&self.propagate(&self.fit.edges.forward[&from].msg_to_child, self.lengths[&from], true))
    } else {
      reciprocal(&self.fit.edges.backward[&from].msg_from_child)
    };
    Ok(Frame {
      key,
      from,
      incoming,
      inverse,
      next: 0,
    })
  }

  // Exclude the destination. Only the factor on 'from' has changed.
  fn outgoing(&self, frame: &Frame, edge: GraphEdgeKey, down: bool) -> Result<(SparseSeqDistribution, usize), Report> {
    let key = frame.key;
    let parent = self.schedule.parent(key);
    if let Some(inverse) = &frame.inverse {
      // Cached outside rows are indexed by the destination child.
      // Both versions of the incoming factor use the same edge labels.
      let (cached, subs) = if down {
        (&self.fit.edges.forward[&edge].msg_to_child, self.paths.subs(edge))
      } else {
        (&self.fit.edges.backward[&edge].msg_to_parent, &[][..])
      };
      let changed = if parent.is_some_and(|(_, up)| up == frame.from) {
        &[][..]
      } else {
        self.paths.subs(frame.from)
      };
      let inputs = [
        Input {
          message: cached,
          subs,
          reverse: false,
        },
        Input {
          message: inverse,
          subs: changed,
          reverse: false,
        },
        Input {
          message: &frame.incoming,
          subs: changed,
          reverse: false,
        },
      ];
      return Ok((self.product(key, &inputs, false)?, inputs.len()));
    }
    let mut inputs = Vec::new();
    let above;
    if let Some((_, up)) = parent
      && up != edge
    {
      let message = if up == frame.from {
        &frame.incoming
      } else {
        above = self.propagate(&self.fit.edges.forward[&up].msg_to_child, self.lengths[&up], true);
        &above
      };
      inputs.push(Input {
        message,
        subs: &[],
        reverse: false,
      });
    }
    for &(_, branch) in self.schedule.children(key) {
      if branch == edge {
        continue;
      }
      let message = if branch == frame.from {
        &frame.incoming
      } else {
        &self.fit.edges.backward[&branch].msg_from_child
      };
      inputs.push(Input {
        message,
        subs: self.paths.subs(branch),
        reverse: false,
      });
    }
    Ok((self.product(key, &inputs, parent.is_none())?, inputs.len()))
  }

  fn reindex(
    &self,
    child: GraphNodeKey,
    edge: GraphEdgeKey,
    message: &SparseSeqDistribution,
  ) -> Result<SparseSeqDistribution, Report> {
    self.product(
      child,
      &[Input {
        message,
        subs: self.paths.subs(edge),
        reverse: true,
      }],
      false,
    )
  }

  fn score(
    &self,
    cut: &mut Cut,
    child: GraphNodeKey,
    split: Split,
    outside: &SparseSeqDistribution,
    below: &SparseSeqDistribution,
  ) -> Result<f64, Report> {
    // Placement recovers missing rows from the supplied tree's posteriors.
    // The fitted tree still includes S. Never enter that path until the
    // walk can supply posteriors for the pruned tree.
    ensure!(
      self.counts.missing(child).is_empty(),
      "Missing placement rows at {child} require pruned posteriors"
    );
    cut.scratch.clear();
    cut.scratch.extend(cut.changes.0.values().cloned());
    let detached_seq = self.paths.node(cut.detached);
    let placement = Placement {
      alphabet: &self.fit.partition.alphabet,
      counts: self.counts,
      child,
      sequence: &self.paths.node(child),
      outside,
      below,
      detached: &self.fit.edges.backward[&cut.stem].msg_to_parent,
      detached_missing: &[],
      junction_gaps: &[],
      changes: &cut.scratch,
      verify_against: self.verify.then_some(&detached_seq),
    };
    let transitions = Transitions::new(&self.fit.gtr, self.fit.partition.total_length, split);
    placement.score(&transitions, self.fit, self.schedule.schedule(), self.paths)
  }

  // Score in the target child's reference. On return the path is at
  // the far endpoint, ready to propagate or reverse the step.
  fn step(
    &self,
    cut: &mut Cut,
    frame: &Frame,
    step: &Step,
    distance: usize,
  ) -> Result<(Trial, SparseSeqDistribution), Report> {
    let Step { node, edge, down } = *step;
    self.covered(node)?;
    let t = self.lengths[&edge];
    let split = Split {
      original: t,
      upper: t / 2.,
      lower: t / 2.,
      pendant: self.lengths[&cut.stem],
    };
    let (product, factors) = self.outgoing(frame, edge, down)?;
    let kind = match (self.method, frame.inverse.is_some()) {
      (_, true) => TrialKind::Replaced,
      (Method::Fresh, false) => TrialKind::Fresh,
      (Method::Replace, false) => TrialKind::Fallback,
    };
    let (child, budget, message) = if down {
      cut.changes.cross(self.paths.subs(edge), true)?;
      let outside = self.reindex(node, edge, &product)?;
      let budget = self.score(
        cut,
        node,
        split,
        &outside,
        &self.fit.edges.backward[&edge].msg_to_parent,
      )?;
      (node, budget, outside)
    } else {
      let budget = self.score(
        cut,
        frame.key,
        split,
        &self.fit.edges.forward[&edge].msg_to_child,
        &product,
      )?;
      cut.changes.cross(self.paths.subs(edge), false)?;
      (frame.key, budget, product)
    };
    Ok((
      Trial {
        kind,
        child,
        distance,
        budget,
        factors,
      },
      message,
    ))
  }

  // Each side starts one edge away from the fork. Popping the initial
  // frame also undoes that edge, restoring the fork's reference.
  fn explore(
    &self,
    cut: &mut Cut,
    first: Frame,
    radius: usize,
    visit: &mut impl FnMut(Trial) -> Result<(), Report>,
  ) -> Result<(), Report> {
    let mut stack = vec![first];
    while !stack.is_empty() {
      self.cancel.check()?;
      let distance = stack.len();
      let frame = stack.last_mut().unwrap();
      let Some(step) = frame.next_step(self.schedule) else {
        let finished = stack.pop().unwrap();
        let entered_down = self
          .schedule
          .parent(finished.key)
          .is_some_and(|(_, edge)| edge == finished.from);
        cut.changes.cross(self.paths.subs(finished.from), !entered_down)?;
        continue;
      };
      let (trial, message) = self.step(cut, frame, &step, distance)?;
      visit(trial)?;
      self.cancel.check()?;
      if distance < radius {
        let incoming = self.propagate(&message, self.lengths[&step.edge], step.down);
        stack.push(self.frame(step.node, step.edge, incoming)?);
      } else {
        cut.changes.cross(self.paths.subs(step.edge), !step.down)?;
      }
    }
    Ok(())
  }

  // Emit the exact stay first. Other targets use a midpoint split and
  // the original pendant length to isolate topology from length fitting.
  fn visit(
    &self,
    detached: GraphNodeKey,
    radius: usize,
    mut visit: impl FnMut(Trial) -> Result<(), Report>,
  ) -> Result<(), Report> {
    self.cancel.check()?;
    ensure!(self.fit.partition.inheritance.is_all(), "SPR requires an ordinary tree");
    let (fork, stem) = self.schedule.parent(detached).ok_or_eyre("Cannot prune the root")?;
    let (above, upper) = self.schedule.parent(fork).ok_or_eyre("Cannot suppress the root")?;
    let siblings = self.schedule.children(fork);
    ensure!(siblings.len() == 2, "Expected a binary fork");
    let &(below, lower) = siblings
      .iter()
      .find(|(_, edge)| *edge != stem)
      .ok_or_eyre("Missing sibling")?;
    for key in [detached, fork, above, below] {
      self.covered(key)?;
    }
    let merged = self.lengths[&upper] + self.lengths[&lower];
    let pendant = self.lengths[&stem];
    let outside = self.reindex(below, lower, &self.fit.edges.forward[&upper].msg_to_child)?;
    let subtree = &self.fit.edges.backward[&lower].msg_to_parent;
    let mut changes = Changes::default();
    changes.cross(self.paths.subs(stem), false)?;
    let mut cut = Cut {
      detached,
      stem,
      changes,
      scratch: Vec::new(),
    };
    cut.changes.cross(self.paths.subs(lower), true)?;
    let stay = Split {
      original: merged,
      upper: self.lengths[&upper],
      lower: self.lengths[&lower],
      pendant,
    };
    visit(Trial {
      kind: TrialKind::Stay,
      child: below,
      distance: 0,
      factors: 0,
      budget: self.score(&mut cut, below, stay, &outside, subtree)?,
    })?;
    self.cancel.check()?;
    if radius == 0 {
      return Ok(());
    }
    let first = self.frame(below, lower, self.propagate(&outside, merged, true))?;
    self.explore(&mut cut, first, radius, &mut visit)?;

    // Feed the merged edge through the former child's reference so
    // the upper-edge substitutions still line up at the parent.
    cut.changes.cross(self.paths.subs(upper), false)?;
    let incoming = self.propagate(subtree, merged, false);
    let incoming = self.product(
      fork,
      &[Input {
        message: &incoming,
        subs: self.paths.subs(lower),
        reverse: false,
      }],
      false,
    )?;
    self.explore(&mut cut, self.frame(above, upper, incoming)?, radius, &mut visit)
  }
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::{CancelledError, NoopCancel};
  use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use std::sync::atomic::{AtomicBool, Ordering};
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;

  #[derive(Default)]
  struct Stop(AtomicBool);

  impl Cancel for Stop {
    fn is_cancelled(&self) -> bool {
      self.0.load(Ordering::Relaxed)
    }
  }

  #[test]
  fn virtual_binary_cut_matches_every_rebuilt_target() -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let detached = "(G:0.13,H:0.08)S";
    let v = "(A:0.1,B:0.1)V";
    let u = format!("({v}:0.1,W:0.1)U");
    let p = format!("({u}:0.1,D:0.1)P");
    let remaining = format!("({p}:0.1,E:0.1,F:0.1)R;");
    let original = remaining.replace(&format!("{v}:0.1"), &format!("({v}:0.06,{detached}:0.2)X:0.04"));
    let data =
      ">A\nACGTACGTACGT\n>B\nACGTTCGTACGA\n>W\nATGTACGTTCGA\n>D\nACGTAGGTTCGA\n>E\nGCGTCCGTATGA\n>F\nGCGTACGTACGT\n";
    let evidence = ">G\nGCGTACGTTCGT\n>H\nGCGTACGTTCGA\n";
    let combined = format!("{data}{evidence}");
    let (original_lh, fit) = run_sparse_marginal_with_newick(&original, &combined, &model)?;
    let forest = run_sparse_marginal_with_newick(&remaining, data, &model)?.0
      + run_sparse_marginal_with_newick(&format!("{detached};"), evidence, &model)?.0;
    let parsed = nwk_read(original.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
    let walk = Walk {
      fit: &fit,
      schedule: &schedule,
      paths: &paths,
      counts: fit.counts.as_ref().unwrap(),
      lengths: &lengths,
      cancel: &NoopCancel,
      verify: true,
      method: Method::Fresh,
    };
    let targets = [
      ("V", v, 0),
      ("A", "A", 1),
      ("B", "B", 1),
      ("W", "W", 1),
      ("U", u.as_str(), 1),
      ("D", "D", 2),
      ("P", p.as_str(), 2),
      ("E", "E", 3),
      ("F", "F", 3),
    ];
    let mut expected = Vec::new();
    for (name, target, distance) in targets {
      let rebuilt = if distance == 0 {
        original_lh
      } else {
        let joined = remaining.replace(
          &format!("{target}:0.1"),
          &format!("({target}:0.05,{detached}:0.2)J:0.05"),
        );
        run_sparse_marginal_with_newick(&joined, &combined, &model)?.0
      };
      expected.push((key(name), distance, rebuilt - forest));
    }
    let stop = Stop::default();
    let interrupted = Walk { cancel: &stop, ..walk };
    let mut visited = 0;
    let err = interrupted
      .visit(key("S"), 3, |_| {
        visited += 1;
        stop.0.store(visited == 2, Ordering::Relaxed);
        Ok(())
      })
      .unwrap_err();
    assert!(err.is::<CancelledError>());
    assert_eq!(visited, 2);
    // Reuse the same fitted inputs after cancellation and after every
    // rejection. A radius cutoff must also undo the last crossed edge.
    for method in [Method::Fresh, Method::Replace] {
      let walk = Walk { method, ..walk };
      for radius in [3, 0, 1, 2, 3] {
        let mut pending = expected
          .iter()
          .copied()
          .filter(|(_, d, _)| *d <= radius)
          .collect::<Vec<_>>();
        let mut first = true;
        walk.visit(key("S"), radius, |trial| {
          assert_eq!(trial.kind == TrialKind::Stay, first);
          if first {
            assert_eq!(trial.child, key("V"));
            first = false;
          }
          let index = pending
            .iter()
            .position(|(child, _, _)| *child == trial.child)
            .expect("unexpected or duplicate target");
          let (_, distance, budget) = pending.swap_remove(index);
          assert_eq!(trial.distance, distance);
          assert!(
            (trial.budget - budget).abs() < 1e-9,
            "target {} scored {} expected {budget}",
            &parsed.names[trial.child],
            trial.budget
          );
          Ok(())
        })?;
        assert!(pending.is_empty());
      }
    }
    Ok(())
  }

  #[test]
  fn wide_root_reuses_the_changed_factor() -> Result<(), Report> {
    use std::fmt::Write;
    let mut tree = String::from("((A:0.2,S:0.3)X:0.2");
    let mut data = String::from(">A\nAAAA\n>S\nCAAA\n");
    for i in 0..32 {
      write!(tree, ",T{i}:0.8")?;
      writeln!(data, ">T{i}\n{}", ["ACGT", "CGTA", "GTAC", "TACG"][i % 4])?;
    }
    tree.push_str(")R;");
    let model = make_nonuniform_gtr()?;
    let (_, fit) = run_sparse_marginal_with_newick(&tree, &data, &model)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let paths = PathStates::new(&fit.partition, schedule.schedule())?;
    let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
    let key = find_node_key_by_name(&parsed.graph, &parsed.names, "S").unwrap();
    let run = |fit: &SparseReconstruction, method| -> Result<Vec<Trial>, Report> {
      let walk = Walk {
        fit,
        schedule: &schedule,
        paths: &paths,
        counts: fit.counts.as_ref().unwrap(),
        lengths: &lengths,
        cancel: &NoopCancel,
        verify: false,
        method,
      };
      let mut trials = Vec::new();
      walk.visit(key, 1, |trial| {
        trials.push(trial);
        Ok(())
      })?;
      Ok(trials)
    };
    let fresh = run(&fit, Method::Fresh)?;
    let replace = run(&fit, Method::Replace)?;
    assert_eq!(fresh.len(), 33);
    assert_eq!(fresh.len(), replace.len());
    for (a, b) in fresh.iter().zip(&replace) {
      assert_eq!(a.child, b.child);
      assert!((a.budget - b.budget).abs() < 1e-9, "{} vs {}", a.budget, b.budget);
    }
    assert_eq!(fresh.iter().map(|t| t.factors).sum::<usize>(), 32 * 32);
    assert_eq!(replace.iter().map(|t| t.factors).sum::<usize>(), 3 * 32);
    assert!(fresh[1..].iter().all(|t| t.kind == TrialKind::Fresh));
    assert!(replace[1..].iter().all(|t| t.kind == TrialKind::Replaced));

    // Rescaling a single old row preserves its likelihood ratios. The
    // reciprocal guard must route *every* sibling through fresh products.
    let mut tiny = fit.clone();
    let (fork, _) = schedule.parent(key).unwrap();
    let (_, upper) = schedule.parent(fork).unwrap();
    let old = &mut tiny.edges.backward.get_mut(upper).unwrap().msg_from_child;
    let (&pos, row) = old.variable.iter().next().expect("A and S differ");
    let scaled: SiteProfile = row.dis.iter().map(|v| v * 1e-30).collect();
    old.variable.insert(pos, row.state, &scaled);
    let fallback = run(&tiny, Method::Replace)?;
    assert_eq!(fallback.len(), fresh.len());
    assert_eq!(fallback[0].kind, TrialKind::Stay);
    for (actual, expected) in fallback[1..].iter().zip(&fresh[1..]) {
      assert_eq!(actual.kind, TrialKind::Fallback);
      assert_eq!(actual.child, expected.child);
      assert_eq!(actual.factors, expected.factors);
      assert!((actual.budget - expected.budget).abs() < 1e-12);
    }
    Ok(())
  }
}
