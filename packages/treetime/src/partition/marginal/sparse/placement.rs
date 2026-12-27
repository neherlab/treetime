//! Fixed-length sequence score relative to the detached forest. Until the
//! pruned walk supplies these inputs, exercise the scorer only in tests.
use super::candidate_sites::{Candidate, CandidateSites};
use super::counts::{Counts, FitchCounts};
use super::layout::{Factor, Layout, group_specs};
use super::path_states::{NodeSeq, PathStates};
use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::sparse::{FixedProfiles, SparseSeqDistribution};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report, ensure};
use itertools::Itertools;
use ndarray::{Array1, Array2, aview1};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;

#[derive(Clone, Copy)]
struct Split {
  original: f64,
  upper: f64,
  lower: f64,
  pendant: f64,
}

struct Transitions<'a> {
  pi: &'a Array1<f64>,
  original: Array2<f64>,
  upper: Array2<f64>,
  lower: Array2<f64>,
  pendant: Array2<f64>,
}

impl<'a> Transitions<'a> {
  fn new(model: &'a GTR, total_length: usize, split: Split) -> Self {
    let transition = |t| model.expQt(fix_branch_length(total_length, t));
    Self {
      pi: model.pi(),
      original: transition(split.original),
      upper: transition(split.upper),
      lower: transition(split.lower),
      pendant: transition(split.pendant),
    }
  }

  // expQt has parental states in columns. The outside row includes
  // the prior. Each input scale occurs once on both sides of the ratio.
  fn row(&self, outside: &[f64], below: &[f64], detached: Option<&[f64]>) -> Result<f64, Report> {
    let a = aview1(outside);
    let b = aview1(below);
    let s = detached.map(aview1);
    let mut joined = 0.;
    let mut original = 0.;
    for j in 0..self.pi.len() {
      original += b[j] * self.original.row(j).dot(&a);
      let pendant = s.map_or(1., |s| self.pendant.column(j).dot(&s));
      joined += self.upper.row(j).dot(&a) * self.lower.column(j).dot(&b) * pendant;
    }
    let independent = s.map_or(1., |s| self.pi.dot(&s));
    let score = joined.ln() - original.ln() - independent.ln();
    ensure!(score.is_finite(), "Undefined placement likelihood ratio");
    Ok(score)
  }
}

/// The target child labels both edge messages, including substitutions
/// already listed by forward division. A covered junction can use this
/// same index because every net difference to S is made explicit.
struct Placement<'a> {
  alphabet: &'a Alphabet,
  counts: &'a FitchCounts,
  child: GraphNodeKey,
  sequence: &'a dyn NodeSeq,
  outside: &'a SparseSeqDistribution,
  below: &'a SparseSeqDistribution,
  detached: &'a SparseSeqDistribution,
  detached_missing: &'a [(usize, usize)],
  // Sorted changes to the detached root from the child, or from the
  // nearest informative ancestor where the child is unknown.
  changes: &'a [Sub],
}

impl Placement<'_> {
  fn score(
    &self,
    transitions: &Transitions<'_>,
    tree: &SparseReconstruction,
    schedule: &GraphSchedule<'_>,
    paths: &PathStates<'_>,
  ) -> Result<f64, Report> {
    let missing = self.counts.missing(self.child);
    let mut score = 0.;
    if !missing.is_empty() {
      let mut remaining = range_difference(missing, self.detached_missing);
      let mut key = self.child;
      let mut distance = 0.;
      while !remaining.is_empty() {
        // The junction is covered, so a deletion below it is neutral.
        // A gap above it disconnects S. Its independent prior then
        // cancels, as it does at an uninformative root.
        if key != self.child {
          remaining = range_difference(&remaining, &tree.partition.obs_nodes[&key].ranges.gaps);
        }
        let Some((_, parent, edge)) = tree.partition.inheritance.parent(schedule, key) else {
          break;
        };
        if key != self.child {
          distance += tree.edges.forward[&edge].branch_length;
        }
        key = parent;
        let covered = range_difference(&remaining, self.counts.missing(key));
        if !covered.is_empty() {
          let upper = if distance > 0. {
            transitions.upper.dot(&tree.gtr.expQt(distance))
          } else {
            transitions.upper.clone()
          };
          let join = transitions.pendant.dot(&upper);
          score += self.recovered(
            key,
            &paths.node(key),
            &tree.node_states[&key].profile,
            &covered,
            &join,
            transitions.pi,
          )?;
          remaining = range_difference(&remaining, &covered);
        }
      }
    }
    score += self.inherited(transitions, missing)?;
    Ok(score)
  }

  // No evidence below the old target. The lower branch integrates to
  // one. Join the ancestor posterior directly to S through the junction.
  fn recovered(
    &self,
    key: GraphNodeKey,
    sequence: &dyn NodeSeq,
    posterior: &SparseSeqDistribution,
    covered: &[(usize, usize)],
    join: &Array2<f64>,
    pi: &Array1<f64>,
  ) -> Result<f64, Report> {
    let messages = [posterior, self.detached];
    let rows = |i: usize| {
      covered.iter().flat_map(move |&(lo, hi)| {
        messages[i]
          .variable
          .in_range(lo, hi)
          .map(move |(pos, state)| Candidate::explicit(pos, state, i))
      })
    };
    let changes = self
      .changes
      .iter()
      .filter(|sub| range_contains(covered, sub.pos()))
      .map(|sub| Candidate::substitution(sub.pos(), sub.reff(), 1, sub.qry()));
    let before = |a: &Candidate, b: &Candidate| a.pos <= b.pos;
    let sites = CandidateSites::from_sorted(2, rows(0).merge_by(rows(1), before).merge_by(changes, before));
    let ratio = |a: &[f64], s: &[f64]| -> Result<f64, Report> {
      let a = aview1(a);
      let s = aview1(s);
      let score = s.dot(&join.dot(&a)).ln() - a.sum().ln() - pi.dot(&s).ln();
      ensure!(score.is_finite(), "Undefined recovered placement likelihood ratio");
      Ok(score)
    };
    let mut score = 0.;
    for (pos, state, refs) in sites.iter() {
      let a = posterior
        .profile_at(pos, state)
        .ok_or_eyre("Missing ancestor profile")?;
      let s = self
        .detached
        .profile_at(pos, refs[1].unwrap_or(state))
        .ok_or_eyre("Missing detached profile")?;
      score += ratio(a, s)?;
    }
    // The missing child factor makes even the default rows explicit
    // groups over precisely the recovered intervals.
    let inputs = [posterior, self.detached, self.below];
    let masks = [&[][..], &[][..], covered];
    let specs = group_specs(&inputs, &masks, &[]).filter(|spec| spec.factors.contains(&(2, Factor::Missing)));
    for group in self.counts.placement_groups(key, sequence, specs, &sites) {
      let (spec, counts) = group?;
      let pos = spec.ranges[0].0;
      for (state, n) in self.alphabet.canonical().zip(counts).filter(|(_, n)| *n > 0) {
        let a = posterior
          .fixed_at(pos, state)
          .ok_or_eyre("Missing shared ancestor profile")?;
        let s = self
          .detached
          .fixed_at(pos, state)
          .ok_or_eyre("Missing shared detached profile")?;
        score += n.to_f64_exact() * ratio(&a.dis, &s.dis)?;
      }
    }
    Ok(score)
  }

  fn inherited(&self, transitions: &Transitions<'_>, missing: &[(usize, usize)]) -> Result<f64, Report> {
    let messages = [self.outside, self.below, self.detached];
    let masks = [&[][..], &[][..], self.detached_missing];
    let rows = |i: usize| {
      messages[i]
        .variable
        .iter()
        .map(move |(&pos, site)| Candidate::explicit(pos, site.state, i))
    };
    let changes = self
      .changes
      .iter()
      .map(|sub| Candidate::substitution(sub.pos(), sub.reff(), 2, sub.qry()));
    let before = |a: &Candidate, b: &Candidate| a.pos <= b.pos;
    let events = rows(0)
      .merge_by(rows(1), before)
      .merge_by(rows(2).merge_by(changes, before), before);
    let sites = CandidateSites::from_sorted(3, events.filter(|event| !range_contains(missing, event.pos)));
    let specs = group_specs(&messages, &masks, missing);
    let groups = self.counts.placement_groups(self.child, self.sequence, specs, &sites);
    let layout = Layout::new(self.alphabet, self.counts.observed(self.child), &sites, groups)?;
    let mut score = 0.;
    for (pos, state, refs) in sites.iter() {
      let profile = |i: usize| {
        messages[i]
          .profile_at(pos, refs[i].unwrap_or(state))
          .ok_or_eyre("Missing explicit placement row")
      };
      let detached = (!range_contains(self.detached_missing, pos))
        .then(|| profile(2))
        .transpose()?;
      score += transitions.row(profile(0)?, profile(1)?, detached)?;
    }
    let mut shared = |counts: Counts, tables: [Option<&FixedProfiles>; 3]| -> Result<(), Report> {
      for (state, count) in self.alphabet.canonical().zip(counts).filter(|(_, n)| *n > 0) {
        let profile = |i: usize| {
          tables[i]
            .and_then(|table| table.get(state))
            .map(|row| row.dis.as_slice())
            .ok_or_eyre("Missing shared placement row")
        };
        let detached = tables[2].map(|_| profile(2)).transpose()?;
        score += count.to_f64_exact() * transitions.row(profile(0)?, profile(1)?, detached)?;
      }
      Ok(())
    };
    let defaults = layout.visit_groups(|spec, counts| {
      let mut tables = [None; 3];
      for (i, factor) in spec.factors_of(3).enumerate() {
        tables[i] = match factor {
          Factor::Default => Some(&messages[i].fixed),
          Factor::Group(group) => Some(&messages[i].partial[group].fixed),
          Factor::Missing => None,
        };
      }
      shared(counts, tables)
    })?;
    shared(defaults, messages.map(|m| Some(&m.fixed)))?;
    Ok(score)
  }
}

#[cfg(test)]
mod tests {

  use super::*;
  use crate::test_utils::{find_edge_key, find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};

  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AsciiChar;

  fn expand(sequence: &dyn NodeSeq, length: usize) -> Vec<AsciiChar> {
    let mut states = Vec::new();
    sequence.for_each_state(&[(0, length)], &mut |_, state| states.push(state));
    states
  }

  #[rstest::rstest]
  #[case::covered("ACGTACGTACGTACGT", "ACGTCCGTACGTACGA")]
  #[case::overlapping_masks("ACGTNNGTACGTACGT", "ACGTCCGTACGTACGA")]
  #[case::new_evidence("NNGTACGTNNGTACGT", "ACGTCCGTACGTACGA")]
  #[case::missing_clade("NNGTACGTNNGTACGT", "NNGTCCGTACGTACGA")]
  #[case::deletion("ACGTACGT--GTACGT", "ACGTCCGTACGTACGA")]
  fn every_split_matches_rebuilt_forest_difference(#[case] tip: &str, #[case] sibling: &str) -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let tree = "((A:0.1,B:0.1)X:0.1,C:0.1)R;";
    let data = format!(">A\n{tip}\n>B\n{sibling}\n>C\nTCGTACGTATGTACGT\n");
    let clade = "(E:0.08,F:0.13)S";
    let evidence = ">E\nACGNNNNTACTTACGA\n>F\nATGNNNNTACGTNCGT\n";
    let holder = format!("({clade}:0.2,H:0.1)U;");
    let (remaining, r) = run_sparse_marginal_with_newick(tree, &data, &model)?;
    let (independent, _) = run_sparse_marginal_with_newick(&format!("{clade};"), evidence, &model)?;
    let (_, s) = run_sparse_marginal_with_newick(&holder, &format!("{evidence}>H\nACGTACGTACGTACGT\n"), &model)?;
    let parsed = nwk_read(tree.as_bytes())?;
    let other = nwk_read(holder.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?;
    let paths = PathStates::new(&r.partition, &schedule)?;
    let other_paths = PathStates::new(&s.partition, &GraphSchedule::new(&other.graph)?)?;
    let root = find_node_key_by_name(&other.graph, &other.names, "S").unwrap();
    let stem = find_edge_key(&other.graph, &other.names, "U", "S").unwrap();
    let detached = &s.edges.backward[&stem].msg_to_parent;
    let detached_missing = s.counts.as_ref().unwrap().missing(root);
    let length = r.partition.length;
    let labels = expand(&other_paths.node(root), length);
    assert!(!detached_missing.is_empty());
    let stay = "((A:0.1,B:0.1)X:0.06,(E:0.08,F:0.13)S:0.2)J:0.04";
    let original = format!("({stay},C:0.1)R;");
    let combined = format!("{data}{evidence}");
    let (original_lh, _) = run_sparse_marginal_with_newick(&original, &combined, &model)?;
    let mut stay_budget = None;
    for (parent, name, target) in [
      ("R", "X", "(A:0.1,B:0.1)X"),
      ("X", "A", "A"),
      ("X", "B", "B"),
      ("R", "C", "C"),
    ] {
      let child = find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
      let edge = find_edge_key(&parsed.graph, &parsed.names, parent, name).unwrap();
      let sequence = paths.node(child);
      let mut states = expand(&sequence, length);
      let mut ancestor = child;
      let mut unknown = r.counts.as_ref().unwrap().missing(child).to_vec();
      while let Some((_, above, _)) = r.partition.inheritance.parent(&schedule, ancestor) {
        paths
          .node(above)
          .for_each_state(&unknown, &mut |pos, state| states[pos] = state);
        unknown = treetime_utils::interval::range_intersection::range_intersection(&[
          unknown,
          r.counts.as_ref().unwrap().missing(above).to_vec(),
        ]);
        ancestor = above;
      }
      // Only the test oracle expands the two endpoints. The walk will
      // supply these net changes directly from the traversed histories.
      let changes = states
        .iter()
        .zip(&labels)
        .enumerate()
        .filter(|(pos, (a, b))| a != b && !range_contains(detached_missing, *pos) && !range_contains(&unknown, *pos))
        .map(|(pos, (&a, &b))| Sub::new(a, pos, b))
        .collect::<Result<Vec<_>, _>>()?;
      let placement = Placement {
        alphabet: &r.partition.alphabet,
        counts: r.counts.as_ref().unwrap(),
        child,
        sequence: &sequence,
        outside: &r.edges.forward[&edge].msg_to_child,
        below: &r.edges.backward[&edge].msg_to_parent,
        detached,
        detached_missing,
        changes: &changes,
      };
      for (upper, lower, pendant) in [(0.04, 0.06, 0.2), (0., 0.1, 0.12), (0.08, 0.09, 0.03)] {
        let transitions = Transitions::new(
          &model,
          length,
          Split {
            original: 0.1,
            upper,
            lower,
            pendant,
          },
        );
        let score = placement.score(&transitions, &r, &schedule, &paths)?;
        let mut expanded = 0.;
        for (pos, &state) in states.iter().enumerate() {
          if range_contains(placement.counts.missing(child), pos) {
            if !range_contains(detached_missing, pos) && !range_contains(&unknown, pos) {
              let parent_key = find_node_key_by_name(&parsed.graph, &parsed.names, parent).unwrap();
              let posterior = r.posterior(&schedule, parent_key);
              let a = posterior.profile_at(pos, state).unwrap();
              let s = detached.profile_at(pos, labels[pos]).unwrap();
              expanded += transitions.row(a, &[1.; 4], Some(s))?;
            }
            continue;
          }
          let s = (!range_contains(detached_missing, pos)).then(|| detached.profile_at(pos, labels[pos]).unwrap());
          expanded += transitions.row(
            placement.outside.profile_at(pos, state).unwrap(),
            placement.below.profile_at(pos, state).unwrap(),
            s,
          )?;
        }
        assert!((score - expanded).abs() < 1e-10);
        let joined = tree.replace(
          &format!("{target}:0.1"),
          &format!("({target}:{lower},{clade}:{pendant})J:{upper}"),
        );
        let (rebuilt, _) = run_sparse_marginal_with_newick(&joined, &combined, &model)?;
        if joined == original {
          assert!((score + remaining + independent - original_lh).abs() < 1e-9);
          stay_budget = Some(score);
        }
        let gain = score - stay_budget.expect("the first split restores the original tree");
        assert!((gain - (rebuilt - original_lh)).abs() < 1e-9);
        let expected = rebuilt - remaining - independent;
        assert!(
          (score - expected).abs() < 1e-9,
          "{joined} scored {score}, expected {expected}"
        );
      }
    }
    Ok(())
  }

  #[test]
  fn input_scales_cancel_and_impossible_baselines_fail() -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let transitions = Transitions::new(
      &model,
      100,
      Split {
        original: 0.1,
        upper: 0.04,
        lower: 0.06,
        pendant: 0.2,
      },
    );
    let score = transitions.row(&[1., 2., 3., 4.], &[0., 1., 0., 0.], Some(&[1., 0., 1., 0.]))?;
    let scaled = transitions.row(&[3., 6., 9., 12.], &[0., 0.5, 0., 0.], Some(&[5., 0., 5., 0.]))?;
    assert!((score - scaled).abs() < 1e-12);
    let _zero_outside = transitions.row(&[0.; 4], &[1.; 4], None).unwrap_err();
    let _zero_detached = transitions.row(&[1.; 4], &[1.; 4], Some(&[0.; 4])).unwrap_err();
    Ok(())
  }
}
