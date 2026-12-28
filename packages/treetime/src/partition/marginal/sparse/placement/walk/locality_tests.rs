//! Locality of the read-only walk: the work one prune does, the rows it
//! changes, and what it leaves behind. The budget tests prove the walk
//! computes the right numbers. These prove it computes them from the
//! neighborhood alone, and that the counters a measurement run reads
//! mean what their names say.
use super::*;
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::{CancelledError, NoopCancel};
use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
use std::sync::atomic::{AtomicBool, Ordering};
use treetime_graph::schedule::GraphSchedule;
use treetime_io::nwk::{NwkParse, nwk_read};

const KINDS: [TrialKind; 5] = [
  TrialKind::Stay,
  TrialKind::Fresh,
  TrialKind::Masked,
  TrialKind::Replaced,
  TrialKind::Fallback,
];

struct Stop(AtomicBool);

impl Cancel for Stop {
  fn is_cancelled(&self) -> bool {
    self.0.load(Ordering::Relaxed)
  }
}

// One fitted ordinary tree with a measuring walk over it. The walk
// borrows locals, so the body runs inside.
fn fixture<R>(
  newick: &str,
  data: &str,
  method: Method,
  body: impl FnOnce(&Walk<'_>, &NwkParse, &SparseReconstruction) -> Result<R, Report>,
) -> Result<R, Report> {
  let model = make_nonuniform_gtr()?;
  let (_, fit) = run_sparse_marginal_with_newick(newick, data, &model)?;
  let parsed = nwk_read(newick.as_bytes())?;
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let paths = PathStates::new(&fit.partition, schedule.schedule())?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let counts = fit.counts.as_ref().ok_or_eyre("Missing fitted counts")?;
  let walk = Walk {
    plan: None,
    extension: None,
    member: None,
    fit: &fit,
    schedule: &schedule,
    paths: &paths,
    counts,
    lengths: &lengths,
    cancel: &NoopCancel,
    verify: true,
    method,
    measure: true,
  };
  body(&walk, &parsed, &fit)
}

fn key_of(parsed: &NwkParse, name: &str) -> Result<GraphNodeKey, Report> {
  find_node_key_by_name(&parsed.graph, &parsed.names, name).ok_or_eyre("Unknown node")
}

// Trials as a measurement reads them, without the fitted profiles
// behind them.
fn record(trial: &Trial) -> (usize, usize, TrialKind, usize, [i64; 3]) {
  let bits = |value: Option<f64>| value.map_or(0, f64::to_bits).cast_signed();
  (
    trial.child.as_usize(),
    trial.distance,
    trial.kind,
    trial.factors,
    [
      bits(Some(trial.budget.split)),
      bits(trial.budget.at_parent),
      bits(trial.budget.at_child),
    ],
  )
}

type Record = (usize, usize, TrialKind, usize, [i64; 3]);

fn trials(walk: &Walk<'_>, detached: GraphNodeKey, radius: usize) -> Result<(Vec<Record>, Work), Report> {
  let mut seen = Vec::new();
  let work = walk.visit(detached, radius, |trial| {
    seen.push(record(&trial));
    Ok(())
  })?;
  Ok((seen, work))
}

// The same neighborhood, once on its own and once inside a tree that
// carries four times as many tips beyond the radius. Budgets differ,
// since the outside message does. The traversal may not: no term of it
// belongs to the whole tree.
const NEAR: &str = ">A\nACGTACGTACGT\n>B\nACGTTCGTACGA\n>C\nATGTACGTTCGA\n>G\nGCGTACGTACGT\n>H\nGCGTACGTTCGT\n";

#[test]
fn traversal_work_depends_only_on_the_neighborhood() -> Result<(), Report> {
  let cut = "((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2)X";
  let small = format!("(({cut}:0.1,C:0.1)P:0.1,D:0.1,E:0.1)R;");
  // D and E sit at distance two. Their children are at distance three,
  // beyond the radius below, and so are the tips under them.
  let big = format!("(({cut}:0.1,C:0.1)P:0.1,((D1:0.05,D2:0.05)D3:0.05,D4:0.1)D:0.1,(E1:0.05,E2:0.05)E:0.1)R;");
  let small_data = format!("{NEAR}>D\nGCGTCCGTATGA\n>E\nGCGTACGTACGT\n");
  let big_data =
    format!("{NEAR}>D1\nGCGTCCGTATGA\n>D2\nGCGTCCGTTTGA\n>D4\nGAGTCCGTATGA\n>E1\nGCGTACGTACGT\n>E2\nGCGTACGTACGA\n");
  let measure = |newick: &str, data: &str| -> Result<Work, Report> {
    fixture(newick, data, Method::Fresh, |walk, parsed, _| {
      Ok(trials(walk, key_of(parsed, "S")?, 2)?.1)
    })
  };
  let near = measure(&small, &small_data)?;
  let far = measure(&big, &big_data)?;
  let (near, far) = (near.counters(), far.counters());
  assert_eq!(near.edges(), far.edges());
  assert_eq!(near.trials_by_distance(), far.trials_by_distance());
  assert_eq!(near.factors(), far.factors());
  assert_eq!(near.translations(), far.translations());
  assert_eq!(near.scratch(), far.scratch());
  for kind in KINDS {
    assert_eq!(near.trials_of(kind), far.trials_of(kind), "trials of {kind:?}");
    assert_eq!(near.frames_of(kind), far.frames_of(kind), "frames of {kind:?}");
  }
  // Live frames never exceed the radius, and the path edits are those
  // of one path, not of the walk.
  let (frames, subs, _) = near.scratch();
  assert!(frames <= 2, "{frames} live frames at radius two");
  assert!(subs <= 12, "{subs} live path substitutions");
  // Every edge the walk reaches is scored once as it is crossed.
  assert!(near.edges() > 0);
  assert_eq!(near.trials(), near.edges());
  Ok(())
}

// Every fitted message, mask, count and length survives a walk that
// finishes, one that is cancelled in the middle, and one that fails.
#[test]
fn the_fit_is_unchanged_by_a_walk() -> Result<(), Report> {
  let newick = "(((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2)X:0.1,C:0.1,D:0.1)R;";
  let data = format!("{NEAR}>D\nGCGTCCGTATGA\n");
  fixture(newick, &data, Method::Replace, |walk, parsed, fit| {
    let detached = key_of(parsed, "S")?;
    let before = format!("{fit:?}");
    trials(walk, detached, 3)?;
    assert_eq!(before, format!("{fit:?}"), "a completed walk changed the fit");
    let stop = Stop(AtomicBool::new(false));
    let interrupted = Walk { cancel: &stop, ..*walk };
    let mut seen = 0;
    let err = interrupted
      .visit(detached, 3, |_| {
        seen += 1;
        stop.0.store(seen == 2, Ordering::Relaxed);
        Ok(())
      })
      .unwrap_err();
    assert!(err.is::<CancelledError>());
    assert_eq!(before, format!("{fit:?}"), "a cancelled walk changed the fit");
    let err = walk
      .visit(detached, 3, |_| Err(eyre::eyre!("consumer failed")))
      .unwrap_err();
    assert_eq!(err.to_string(), "consumer failed");
    assert_eq!(before, format!("{fit:?}"), "a failed walk changed the fit");
    Ok(())
  })
}

// Growing the radius adds trials; it changes none. The walk descends
// as it goes, so the shorter run is the subsequence of the longer one
// at its own distances, not its prefix. Cancellation keeps a prefix.
#[test]
fn a_larger_radius_only_adds_trials() -> Result<(), Report> {
  let newick = "(((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2)X:0.1,C:0.1,D:0.1)R;";
  let data = format!("{NEAR}>D\nGCGTCCGTATGA\n");
  fixture(newick, &data, Method::Fresh, |walk, parsed, _| {
    let detached = key_of(parsed, "S")?;
    let full = trials(walk, detached, 3)?.0;
    assert_eq!(full, trials(walk, detached, 3)?.0, "the walk is not deterministic");
    for radius in [0, 1, 2] {
      let short = trials(walk, detached, radius)?.0;
      let expected = full
        .iter()
        .copied()
        .filter(|&(_, distance, ..)| distance <= radius)
        .collect::<Vec<_>>();
      assert_eq!(short, expected, "radius {radius} disagrees with radius three");
    }
    let stop = Stop(AtomicBool::new(false));
    let interrupted = Walk { cancel: &stop, ..*walk };
    let mut seen = Vec::new();
    let err = interrupted
      .visit(detached, 3, |trial| {
        seen.push(record(&trial));
        stop.0.store(seen.len() == 3, Ordering::Relaxed);
        Ok(())
      })
      .unwrap_err();
    assert!(err.is::<CancelledError>());
    assert_eq!(seen, full[..3], "a cancelled walk is not a prefix");
    Ok(())
  })
}

// Cutting a subtree that observes nothing removes no evidence from the
// remaining tree, whether the fork is suppressed or kept. Every
// outgoing message must come back with the same values, and the census
// must say so: what moves is the grouping, since the unknown clade
// owns partial groups in the fit that the product has no reason to
// keep. An informative clade of the same shape changes rows in bulk.
// This is the quantity a measurement run reads to decide whether rows
// can be updated instead of rebuilt, so it has to separate the two.
#[test]
fn an_uninformative_cut_changes_no_row() -> Result<(), Report> {
  let suppressed = "((((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2)X:0.1,C:0.1)P:0.1,D:0.1,E:0.1)R;";
  let retained = "(((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2,C:0.1)X:0.1,D:0.1,E:0.1)R;";
  let head = ">A\nACGTACGTACGT\n>B\nACGTTCGTACGA\n";
  let tail = ">C\nATGTACGTTCGA\n>D\nGCGTCCGTATGA\n>E\nGCGTACGTACGT\n";
  let blind = format!("{head}>G\nNNNNNNNNNNNN\n>H\nNNNNNNNNNNNN\n{tail}");
  let seeing = format!("{head}>G\nGCGTACGTACGT\n>H\nGTGTACGTTCGT\n{tail}");
  let rows = |newick: &str, data: &str| -> Result<Census, Report> {
    fixture(newick, data, Method::Fresh, |walk, parsed, _| {
      Ok(trials(walk, key_of(parsed, "S")?, 2)?.1.counters().rows())
    })
  };
  for newick in [suppressed, retained] {
    let census = rows(newick, &blind)?;
    assert!(census.computed.total_rows() > 0, "the walk recomputed nothing");
    assert_eq!(
      (census.changed.total_rows(), census.changed.total_sites()),
      (0, 0),
      "an uninformative cut changed {:?} rows over {:?} positions",
      census.changed.by_kind().0,
      census.changed.by_kind().1
    );
    // The clade's unknown range is a group of its own in the fit. The
    // product has no such group, so every shared row is regrouped.
    assert_eq!(census.regrouped.by_kind().0[0], 0, "an explicit row was regrouped");
    assert!(census.regrouped.total_rows() > 0, "the grouping did not move");
  }
  let census = rows(suppressed, &seeing)?;
  assert!(
    census.changed.by_kind().0[0] >= census.computed.by_kind().0[0],
    "an informative cut left explicit rows untouched: {:?}",
    census.changed.by_kind()
  );
  assert!(census.changed.total_sites() > 100, "{:?}", census.changed.by_kind());
  Ok(())
}

// The two product methods agree row by row, not only on the budgets,
// and the fallback counters add up. A fit without unknowns attempts
// replacement at every frame and never falls back.
#[test]
fn both_methods_change_the_same_rows() -> Result<(), Report> {
  let newick = "((((A:0.1,B:0.1)Y:0.1,(G:0.13,H:0.08)S:0.2)X:0.1,C:0.1)P:0.1,D:0.1,E:0.1)R;";
  let data = format!("{NEAR}>D\nGCGTCCGTATGA\n>E\nGCGTACGTACGT\n");
  let run = |method| -> Result<(Vec<Record>, Work), Report> {
    fixture(newick, &data, method, |walk, parsed, _| {
      trials(walk, key_of(parsed, "S")?, 2)
    })
  };
  let (fresh_trials, fresh) = run(Method::Fresh)?;
  let (replaced_trials, replaced) = run(Method::Replace)?;
  let (fresh, replaced) = (fresh.counters(), replaced.counters());
  assert_eq!(
    fresh.rows().changed,
    replaced.rows().changed,
    "the methods changed different rows"
  );
  assert_eq!(fresh.rows().regrouped, replaced.rows().regrouped);
  assert_eq!(fresh.rows().computed, replaced.rows().computed);
  assert_eq!(fresh.edges(), replaced.edges());
  assert_eq!(
    fresh_trials.iter().map(|t| (t.0, t.1)).collect::<Vec<_>>(),
    replaced_trials.iter().map(|t| (t.0, t.1)).collect::<Vec<_>>()
  );
  // Fresh products attempt no replacement, so none can fall back.
  assert_eq!(fresh.frames_of(TrialKind::Replaced), 0);
  assert_eq!(fresh.frames_of(TrialKind::Fallback), 0);
  assert_eq!(fresh.frames_of(TrialKind::Masked), 0);
  // Every frame of the second run attempted one and kept it.
  let attempted = replaced.frames_of(TrialKind::Replaced) + replaced.frames_of(TrialKind::Fallback);
  assert_eq!(replaced.frames_of(TrialKind::Masked), 0, "a covered fit masked a frame");
  assert_eq!(attempted, fresh.frames_of(TrialKind::Fresh));
  assert_eq!(replaced.frames_of(TrialKind::Fallback), 0, "a covered fit fell back");
  // Replacement costs a factor at every binary vertex: the old outgoing
  // message, the reciprocal and the changed input against two fresh
  // inputs. Its saving appears only at high degree, as the 32-sibling
  // fixture shows.
  assert!(
    replaced.factors() > fresh.factors(),
    "replacement used {} factors against {}",
    replaced.factors(),
    fresh.factors()
  );
  Ok(())
}
