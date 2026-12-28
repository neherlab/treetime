//! The stage four measurement driver: read-only searches on a fitted
//! real tree, one record per prune.
//!
//! It is a test and not a benchmark on purpose. The quantity of
//! interest is a distribution over prunes with long tails, not the
//! mean of a batch; the fit dominates any batch setup; and the walk is
//! test-only code that a bench target cannot link.
//!
//! One fit serves every cut of a run. That reuse is the read-only
//! claim, which [the locality tests](super::locality_tests) assert.
//! Each cut is walked twice: once without the counters for the time,
//! once with them for the rows, since the row census costs the same
//! order as the products it inspects.
//!
//! ```text
//! TREETIME_SPR_DATA=data/ebola/362 TREETIME_SPR_RADII=1,2,3 \
//!   TREETIME_SPR_PRUNES=64 TREETIME_SPR_OUT=/tmp/ebola.jsonl \
//!   cargo test --release -p treetime --lib -- --ignored --nocapture spr_locality
//! ```
use super::history::PartitionWalk;
use super::*;
use crate::alphabet::alphabet::Alphabet;
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::NoopCancel;
use crate::gtr::get_gtr::{JC69Params, jc69};
use crate::test_utils::{GapModel, run_sparse_gap_model};
use eyre::eyre;
use std::collections::BTreeSet;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;
use treetime_graph::schedule::GraphSchedule;
use treetime_io::fasta::fasta_read_file;
use treetime_io::nwk::nwk_read_file;
use treetime_primitives::AlignmentRecord;
use treetime_utils::cast::ToF64Exact;

// One line of the raw output, and one row of every summary below.
struct Record {
  gaps: GapModel,
  name: String,
  clade: usize,
  depth: usize,
  degree: usize,
  suppressed: bool,
  radius: usize,
  method: &'static str,
  micros: f64,
  edges: usize,
  trials: usize,
  factors: usize,
  translations: usize,
  deletion_seeds: usize,
  ancestor_edges: usize,
  frames: usize,
  masked_frames: usize,
  replaced_frames: usize,
  fallback_frames: usize,
  rows: Census,
  scratch: (usize, usize, usize),
  // Changed and recomputed positions by distance from the stay.
  by_distance: BTreeMap<usize, Census>,
  // Where the best candidate sits, and by how much it beats the stay.
  best_distance: usize,
  gain: f64,
  endpoint_gain: f64,
  incremental_gain: f64,
  better_than_stay: usize,
}

impl Record {
  fn json(&self) -> String {
    let (changed_rows, changed_sites) = self.rows.changed.by_kind();
    let (regrouped_rows, _) = self.rows.regrouped.by_kind();
    format!(
      concat!(
        r#"{{"gaps":"{:?}","name":"{}","clade":{},"depth":{},"degree":{},"suppressed":{},"radius":{},"method":"{}","#,
        r#""micros":{},"edges":{},"trials":{},"factors":{},"translations":{},"deletion_seeds":{},"#,
        r#""ancestor_edges":{},"frames":{},"masked_frames":{},"replaced_frames":{},"fallback_frames":{},"#,
        r#""fitted_rows":{},"computed_rows":{},"computed_sites":{},"changed_rows":{:?},"changed_sites":{:?},"#,
        r#""regrouped_rows":{:?},"peak_frames":{},"peak_path_subs":{},"peak_recovery":{},"#,
        r#""best_distance":{},"gain":{},"endpoint_gain":{},"incremental_gain":{},"better_than_stay":{}}}"#
      ),
      self.gaps,
      self.name,
      self.clade,
      self.depth,
      self.degree,
      self.suppressed,
      self.radius,
      self.method,
      self.micros,
      self.edges,
      self.trials,
      self.factors,
      self.translations,
      self.deletion_seeds,
      self.ancestor_edges,
      self.frames,
      self.masked_frames,
      self.replaced_frames,
      self.fallback_frames,
      self.rows.fitted.total_rows(),
      self.rows.computed.total_rows(),
      self.rows.computed.total_sites(),
      changed_rows,
      changed_sites,
      regrouped_rows,
      self.scratch.0,
      self.scratch.1,
      self.scratch.2,
      self.best_distance,
      self.gain,
      self.endpoint_gain,
      self.incremental_gain,
      self.better_than_stay,
    )
  }
}

const KINDS: [TrialKind; 5] = [
  TrialKind::Stay,
  TrialKind::Fresh,
  TrialKind::Masked,
  TrialKind::Replaced,
  TrialKind::Fallback,
];

fn env(name: &str) -> Option<String> {
  std::env::var(name).ok().filter(|value| !value.is_empty())
}

// Medians and tails, never means: one ladder path decides the maximum
// while most prunes sit far below it.
fn quantiles(values: &mut [f64]) -> (f64, f64, f64, f64) {
  values.sort_by(f64::total_cmp);
  let at = |percent: usize| values[(values.len() - 1).saturating_mul(percent).div_euclid(100)];
  (at(50), at(90), at(99), at(100))
}

fn summarize(label: &str, records: &[&Record], extract: impl Fn(&Record) -> f64) {
  if records.is_empty() {
    return;
  }
  let mut values = records.iter().map(|record| extract(record)).collect::<Vec<_>>();
  let (median, p90, p99, max) = quantiles(&mut values);
  println!("| {label} | {median:.3} | {p90:.3} | {p99:.3} | {max:.3} |");
}

// A reproducible spread of cuts: every cut up to a small tree, and
// above that a sample stratified by clade size in octaves, so sums
// over the tree can be reweighted from the sample.
fn select(sizes: &[(GraphNodeKey, usize)], budget: usize, seed: u64) -> Vec<GraphNodeKey> {
  if budget == 0 || sizes.len() <= budget {
    return sizes.iter().map(|&(key, _)| key).collect();
  }
  let mut strata: BTreeMap<u32, Vec<GraphNodeKey>> = BTreeMap::new();
  for &(key, size) in sizes {
    strata.entry(size.ilog2()).or_default().push(key);
  }
  let mut state = seed | 1;
  let mut next = move || {
    state = state
      .wrapping_mul(6_364_136_223_846_793_005)
      .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(state >> 33).unwrap_or_default()
  };
  let mut chosen = Vec::with_capacity(budget);
  while chosen.len() < budget {
    let mut taken = false;
    for keys in strata.values_mut() {
      if keys.is_empty() || chosen.len() >= budget {
        continue;
      }
      let index = next() % keys.len();
      chosen.push(keys.swap_remove(index));
      taken = true;
    }
    if !taken {
      break;
    }
  }
  chosen.sort_unstable();
  chosen
}

#[test]
#[ignore = "measurement driver: needs TREETIME_SPR_DATA and a release build"]
fn spr_locality_measurement() -> Result<(), Report> {
  let Some(dir) = env("TREETIME_SPR_DATA") else {
    println!("set TREETIME_SPR_DATA to a dataset directory holding tree.nwk and aln.fasta.xz");
    return Ok(());
  };
  // Tests run from the package directory; a relative dataset is given
  // from the repository root, as every data path in the project is.
  let dir = PathBuf::from(dir);
  let dir = if dir.is_absolute() {
    dir
  } else {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").join(dir)
  };
  let radii = env("TREETIME_SPR_RADII")
    .unwrap_or_else(|| "1,2,3".to_owned())
    .split(',')
    .map(|value| value.trim().parse::<usize>())
    .collect::<Result<Vec<_>, _>>()?;
  let budget = env("TREETIME_SPR_PRUNES").map_or(Ok(64), |value| value.parse::<usize>())?;
  let seed = env("TREETIME_SPR_SEED").map_or(Ok(0), |value| value.parse::<u64>())?;
  let methods: Vec<(&'static str, Method)> = match env("TREETIME_SPR_METHOD").as_deref() {
    Some("fresh") => vec![("fresh", Method::Fresh)],
    Some("replace") => vec![("replace", Method::Replace)],
    _ => vec![("fresh", Method::Fresh), ("replace", Method::Replace)],
  };

  let started = Instant::now();
  let alphabet = Alphabet::default();
  let parsed = nwk_read_file(dir.join("tree.nwk"))?;
  let records: Vec<AlignmentRecord> = fasta_read_file(alignment_path(&dir)?, &alphabet)?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect();
  let tips = records.len();
  let model = jc69(JC69Params::default())?;
  let gaps = match env("TREETIME_SPR_GAPS").as_deref() {
    None | Some("independent") => GapModel::Independent,
    Some("missing") => GapModel::Missing,
    Some(other) => eyre::bail!("Unknown TREETIME_SPR_GAPS {other}"),
  };
  let (log_lh, fit) = run_sparse_gap_model(
    &parsed.graph,
    &parsed.branch_lengths,
    &parsed.names,
    &records,
    model,
    gaps,
  )?;
  println!("# Gap model {gaps:?}");
  let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);
  let fits = std::slice::from_ref(&fit);
  let walk = PartitionWalk::new(fits, &schedule, &lengths, &NoopCancel)?;
  println!(
    "# {} tips, {} sites, log-lh {log_lh:.3}, fitted and prepared in {:.1} s",
    tips,
    fit.partition.length,
    started.elapsed().as_secs_f64()
  );

  // Clade sizes and depths from one postorder and one preorder pass.
  let mut clade: BTreeMap<GraphNodeKey, usize> = BTreeMap::new();
  for &key in schedule.schedule().postorder() {
    let children = schedule.children(key);
    let size = if children.is_empty() {
      1
    } else {
      children.iter().map(|&(child, _)| clade[&child]).sum()
    };
    clade.insert(key, size);
  }
  let mut depth: BTreeMap<GraphNodeKey, usize> = BTreeMap::new();
  for &key in schedule.schedule().preorder() {
    let value = schedule.parent(key).map_or(0, |(parent, _)| depth[&parent] + 1);
    depth.insert(key, value);
  }
  let cuts = schedule
    .schedule()
    .preorder()
    .iter()
    .copied()
    .filter(|&key| schedule.parent(key).is_some())
    .map(|key| (key, clade[&key]))
    .collect::<Vec<_>>();
  let cuts = select(&cuts, budget, seed);

  let mut out = env("TREETIME_SPR_OUT").map(std::fs::File::create).transpose()?;
  let mut records = Vec::new();
  let mut refused = 0;
  for key in cuts {
    let Some((fork, _)) = schedule.parent(key) else {
      continue;
    };
    for &radius in &radii {
      for &(label, method) in &methods {
        let timed = Instant::now();
        let plain = walk.score(key, radius, &NoopCancel, false, method, false);
        let micros = timed.elapsed().as_secs_f64() * 1e6;
        let (Ok(plain), Ok(scores)) = (plain, walk.score(key, radius, &NoopCancel, false, method, true)) else {
          refused += 1;
          continue;
        };
        let mut work = Work::default();
        for measured in &scores.work {
          work.merge(measured);
        }
        let counters = work.counters();
        let stay = plain.trials[0].2.split;
        let endpoint_gain = plain.trials[0].2.best() - stay;
        let best = |limit| {
          plain
            .trials
            .iter()
            .filter(|(_, d, _)| *d <= limit)
            .map(|(_, _, b)| b.best() - stay)
            .fold(0., f64::max)
        };
        let gain = best(radius);
        let incremental_gain = gain - best(radius.saturating_sub(1));
        let best_distance = plain
          .trials
          .iter()
          .filter(|(_, _, b)| b.best() - stay >= gain - search::EPS)
          .map(|(_, d, _)| *d)
          .min()
          .unwrap_or(0);
        if method == Method::Fresh && env("TREETIME_SPR_SEARCH").is_some() {
          search::calibrate(&walk, key, radius, fit.partition.total_length, &NoopCancel)?;
        }
        let record = Record {
          gaps,
          name: parsed.names[key].to_string(),
          clade: clade[&key],
          depth: depth[&key],
          degree: schedule.children(fork).len(),
          suppressed: schedule.children(fork).len() == 2,
          radius,
          method: label,
          micros,
          edges: counters.edges(),
          trials: counters.trials(),
          factors: counters.factors(),
          translations: counters.translations(),
          deletion_seeds: counters.deletion_seeds(),
          ancestor_edges: counters.ancestor_edges(),
          frames: KINDS.iter().map(|&kind| counters.frames_of(kind)).sum(),
          masked_frames: counters.frames_of(TrialKind::Masked),
          replaced_frames: counters.frames_of(TrialKind::Replaced),
          fallback_frames: counters.frames_of(TrialKind::Fallback),
          rows: counters.rows(),
          by_distance: scores.rows.clone(),
          scratch: counters.scratch(),
          endpoint_gain,
          incremental_gain,
          best_distance,
          gain,
          better_than_stay: plain
            .trials
            .iter()
            .filter(|&&(_, distance, budget)| {
              (distance > 0 || endpoint_gain > search::EPS) && budget.best() > stay + search::EPS
            })
            .count(),
        };
        if let Some(file) = &mut out {
          writeln!(file, "{}", record.json())?;
        }
        records.push(record);
      }
    }
  }
  report(&records, refused);
  Ok(())
}

fn alignment_path(dir: &Path) -> Result<PathBuf, Report> {
  for name in ["aln.fasta.xz", "aln.fasta", "aln.fasta.zst", "aln.fasta.gz"] {
    let path = dir.join(name);
    if path.exists() {
      return Ok(path);
    }
  }
  Err(eyre!("No alignment beside {}", dir.display()))
}

fn report(records: &[Record], refused: usize) {
  println!("# {} measured prunes, {refused} refused", records.len());
  for radius in records.iter().map(|record| record.radius).collect::<BTreeSet<_>>() {
    for method in ["fresh", "replace"] {
      let group = records
        .iter()
        .filter(|record| record.radius == radius && record.method == method)
        .collect::<Vec<_>>();
      if group.is_empty() {
        continue;
      }
      println!("\n## radius {radius}, {method} products, {} prunes", group.len());
      println!("| quantity per prune | median | p90 | p99 | max |");
      println!("| --- | ---: | ---: | ---: | ---: |");
      summarize("microseconds", &group, |r| r.micros);
      summarize("edges visited", &group, |r| r.edges.to_f64_exact());
      summarize("trials", &group, |r| r.trials.to_f64_exact());
      summarize("product factors", &group, |r| r.factors.to_f64_exact());
      summarize("rows recomputed", &group, |r| {
        r.rows.computed.total_rows().to_f64_exact()
      });
      summarize("rows changed", &group, |r| r.rows.changed.total_rows().to_f64_exact());
      summarize("rows regrouped", &group, |r| {
        r.rows.regrouped.total_rows().to_f64_exact()
      });
      summarize("sites recomputed", &group, |r| {
        r.rows.computed.total_sites().to_f64_exact()
      });
      summarize("sites changed", &group, |r| r.rows.changed.total_sites().to_f64_exact());
      // A position is inspected once on each side, since a row has to
      // be built where the fit lacks one and removed where the product
      // drops one. Divide by both sides so the share cannot exceed one.
      summarize("changed share of positions", &group, |r| {
        let inspected = r.rows.computed.total_sites() + r.rows.fitted.total_sites();
        if inspected == 0 {
          0.
        } else {
          r.rows.changed.total_sites().to_f64_exact() / inspected.to_f64_exact()
        }
      });
      summarize("ancestor edges", &group, |r| r.ancestor_edges.to_f64_exact());
      summarize("peak live frames", &group, |r| r.scratch.0.to_f64_exact());
      summarize("peak path substitutions", &group, |r| r.scratch.1.to_f64_exact());
      summarize("peak recovery ranges", &group, |r| r.scratch.2.to_f64_exact());
      summarize("gain over the stay", &group, |r| r.gain);
      let frames: usize = group.iter().map(|r| r.frames).sum();
      let attempted: usize = group.iter().map(|r| r.replaced_frames + r.fallback_frames).sum();
      let fallback: usize = group.iter().map(|r| r.fallback_frames).sum();
      let masked: usize = group.iter().map(|r| r.masked_frames).sum();
      let share = if frames == 0 {
        0.
      } else {
        masked.to_f64_exact() / frames.to_f64_exact()
      };
      println!(
        "\nframes {frames}, replacement attempted {attempted}, fell back {fallback}, masked {masked} ({share:.3})"
      );
      let improving = group.iter().filter(|r| r.gain > search::EPS).count();
      println!("prunes with a candidate above the stay: {improving} of {}", group.len());
      let mut distances: BTreeMap<usize, usize> = BTreeMap::new();
      for record in group.iter().filter(|r| r.gain > search::EPS) {
        *distances.entry(record.best_distance).or_default() += 1;
      }
      println!("best candidate by distance: {distances:?}");
      let mut changed: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
      for record in &group {
        for (distance, census) in &record.by_distance {
          let entry = changed.entry(*distance).or_default();
          entry.0 += census.changed.total_sites();
          entry.1 += census.computed.total_sites() + census.fitted.total_sites();
        }
      }
      println!("changed over inspected positions by distance:");
      for (distance, (changed, computed)) in changed {
        let share = if computed == 0 {
          0.
        } else {
          changed.to_f64_exact() / computed.to_f64_exact()
        };
        println!("| {distance} | {changed} | {computed} | {share:.3} |");
      }
    }
  }
}
