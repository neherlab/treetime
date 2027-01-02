//! Measurements of SPR rounds on real data, see `kb/reports/2026-12-29-spr-rounds.md`. Ignored: they need a directory
//! with a tree whose branch lengths are optimised (`opt_pars.nwk`) and its alignment (`aln.fa`), given as `SPR_DIR`.
//! Settings come from `SPR_RADIUS`, `SPR_SLACK`, `SPR_ROUNDS`, `SPR_MARGIN`, `SPR_TOLERANCE` and `SPR_EXACT`.

#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::sparse::message::{WALK_CENSUS, WALK_NODES, WalkCensus};
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::placement::{FitSettings, Placements, audit_zero_arms};
  use crate::partition::marginal::sparse::primitive_profile::run_profiled;
  use crate::partition::marginal::sparse::rounds::{Candidate, Footprint, Refined, RoundSettings, select};
  use crate::partition::storage::sparse::{SharedProfiles, SharedTable, SparseSeqDistribution};
  use crate::seq::gap_fill::{GapFill, apply_gap_fill};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{nuc_records, run_sparse_marginal_with_total_length};
  use eyre::Report;
  use itertools::{Itertools, izip};
  use std::collections::{BTreeMap, BTreeSet, VecDeque};
  use std::str::FromStr;
  use std::time::Duration;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkNodeComments, NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
  use treetime_primitives::AsciiChar;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::interval::range::range_contains;
  use treetime_utils::interval::range_difference::range_difference;
  use treetime_utils::interval::range_intersection::range_intersection;

  fn setting<T: FromStr>(name: &str, default: T) -> T {
    std::env::var(name)
      .ok()
      .and_then(|value| value.parse().ok())
      .unwrap_or(default)
  }

  /// The tree of `SPR_DIR` after one pass, under JC69 and the folding of `SPR_EXACT`.
  pub(crate) fn load() -> Result<Option<Refined>, Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(None);
    };
    Ok(Some(load_tree(&dir, &format!("{dir}/opt_pars.nwk"))?.0))
  }

  /// The tree of the Newick file with the alignment of `dir`, after one pass, and the names of its nodes.
  fn load_tree(dir: &str, tree: &str) -> Result<(Refined, NodeNames), Report> {
    let newick = std::fs::read(tree)?;
    let mut records = nuc_records(&std::fs::read_to_string(format!("{dir}/aln.fa"))?)?;
    for record in &mut records {
      apply_gap_fill(
        &mut record.seq,
        GapFill::OnlyTerminal,
        AsciiChar::from_byte_unchecked(b'-'),
        AsciiChar::from_byte_unchecked(b'N'),
      );
    }
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_slice())?;
    let fold = if setting("SPR_EXACT", 0) == 1 {
      FoldTolerance::EXACT
    } else {
      FoldTolerance::default()
    };
    let started = std::time::Instant::now();
    let (log_lh, partition) = run_sparse_marginal_with_total_length(
      &graph,
      &branch_lengths,
      &names,
      &records,
      jc69(JC69Params::default())?,
      fold,
      None,
    )?;
    eprintln!("loaded {tree}: log_lh {log_lh:.3} in {:.1?}", started.elapsed());
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let started = std::time::Instant::now();
    let refined = Refined::new(graph, lengths, vec![partition], &NoopCancel)?;
    eprintln!("first pass: log_lh {:.3} in {:.1?}", refined.log_lh, started.elapsed());
    Ok((refined, names))
  }

  /// The search settings, changed by the environment. `SPR_PRECISE=1` fits every shortlisted place to convergence, as
  /// before the search settings existed.
  pub(crate) fn settings() -> RoundSettings {
    let search = RoundSettings::search(
      setting("SPR_RADIUS", 10),
      setting("SPR_SLACK", 0),
      setting("SPR_MIN_GAIN", 0.001),
    );
    let fit = if setting("SPR_PRECISE", 0) == 1 {
      FitSettings::PRECISE
    } else {
      FitSettings {
        rounds: setting("SPR_FIT_ROUNDS", search.fit.rounds),
        tolerance: setting("SPR_FIT_TOLERANCE", search.fit.tolerance),
        ridge_tolerance: setting("SPR_RIDGE_TOLERANCE", search.fit.ridge_tolerance),
        zero_arms: setting("SPR_ZERO_ARMS", 1) == 1,
        ..search.fit
      }
    };
    RoundSettings {
      shortlist: setting("SPR_SHORTLIST", search.shortlist),
      margin: setting("SPR_MARGIN", search.margin),
      tolerance: setting("SPR_TOLERANCE", search.tolerance),
      fit_margin: setting(
        "SPR_FIT_MARGIN",
        if setting("SPR_PRECISE", 0) == 1 {
          f64::INFINITY
        } else {
          search.fit_margin
        },
      ),
      fit,
      ..search
    }
  }

  /// Rounds until one accepts nothing, with fixed branch lengths: per round the candidates, the moves chosen and the
  /// candidates rejected by cause, every batch tried with its predicted and realised gain, and the time of the search
  /// and of the batches.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_rounds_on_data() -> Result<(), Report> {
    let Some(mut refined) = load()? else {
      return Ok(());
    };
    let settings = settings();
    eprintln!("{settings:?}");
    let start = refined.log_lh;
    for number in 0..setting("SPR_ROUNDS", 10) {
      let before = refined.log_lh;
      let round = refined.round(&settings, &NoopCancel)?;
      let rejected = round
        .selection
        .rejected
        .iter()
        .map(|(cause, (count, gain))| format!("{cause:?} {count} ({gain:.2})"))
        .join(", ");
      let attempts = round
        .attempts
        .iter()
        .map(|attempt| {
          format!(
            "{} moves {:.3}/{:.3}",
            attempt.moves, attempt.predicted, attempt.realised
          )
        })
        .join("; ");
      eprintln!(
        "round {number}: {} candidates, {} chosen (best {:.3}), rejected [{rejected}], tried [{attempts}], accepted \
         {:?}, gain {:.3}, search {:.1?}, apply {:.1?}",
        round.candidates,
        round.selection.chosen.len(),
        round.selection.chosen.first().map_or(0.0, |candidate| candidate.gain),
        round.accepted,
        refined.log_lh - before,
        round.search_time,
        round.apply_time
      );
      if round.accepted.is_none() {
        break;
      }
    }
    eprintln!(
      "total gain {:.3}: {:.3} -> {:.3}",
      refined.log_lh - start,
      start,
      refined.log_lh
    );
    Ok(())
  }

  /// Cycles of rounds and branch-length fits: rounds until one accepts nothing, then the branch lengths fitted by
  /// `treetime optimize` (`SPR_TREETIME`) without collapsing, merging or hoisting, until a cycle's rounds accept
  /// nothing. Reports the gain of the rounds and of the fit separately, and for the candidates of each first round what
  /// fitting the stay of their subtree would gain.
  #[test]
  #[ignore = "measurement: needs SPR_DIR and SPR_TREETIME"]
  fn measure_schedule_on_data() -> Result<(), Report> {
    let (Ok(dir), Ok(treetime)) = (std::env::var("SPR_DIR"), std::env::var("SPR_TREETIME")) else {
      return Ok(());
    };
    let out = setting("SPR_OUT", format!("{dir}/schedule"));
    std::fs::create_dir_all(&out)?;
    let settings = settings();
    eprintln!("{settings:?}");
    let (mut refined, mut names) = load_tree(&dir, &format!("{dir}/opt_pars.nwk"))?;
    // Every node of a loaded tree has a name; a move below a polytomy adds a node without one.
    let mut named: BTreeSet<GraphNodeKey> = refined.graph.get_nodes().map(|node| node.key()).collect();
    let start = refined.log_lh;
    let (mut spr_gain, mut fit_gain) = (0.0, 0.0);
    for cycle in 0..setting("SPR_CYCLES", 6) {
      let mut accepted_any = false;
      for number in 0..setting("SPR_ROUNDS", 10) {
        if number == 0 {
          let found = refined.candidates(&settings)?;
          let subtrees = found.iter().map(|candidate| candidate.mv.pruned).unique().collect_vec();
          let stays = refined.fitted_stay_gains(&subtrees)?;
          let best = subtrees
            .iter()
            .map(|&edge| found.iter().find(|c| c.mv.pruned == edge).map_or(0.0, |c| c.gain))
            .collect_vec();
          let flipped = izip!(&best, &stays)
            .filter(|&(&gain, &stay)| gain - stay <= settings.min_gain)
            .count();
          eprintln!(
            "cycle {cycle}: {} subtrees with candidates; fitted stay gains max {:.3}, sum {:.3}; {flipped} would not \
             pass min_gain against the fitted stay",
            subtrees.len(),
            stays.iter().copied().fold(0.0, f64::max),
            stays.iter().sum::<f64>()
          );
        }
        let before = refined.log_lh;
        let round = refined.round(&settings, &NoopCancel)?;
        eprintln!(
          "cycle {cycle} round {number}: {} candidates, {} chosen, accepted {:?}, gain {:.3}, attempts {}, search {:.1?}",
          round.candidates,
          round.selection.chosen.len(),
          round.accepted,
          refined.log_lh - before,
          round.attempts.len(),
          round.search_time
        );
        spr_gain += refined.log_lh - before;
        if round.accepted.is_none() {
          break;
        }
        accepted_any = true;
      }
      if !accepted_any {
        break;
      }
      for node in refined.graph.get_nodes() {
        if named.insert(node.key()) {
          names.name_new_node(node.key());
        }
      }
      let weights: EdgeMap<Option<f64>> = refined
        .lengths
        .iter()
        .map(|(key, &length)| (key, Some(length)))
        .collect();
      let newick = nwk_write_str(
        &GraphSchedule::new(&refined.graph)?.into_tree()?,
        &names,
        &weights,
        &NwkWriteOptions {
          weight_significant_digits: Some(17),
          ..NwkWriteOptions::default()
        },
        &NwkNodeComments::new(),
      )?;
      let moved = format!("{out}/cycle{cycle}.nwk");
      std::fs::write(&moved, newick)?;
      let fitted = format!("{out}/cycle{cycle}_fit");
      let status = std::process::Command::new(&treetime)
        .args(["optimize", "-t", &moved, "-a", &format!("{dir}/aln.fa")])
        .args([
          "--model",
          "jc69",
          "--no-indels",
          "--representation",
          "sparse",
          "--tolerance",
          "0.01",
          "-j",
          "1",
        ])
        .args([
          "--no-collapse-short-branches",
          "--no-merge-shared-mutations",
          "--no-hoist-reversions",
        ])
        .args(["-O", &fitted])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()?;
      if !status.success() {
        return Err(eyre::eyre!("treetime optimize failed on {moved}"));
      }
      let before = refined.log_lh;
      (refined, names) = load_tree(&dir, &format!("{fitted}/optimize.nwk"))?;
      named = refined.graph.get_nodes().map(|node| node.key()).collect();
      fit_gain += refined.log_lh - before;
      eprintln!(
        "cycle {cycle}: branch-length fit gains {:.3}, now {:.3}",
        refined.log_lh - before,
        refined.log_lh
      );
    }
    eprintln!(
      "total gain {:.3} ({:.3} from rounds, {:.3} from fits): {start:.3} -> {:.3}",
      refined.log_lh - start,
      spr_gain,
      fit_gain,
      refined.log_lh
    );
    Ok(())
  }

  /// How much fitting the three lengths lifts the score of a shortlisted place above its score at the parsimony
  /// split, for every subtree. Prints, after `lift\t`, the subtree's edge index, the place's gain at the starting
  /// lengths and after the fit, both over the tree.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_fit_lift_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    let settings = settings();
    let started = std::time::Instant::now();
    let lifts = refined.with_messages(|parts| {
      let mut lifts = vec![];
      for (index, edge) in refined.graph.get_edges().enumerate() {
        let placements = Placements::new(&refined.graph, &refined.lengths, edge.key(), parts)?;
        let start: BTreeMap<GraphEdgeKey, f64> = placements
          .scores_within_slack(settings.radius, settings.slack)?
          .into_iter()
          .map(|place| (place.target, place.log_lh.value()))
          .collect();
        for place in placements.fitted(settings.radius, settings.slack, settings.shortlist)? {
          let before = start.get(&place.target).copied().unwrap_or(f64::NAN);
          lifts.push((index, before - refined.log_lh, place.log_lh.value() - refined.log_lh));
        }
      }
      Ok(lifts)
    })?;
    eprintln!("{} fitted places in {:.1?}", lifts.len(), started.elapsed());
    for (index, before, after) in &lifts {
      eprintln!("lift\t{index}\t{before:.6}\t{after:.6}");
    }
    Ok(())
  }

  /// What the zero-arm shortcut does in the candidate search of one round: how many places it merges at a node, how
  /// often the slope opens the zero arm, whether the slope agrees with a difference quotient, and how far a place
  /// kept at its node falls short of a full fit and whether a full fit would lift it past `min_gain`.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_zero_arms_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    let settings = settings();
    let (candidates, audit) = audit_zero_arms(|| refined.candidates(&settings));
    let candidates = candidates?;
    eprintln!("{} candidates above min_gain {}", candidates.len(), settings.min_gain);
    eprintln!(
      "shortlisted {}, merged at a node {}, shortcut {} (zero arm opened {}), full {}",
      audit.shortlisted, audit.merged, audit.shortcut, audit.opened, audit.full
    );
    eprintln!(
      "shortcut fits {:.2?}, full fits of the same places {:.2?}",
      audit.shortcut_time, audit.full_time
    );
    let slope_error = audit
      .slopes
      .iter()
      .map(|&(slope, quotient)| (slope - quotient).abs() / slope.abs().max(1.0))
      .fold(0.0, f64::max);
    let sign_flips = audit
      .slopes
      .iter()
      .filter(|&&(slope, quotient)| (slope > 0.0) != (quotient > 0.0) && quotient.abs() > 1e-3)
      .count();
    eprintln!(
      "slopes against difference quotients: largest relative error {slope_error:.2e}, signs that differ {sign_flips}"
    );
    let mut worst_slopes = audit.slopes.clone();
    worst_slopes.sort_by(|a, b| (b.0 - b.1).abs().total_cmp(&(a.0 - a.1).abs()));
    for (slope, quotient) in worst_slopes.iter().take(5) {
      eprintln!("  slope {slope:.4e}, quotient {quotient:.4e}");
    }
    // The full fit can also change the length of the edge, which the shortcut leaves to the fit of branch lengths.
    let mut shut: Vec<_> = audit.shut.iter().collect();
    shut.sort_by(|a, b| b.0.total_cmp(&a.0));
    let short = |t: f64| shut.iter().filter(|entry| entry.0 > t).count();
    eprintln!(
      "places kept at their node: {}, short of the precise fit by more than 1e-3: {}, 1e-2: {}, 0.1: {}, max {:.3}",
      shut.len(),
      short(1e-3),
      short(1e-2),
      short(0.1),
      shut.first().map_or(0.0, |entry| entry.0)
    );
    let show = |lengths: &[f64; 3]| lengths.map(|length| format!("{length:.2e}")).join(", ");
    eprintln!("  shortfall, slope, [zero, other, pendant] at the node -> precise fit");
    for (shortfall, slope, node, precise) in shut.iter().take(4) {
      eprintln!("  {shortfall:.3} {slope:.3e} [{}] -> [{}]", show(node), show(precise));
    }
    let mut loose: Vec<f64> = audit.shortfalls.iter().map(|&(loose, ..)| loose).collect();
    let mut precise: Vec<f64> = audit.shortfalls.iter().map(|&(_, precise, _)| precise).collect();
    // Places the shortcut keeps below min_gain that a full fit lifts above it.
    let threshold = refined.log_lh + settings.min_gain;
    let lost: Vec<(f64, f64)> = audit
      .shortfalls
      .iter()
      .filter(|&&(_, shortfall, full)| full > threshold && full - shortfall <= threshold)
      .map(|&(_, shortfall, full)| (full - refined.log_lh, full - shortfall - refined.log_lh))
      .collect();
    eprintln!("shut arms a full fit lifts past min_gain: {}", lost.len());
    for (full, shortcut) in &lost {
      eprintln!("  lost: full fit gains {full:.4}, shortcut {shortcut:.4}");
    }
    for (name, values) in [("loose full fit", &mut loose), ("precise full fit", &mut precise)] {
      values.sort_by(f64::total_cmp);
      // The value with `percent` percent of the values at or below it.
      let quantile = |percent: usize| {
        values
          .get((values.len().saturating_sub(1) * percent).div_ceil(100))
          .copied()
          .unwrap_or(f64::NAN)
      };
      let above = |t: f64| values.iter().filter(|&&v| v > t).count();
      eprintln!(
        "{name} minus shortcut, over {} shut arms: min {:.2e}, median {:.2e}, 99% {:.2e}, max {:.2e}; above 1e-3: {}, above 1e-2: {}, above 0.1: {}",
        values.len(),
        quantile(0),
        quantile(50),
        quantile(99),
        quantile(100),
        above(1e-3),
        above(1e-2),
        above(0.1)
      );
    }
    Ok(())
  }

  /// The interaction of pairs of compatible moves, `SPR_TOP` of the best places of different subtrees whatever their
  /// gain: for each pair, I = l_ij - l_0 - gain_i - gain_j with the gains realised alone, against the distance between
  /// their footprints in edges, in branch length and in events on the edges between. Also the error of every single
  /// move's prediction, which sets the tolerance. Prints one tab-separated line per pair after `pair\t`.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_interactions_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    let settings = RoundSettings {
      shortlist: 1,
      min_gain: setting("SPR_MIN_GAIN", f64::NEG_INFINITY),
      ..settings()
    };
    let top = setting("SPR_TOP", 30);
    let started = std::time::Instant::now();
    let found: Vec<Candidate> = refined.candidates(&settings)?.into_iter().take(top).collect();
    eprintln!("{} candidates in {:.1?}", found.len(), started.elapsed());
    let mut alone = vec![];
    for candidate in &found {
      let realised = refined.applied(std::slice::from_ref(candidate), &NoopCancel)?.log_lh - refined.log_lh;
      eprintln!(
        "single\t{:.6}\t{:.6}\t{:.3e}",
        candidate.gain,
        realised,
        realised - candidate.gain
      );
      alone.push(realised);
    }
    let graph = &refined.graph;
    let events = |edge: GraphEdgeKey| -> usize {
      refined
        .partitions
        .iter()
        .filter_map(|part| part.partition.obs_edges().get(edge))
        .map(|obs| obs.fitch_subs().len() + obs.indels.len())
        .sum()
    };
    let footprints = found
      .iter()
      .map(|candidate| Footprint::new(graph, candidate.mv, 0))
      .collect::<Result<Vec<_>, Report>>()?;
    eprintln!("pair\ti\tj\tedges\tlength\tevents\tgain_i\tgain_j\tinteraction\trelative");
    for (i, j) in (0..found.len()).tuple_combinations() {
      if select(graph, &[found[i], found[j]], 0)?.chosen.len() < 2 {
        continue;
      }
      let (edges, length, n_events) = between(
        graph,
        &refined.lengths,
        &footprints[i].core,
        &footprints[j].core,
        events,
      )?;
      let both = refined.applied(&[found[i], found[j]], &NoopCancel)?.log_lh - refined.log_lh;
      let interaction = both - alone[i] - alone[j];
      eprintln!(
        "pair\t{i}\t{j}\t{edges}\t{length:.6}\t{n_events}\t{:.4}\t{:.4}\t{interaction:.6}\t{:.4}",
        alone[i],
        alone[j],
        interaction / (alone[i].abs() + alone[j].abs()).max(1e-12)
      );
    }
    Ok(())
  }

  /// The path between two disjoint connected sets of nodes of a tree, which is unique: its number of edges, its summed
  /// branch length and the events on its edges.
  fn between(
    graph: &treetime_graph::graph::Graph,
    lengths: &EdgeMap<f64>,
    from: &BTreeSet<GraphNodeKey>,
    to: &BTreeSet<GraphNodeKey>,
    events: impl Fn(GraphEdgeKey) -> usize,
  ) -> Result<(usize, f64, usize), Report> {
    let mut came_by: BTreeMap<GraphNodeKey, Option<(GraphNodeKey, GraphEdgeKey)>> =
      from.iter().map(|&node| (node, None)).collect();
    let mut queue: VecDeque<GraphNodeKey> = from.iter().copied().collect();
    while let Some(node) = queue.pop_front() {
      if to.contains(&node) {
        let (mut edges, mut length, mut n_events) = (0, 0.0, 0);
        let mut at = node;
        while let Some(Some((previous, edge))) = came_by.get(&at).copied() {
          edges += 1;
          length += lengths.get(edge).copied().unwrap_or(0.0);
          n_events += events(edge);
          at = previous;
        }
        return Ok((edges, length, n_events));
      }
      let mut next = graph.node_parent(node)?.into_iter().collect_vec();
      if let Some(found) = graph.get_node(node) {
        next.extend(graph.children_of(found).map(|(child, edge)| (child.key(), edge.key())));
      }
      for (neighbour, edge) in next {
        if let std::collections::btree_map::Entry::Vacant(entry) = came_by.entry(neighbour) {
          entry.insert(Some((node, edge)));
          queue.push_back(neighbour);
        }
      }
    }
    Err(eyre::eyre!("The footprints are not connected"))
  }

  #[derive(Default)]
  struct TableCensus {
    messages: usize,
    rows: usize,
    tables: usize,
    profiles: usize,
    ranges: usize,
    merged_tables: usize,
    merged_profiles: usize,
    merged_ranges: usize,
    max_tables: usize,
  }

  impl TableCensus {
    fn print(&self, label: &str) {
      eprintln!(
        "{label}: {} messages, {} rows, {} tables ({} profiles, {} ranges, at most {} in one message) -> merged {} tables \
         ({} profiles, {} ranges)",
        self.messages,
        self.rows,
        self.tables,
        self.profiles,
        self.ranges,
        self.max_tables,
        self.merged_tables,
        self.merged_profiles,
        self.merged_ranges
      );
    }
  }

  fn contained(ranges: &[(usize, usize)], within: &[(usize, usize)]) -> bool {
    ranges
      .iter()
      .all(|&(start, end)| within.iter().any(|&(a, b)| a <= start && end <= b))
  }

  fn compatible(fold: FoldTolerance, a: &SharedProfiles, b: &SharedProfiles) -> bool {
    a.iter().all(|profile| {
      b.get(profile.state)
        .is_none_or(|other| fold.is_close(&profile.dis, &other.dis))
    })
  }

  fn merge_tables(
    census: &mut TableCensus,
    tables: &[(&SharedProfiles, Vec<(usize, usize)>)],
    fold: FoldTolerance,
    canonical: &[AsciiChar],
  ) {
    census.tables += tables.len();
    census.max_tables = census.max_tables.max(tables.len());
    census.profiles += tables.iter().map(|(profiles, _)| profiles.len()).sum::<usize>();
    census.ranges += tables.iter().map(|(_, ranges)| ranges.len()).sum::<usize>();
    let key_state = canonical.iter().copied().max_by_key(|&state| {
      tables
        .iter()
        .filter(|(profiles, _)| profiles.get(state).is_some())
        .count()
    });
    let key_of = |profiles: &SharedProfiles| {
      key_state.and_then(|state| {
        let index = canonical.iter().position(|&c| c == state)?;
        profiles.get(state).map(|profile| profile.dis[index])
      })
    };
    let (mut keyed, unkeyed): (Vec<_>, Vec<_>) = tables
      .iter()
      .map(|(profiles, ranges)| (key_of(profiles), (*profiles, ranges.as_slice())))
      .partition(|(key, _)| key.is_some());
    keyed.sort_by(|a, b| a.0.unwrap_or(0.0).total_cmp(&b.0.unwrap_or(0.0)));
    let mut sets: Vec<(f64, SharedProfiles, Vec<(usize, usize)>)> = vec![];
    for (key, (profiles, table_ranges)) in keyed.into_iter().chain(unkeyed) {
      let key = key.unwrap_or(f64::NAN);
      let found = sets.iter_mut().rev().find(|(rep_key, rep, _)| {
        (key.is_nan() || rep_key.is_nan() || key - *rep_key <= fold.absolute) && compatible(fold, rep, profiles)
      });
      match found {
        Some((_, rep, ranges)) => {
          for profile in profiles.iter() {
            if rep.get(profile.state).is_none() {
              rep.insert(profile.state, profile.dis.clone());
            }
          }
          ranges.extend(table_ranges.iter().copied());
        },
        None => sets.push((key, profiles.clone(), table_ranges.to_vec())),
      }
    }
    census.merged_tables += sets.len();
    census.merged_profiles += sets.iter().map(|(_, rep, _)| rep.len()).sum::<usize>();
    census.merged_ranges += sets
      .iter_mut()
      .map(|(_, _, ranges)| {
        ranges.sort_unstable();
        ranges
          .iter()
          .fold((0, None), |(count, last): (usize, Option<usize>), &(start, end)| {
            if last == Some(start) {
              (count, Some(end))
            } else {
              (count + 1, Some(end))
            }
          })
          .0
      })
      .sum::<usize>();
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_table_merging_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    for part in &refined.partitions {
      let fold = part.partition.fold;
      let canonical = part.partition.alphabet.canonical().collect_vec();
      let mut backward = TableCensus::default();
      let mut forward_kept = TableCensus::default();
      let mut forward_other = TableCensus::default();
      for edge in refined.graph.get_edges() {
        let up = &part.edges.backward[&edge.key()];
        let message = &up.msg_to_parent;
        backward.messages += 1;
        backward.rows += message.variable.len();
        let up_tables = message
          .shared
          .ranged
          .profiles()
          .iter()
          .enumerate()
          .map(|(id, profiles)| (profiles, message.shared.ranged.ranges_of(id)))
          .collect_vec();
        merge_tables(&mut backward, &up_tables, fold, &canonical);
        let down = &part.edges.forward[&edge.key()].msg_to_child;
        let (kept, other): (Vec<_>, Vec<_>) = down
          .shared
          .ranged
          .profiles()
          .iter()
          .enumerate()
          .map(|(id, profiles)| (profiles, down.shared.ranged.ranges_of(id)))
          .partition(|(_, ranges)| contained(ranges, &up.child_no_data));
        forward_kept.messages += 1;
        forward_other.messages += 1;
        forward_other.rows += down.variable.len();
        merge_tables(&mut forward_kept, &kept, fold, &canonical);
        merge_tables(&mut forward_other, &other, fold, &canonical);
      }
      backward.print("towards parents");
      forward_kept.print("towards children, kept (inside the child's no-data ranges)");
      forward_other.print("towards children, other");
    }
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_missing_merge_on_data() -> Result<(), Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let (refined, _) = pool.install(|| load_tree(&dir, &format!("{dir}/opt_pars.nwk")))?;
    let graph = &refined.graph;
    let mut census: BTreeMap<&str, (usize, usize, usize)> = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for part in &refined.partitions {
      for edge in graph.get_edges() {
        let child = graph.edge_endpoints(edge.key())?.1;
        let leaf = graph
          .get_node(child)
          .is_some_and(|node| graph.children_keys_of(node).next().is_none());
        let message = &part.edges.forward[&edge.key()].msg_to_child;
        let entry = census
          .entry(if leaf { "into leaves" } else { "into internal nodes" })
          .or_default();
        let profiles = message.shared.ranged.profiles();
        let spans = message.shared.ranged.spans();
        let intervals = spans.len();
        entry.0 += profiles.len();
        entry.1 += intervals;
        entry.2 += size_of_val(profiles);
        if let Some(arc) = message.shared.ranged.spans_arc()
          && seen.insert(arc.as_ptr())
        {
          entry.2 += 2 * size_of::<usize>() + size_of_val(spans);
        }
        for profile_set in profiles {
          assert!(profile_set.iter().all(|profile| !profile.dis.spilled()));
        }
      }
    }
    for (name, (tables, intervals, bytes)) in census {
      eprintln!(
        "downward tables {name}: {tables} tables, {intervals} intervals, {:.2} MiB retained",
        bytes.to_f64_exact() / 1048576.0
      );
    }
    approximate_merge_census(&refined)?;
    Ok(())
  }

  #[derive(Default)]
  struct IdenticalCensus {
    messages: usize,
    tables: usize,
    default_bits: usize,
    default_close: usize,
    duplicate_bits: usize,
    adjacent_duplicate: usize,
    representatives_close: usize,
  }

  fn table_key(profiles: &SharedProfiles) -> Vec<(AsciiChar, Vec<u64>)> {
    profiles
      .iter()
      .map(|profile| (profile.state, profile.dis.iter().map(|x| x.to_bits()).collect()))
      .collect()
  }

  fn count_identical(census: &mut IdenticalCensus, message: &SparseSeqDistribution, fold: FoldTolerance) {
    let default = &message.shared.default;
    let tables = message.shared.ranged.profiles();
    census.messages += 1;
    census.tables += tables.len();
    let against_default = |profiles: &SharedProfiles, close: &dyn Fn(&[f64], &[f64]) -> bool| {
      profiles.iter().all(|profile| {
        default
          .get(profile.state)
          .is_some_and(|base| close(&profile.dis, &base.dis))
      })
    };
    let same_bits = |a: &[f64], b: &[f64]| izip!(a, b).all(|(x, y)| x.to_bits() == y.to_bits());
    let close = |a: &[f64], b: &[f64]| fold.is_close(a, b);
    let mut keys: BTreeMap<Vec<(AsciiChar, Vec<u64>)>, usize> = BTreeMap::new();
    for table in tables {
      if against_default(table, &same_bits) {
        census.default_bits += 1;
      } else {
        *keys.entry(table_key(table)).or_default() += 1;
      }
      if against_default(table, &close) {
        census.default_close += 1;
      }
    }
    census.duplicate_bits += keys.values().filter(|&&n| n > 1).sum::<usize>();
    let mut adjacent = BTreeSet::new();
    for (&(_, left_end, left), &(right_start, _, right)) in message.shared.ranged.spans().iter().tuple_windows() {
      if left_end == right_start && left != right && table_key(&tables[left]) == table_key(&tables[right]) {
        adjacent.insert(left);
        adjacent.insert(right);
      }
    }
    census.adjacent_duplicate += adjacent.len();
    let mut representatives: Vec<&SharedProfiles> = vec![];
    for table in tables.iter().filter(|table| !against_default(table, &close)) {
      let matches = |rep: &&SharedProfiles| {
        rep.len() == table.len()
          && izip!(rep.iter(), table.iter()).all(|(a, b)| a.state == b.state && fold.is_close(&a.dis, &b.dis))
      };
      if !representatives.iter().any(matches) {
        representatives.push(table);
      }
    }
    census.representatives_close += representatives.len();
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_identical_tables_on_data() -> Result<(), Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let (refined, _) = pool.install(|| load_tree(&dir, &format!("{dir}/opt_pars.nwk")))?;
    let graph = &refined.graph;
    let mut census: BTreeMap<&str, IdenticalCensus> = BTreeMap::new();
    for part in &refined.partitions {
      for edge in graph.get_edges() {
        let child = graph.edge_endpoints(edge.key())?.1;
        let leaf = graph
          .get_node(child)
          .is_some_and(|node| graph.children_keys_of(node).next().is_none());
        let (up, down) = if leaf {
          ("up from leaves", "down into leaves")
        } else {
          ("up from internal nodes", "down into internal nodes")
        };
        let fold = part.partition.fold;
        count_identical(
          census.entry(up).or_default(),
          &part.edges.backward[&edge.key()].msg_to_parent,
          fold,
        );
        count_identical(
          census.entry(down).or_default(),
          &part.edges.forward[&edge.key()].msg_to_child,
          fold,
        );
      }
    }
    for (name, c) in census {
      eprintln!(
        "{name}: {} messages, {} tables, equal to default {} exact / {} within tolerance, exact duplicates of another table {} (adjacent to their twin {}), representatives within tolerance {}",
        c.messages,
        c.tables,
        c.default_bits,
        c.default_close,
        c.duplicate_bits,
        c.adjacent_duplicate,
        c.representatives_close
      );
    }
    Ok(())
  }

  fn span(ranges: &[(usize, usize)]) -> usize {
    ranges.iter().map(|&(start, end)| end - start).sum()
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_unaligned_downward_on_data() -> Result<(), Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let (refined, _) = pool.install(|| load_tree(&dir, &format!("{dir}/opt_pars.nwk")))?;
    let graph = &refined.graph;
    let mut composition = (0, 0);
    let mut mismatches = vec![];
    let mut straddle: BTreeMap<(bool, &str), [usize; 6]> = BTreeMap::new();
    for part in &refined.partitions {
      let partition = &part.partition;
      let fold = partition.fold;
      for edge in graph.get_edges() {
        let key = edge.key();
        let (parent, child) = graph.edge_endpoints(key)?;
        let leaf = graph
          .get_node(child)
          .is_some_and(|node| graph.children_keys_of(node).next().is_none());
        let down = &part.edges.forward[&key].msg_to_child;
        let up = &part.edges.backward[&key].msg_to_parent;
        let no_data = &part.edges.backward[&key].child_no_data;
        let down_tables = down
          .shared
          .ranged
          .profiles()
          .iter()
          .enumerate()
          .map(|(id, profiles)| (profiles, down.shared.ranged.ranges_of(id)))
          .collect_vec();
        let in_no_data = |ranges: &[(usize, usize)]| {
          ranges
            .first()
            .is_some_and(|&(start, _)| range_contains(no_data, start))
        };
        let subs = partition.obs_edges()[&key].fitch_subs();
        let composition_idx = partition.cached_composition_index()?;
        let listed_no_data: Vec<usize> = down
          .variable
          .keys()
          .copied()
          .filter(|&pos| range_contains(no_data, pos))
          .collect();
        let no_data_counts = composition_idx.count_ranges_clamped(
          parent,
          crate::partition::storage::composition_index::CompositionMode::Ancestral,
          no_data,
          &listed_no_data,
        )?;
        for (state_idx, state) in partition.alphabet.canonical().enumerate() {
          let truth = no_data_counts[state_idx]
            + down
              .variable
              .iter()
              .filter(|(pos, site)| site.state == state && range_contains(no_data, **pos))
              .count();
          let count = |node, state| partition.obs_nodes()[&node].composition.get(state).unwrap_or(0);
          let arithmetic = count(parent, state).cast_signed() - count(child, state).cast_signed()
            + subs.iter().filter(|sub| sub.qry() == state).count().cast_signed()
            - subs.iter().filter(|sub| sub.reff() == state).count().cast_signed();
          composition.0 += 1;
          if arithmetic == truth.cast_signed() {
            composition.1 += 1;
          } else if mismatches.len() < 8 {
            mismatches.push(format!(
              "edge {key} state {state}: tables {truth}, composition {arithmetic}, {} subs, no data {}, leaf {leaf}, child unknown {} gap {}, parent unknown {} gap {}, child {state} {}, parent {state} {}",
              subs.len(),
              span(no_data),
              count(child, partition.alphabet.unknown()),
              count(child, partition.alphabet.gap()),
              count(parent, partition.alphabet.unknown()),
              count(parent, partition.alphabet.gap()),
              count(child, state),
              count(parent, state),
            ));
          }
        }
        let observed = down_tables
          .iter()
          .filter(|(_, ranges)| !in_no_data(ranges))
          .collect_vec();
        let close_to_default = |profiles: &SharedProfiles| {
          profiles.iter().all(|profile| {
            down
              .shared
              .default
              .get(profile.state)
              .is_some_and(|base| fold.is_close(&profile.dis, &base.dis))
          })
        };
        let same = |a: &SharedProfiles, b: &SharedProfiles| {
          a.len() == b.len()
            && izip!(a.iter(), b.iter()).all(|(x, y)| x.state == y.state && fold.is_close(&x.dis, &y.dis))
        };
        for merged in [false, true] {
          let mut groups: Vec<(&SharedProfiles, Vec<(usize, usize)>)> = vec![];
          for &(profiles, ranges) in &observed {
            if merged && close_to_default(profiles) {
              continue;
            }
            match groups.iter_mut().find(|(rep, _)| merged && same(rep, profiles)) {
              Some((_, acc)) => acc.extend(ranges.iter().copied()),
              None => groups.push((profiles, ranges.clone())),
            }
          }
          let entry = straddle
            .entry((merged, if leaf { "into leaves" } else { "into internal nodes" }))
            .or_default();
          entry[0] += observed.len();
          entry[1] += groups.len();
          for (_, ranges) in &mut groups {
            ranges.sort_unstable();
            let d = ranges.clone();
            for up_id in 0..up.shared.ranged.len() {
              let u = up.shared.ranged.ranges_of(up_id);
              let shared = span(&range_intersection(&[d.clone(), u.clone()]));
              if shared == 0 {
                continue;
              }
              entry[2] += 1;
              if shared < span(&u) && shared < span(&d) {
                entry[3] += 1;
                entry[4] += shared;
              }
            }
            entry[5] += span(&d);
          }
        }
      }
    }
    eprintln!(
      "composition arithmetic matches the counts of the downward rows on child no-data ranges for {} of {} edge states",
      composition.1, composition.0
    );
    for line in mismatches {
      eprintln!("  {line}");
    }
    for ((merged, name), [tables, groups, pairs, partial, partial_sites, sites]) in straddle {
      eprintln!(
        "downward {name}, merged {merged}: {tables} observed tables -> {groups} groups over {sites} sites, {pairs} intersecting pairs with upward tables, {partial} partial overlaps covering {partial_sites} sites"
      );
    }
    Ok(())
  }

  fn print_walk_nodes(refined: &Refined, nodes: &BTreeMap<(&'static str, usize), [usize; 3]>) -> Result<(), Report> {
    let graph = &refined.graph;
    let partition = &refined.partitions[0].partition;
    let subs = |edge: GraphEdgeKey| partition.obs_edges()[&edge].fitch_subs().len();
    for phase in ["division", "full product", "narrow product", "attachment"] {
      let mut rows = nodes
        .iter()
        .filter(|((p, _), _)| *p == phase)
        .map(|(&(_, node), &counts)| (node, counts))
        .collect_vec();
      rows.sort_by_key(|(_, counts)| std::cmp::Reverse(counts[1]));
      let total = rows.iter().map(|(_, counts)| counts[1]).sum::<usize>();
      let kept = rows.iter().map(|(_, counts)| counts[2]).sum::<usize>();
      let share = |n: usize| {
        100.0
          * rows
            .iter()
            .take(n)
            .map(|(_, counts)| counts[1])
            .sum::<usize>()
            .to_f64_exact()
          / total.max(1).to_f64_exact()
      };
      eprintln!(
        "{phase}: {} nodes, {total} candidate rows, {kept} kept explicit ({:.1}%), top 1 / 5 / 20 nodes hold {:.1}% / {:.1}% / {:.1}%",
        rows.len(),
        100.0 * kept.to_f64_exact() / total.max(1).to_f64_exact(),
        share(1),
        share(5),
        share(20)
      );
      if phase == "division"
        && let Some(&(top, _)) = rows.first()
      {
        let part = &refined.partitions[0];
        let mut contributions = vec![];
        for edge in graph.get_edges() {
          let (parent, child) = graph.edge_endpoints(edge.key())?;
          if parent.as_usize() != top {
            if child.as_usize() == top {
              eprintln!(
                "  node {top}: message from its parent lists {} explicit rows",
                part.edges.forward[&edge.key()].msg_to_child.variable.len()
              );
            }
            continue;
          }
          let below = graph
            .get_edges()
            .filter_map(|other| {
              let (p, c) = graph.edge_endpoints(other.key()).ok()?;
              (p == child).then(|| {
                (
                  c,
                  subs(other.key()),
                  refined.lengths.get(other.key()).copied().unwrap_or(0.0),
                )
              })
            })
            .collect_vec();
          contributions.push((
            part.edges.backward[&edge.key()].msg_to_parent.variable.len(),
            child.as_usize(),
            subs(edge.key()),
            refined.lengths.get(edge.key()).copied().unwrap_or(0.0),
            below,
          ));
        }
        contributions.sort_by_key(|entry| std::cmp::Reverse(entry.0));
        let total = contributions.iter().map(|entry| entry.0).sum::<usize>();
        eprintln!("  node {top}: children's upward messages list {total} explicit rows in all");
        for &(_, start, ..) in contributions.iter().take(2) {
          let mut current = start;
          let mut path = vec![];
          loop {
            let mut best: Option<(usize, usize, usize, f64)> = None;
            for edge in graph.get_edges() {
              let (parent, child) = graph.edge_endpoints(edge.key())?;
              if parent.as_usize() == current {
                let rows = part.edges.backward[&edge.key()].msg_to_parent.variable.len();
                if best.is_none_or(|b| rows > b.0) {
                  best = Some((
                    rows,
                    child.as_usize(),
                    subs(edge.key()),
                    refined.lengths.get(edge.key()).copied().unwrap_or(0.0),
                  ));
                }
              }
            }
            let Some((rows, child, edge_subs, length)) = best else {
              break;
            };
            path.push(format!("{child}: {rows} rows, edge {length:.1e} / {edge_subs} subs"));
            current = child;
          }
          eprintln!("    path from {start}: {}", path.join(" -> "));
        }
        for (rows, child, edge_subs, length, below) in contributions.iter().take(6) {
          eprintln!(
            "    child {child}: {rows} explicit rows, edge {length:.2e} with {edge_subs} substitutions, its child edges (substitutions, length): {:?}",
            below
              .iter()
              .map(|(_, subs, length)| format!("{subs} {length:.1e}"))
              .collect_vec()
          );
        }
      }
      for &(node, [products, candidates, kept]) in rows.iter().take(8) {
        let mut children = 0;
        let mut child_subs = 0;
        let mut above = (0.0, 0);
        for edge in graph.get_edges() {
          let (parent, child) = graph.edge_endpoints(edge.key())?;
          if parent.as_usize() == node {
            children += 1;
            child_subs += subs(edge.key());
          }
          if child.as_usize() == node {
            above = (
              refined.lengths.get(edge.key()).copied().unwrap_or(0.0),
              subs(edge.key()),
            );
          }
        }
        eprintln!(
          "  node {node}: {products} products, {} candidate rows per product, {} kept per product, {} children, {child_subs} substitutions on child edges, branch above {:.2e} with {} substitutions",
          candidates.checked_div(products).unwrap_or(0),
          kept.checked_div(products).unwrap_or(0),
          children,
          above.0,
          above.1
        );
      }
    }
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_single_move_gains_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    if let Ok(edges) = std::env::var("SPR_STAY") {
      let wanted = edges
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()?;
      let pruned = refined
        .graph
        .get_edges()
        .map(|e| e.key())
        .filter(|key| wanted.contains(&key.as_usize()))
        .collect_vec();
      for (edge, stay) in izip!(&pruned, refined.fitted_stay_gains(&pruned)?) {
        eprintln!("stay {edge:?}: fitted gain {stay:.6}");
      }
      return Ok(());
    }
    let candidates = refined.candidates(&settings())?;
    let mut worst: f64 = 0.0;
    for candidate in &candidates {
      let applied = refined.applied(std::slice::from_ref(candidate), &NoopCancel)?;
      let realised = applied.log_lh - refined.log_lh;
      worst = worst.max((realised - candidate.gain).abs());
      eprintln!(
        "move {:?} -> {:?}: predicted {:.6} realised {:.6} difference {:.2e}",
        candidate.mv.pruned,
        candidate.mv.target,
        candidate.gain,
        realised,
        realised - candidate.gain
      );
    }
    eprintln!("{} candidates, largest difference {worst:.2e}", candidates.len());
    let pruned = candidates
      .iter()
      .map(|candidate| candidate.mv.pruned)
      .sorted_unstable()
      .dedup()
      .collect_vec();
    for (edge, stay) in izip!(&pruned, refined.fitted_stay_gains(&pruned)?) {
      eprintln!("stay {edge:?}: fitted gain {stay:.6}");
    }
    if let Ok(edges) = std::env::var("SPR_EDGE") {
      let part = &refined.partitions[0];
      for wanted in edges.split(',') {
        let wanted: usize = wanted.parse()?;
        let Some(edge) = refined.graph.get_edges().find(|e| e.key().as_usize() == wanted) else {
          continue;
        };
        let child = edge.target();
        let obs = &part.partition.obs_nodes()[&child];
        let gapped = range_difference(&obs.ranges.non_char, &part.node_states[&child].no_data);
        let n_children = refined.graph.get_edges().filter(|e| e.source() == child).count();
        eprintln!(
          "edge {wanted} {:?}->{child:?} length {:.2e}: {n_children} children, gapped with data {gapped:?}, explicit up {} down {}",
          edge.source(),
          refined.lengths[&edge.key()],
          part.edges.backward[&edge.key()].msg_to_parent.variable.len(),
          part.edges.forward[&edge.key()].msg_to_child.variable.len()
        );
      }
    }
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_walk_missing_ranges_on_data() -> Result<(), Report> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    pool.install(|| -> Result<(), Report> {
      let Some(mut refined) = load()? else {
        return Ok(());
      };
      WALK_CENSUS.with(|census| *census.borrow_mut() = Some(WalkCensus::new()));
      WALK_NODES.with(|nodes| nodes.borrow_mut().clear());
      let snapshot = refined.clone();
      let round = refined.round(&settings(), &NoopCancel)?;
      let census = WALK_CENSUS.with(|census| census.borrow_mut().take()).unwrap_or_default();
      let nodes = WALK_NODES.with(|nodes| std::mem::take(&mut *nodes.borrow_mut()));
      print_walk_nodes(&snapshot, &nodes)?;
      eprintln!("search {:.2?}, {} candidates", round.search_time, round.candidates);
      let phases = census.keys().map(|&(phase, ..)| phase).collect::<BTreeSet<_>>();
      for phase in phases {
        let time = census.get(&(phase, usize::MAX, 0)).map_or(0, |count| count.nanos);
        let calls = census.get(&(phase, usize::MAX, 1)).copied().unwrap_or_default();
        let specs = census
          .iter()
          .filter(|((p, with_data, _), _)| *p == phase && *with_data != usize::MAX)
          .collect_vec();
        let total_specs = specs.iter().map(|(_, count)| count.specs).sum::<usize>();
        let total_sites = specs.iter().map(|(_, count)| count.sites).sum::<usize>();
        eprintln!(
          "{phase}: {:.2} s, {} products, {} explicit rows, {} output tables, {total_specs} group specs over {total_sites} sites",
          Duration::from_nanos(u64::try_from(time)?).as_secs_f64(),
          calls.calls,
          calls.explicit,
          calls.tables
        );
        let mut by_data: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
        for ((_, with_data, _), count) in &specs {
          let entry = by_data.entry(*with_data).or_default();
          entry.0 += count.specs;
          entry.1 += count.sites;
        }
        for (with_data, (count, sites)) in by_data {
          eprintln!(
            "  {with_data} operands with data: {count} specs ({:.1}%), {sites} sites",
            100.0 * count.to_f64_exact() / total_specs.max(1).to_f64_exact()
          );
        }
      }
      Ok(())
    })
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_gapped_ranges_with_data_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    for part in &refined.partitions {
      let mut nodes = 0;
      let mut sites = 0;
      let mut runs = 0;
      let mut largest = (0, 0);
      for node in refined.graph.get_nodes() {
        let key = node.key();
        let gapped = range_difference(
          &part.partition.obs_nodes()[&key].ranges.non_char,
          &part.node_states[&key].no_data,
        );
        if gapped.is_empty() {
          continue;
        }
        nodes += 1;
        runs += gapped.len();
        let size = span(&gapped);
        sites += size;
        largest = largest.max((size, key.as_usize()));
      }
      eprintln!(
        "gapped positions with data below: {nodes} nodes, {runs} runs, {sites} sites, largest {} sites at node {}",
        largest.0, largest.1
      );
    }
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_no_data_tables_on_data() -> Result<(), Report> {
    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let (refined, _) = pool.install(|| load_tree(&dir, &format!("{dir}/opt_pars.nwk")))?;
    let graph = &refined.graph;
    let mut census: BTreeMap<(&str, &str, &str), (usize, usize, usize)> = BTreeMap::new();
    for part in &refined.partitions {
      let fold = part.partition.fold;
      for edge in graph.get_edges() {
        let key = edge.key();
        let (parent, child) = graph.edge_endpoints(key)?;
        let leaf = graph
          .get_node(child)
          .is_some_and(|node| graph.children_keys_of(node).next().is_none());
        let destination = if leaf { "into leaves" } else { "into internal nodes" };
        let child_no_data = &part.edges.backward[&key].child_no_data;
        let parent_no_data = &part.node_states[&parent].no_data;
        let message = &part.edges.forward[&key].msg_to_child;
        let default = &message.shared.default;
        for (id, profiles) in message.shared.ranged.profiles().iter().enumerate() {
          let ranges = message.shared.ranged.ranges_of(id);
          let origin = if !contained(&ranges, child_no_data) {
            "observed"
          } else if contained(&ranges, parent_no_data) {
            "inherited"
          } else {
            "newly missing"
          };
          let distance = |close: &dyn Fn(&[f64], &[f64]) -> bool| {
            profiles.iter().all(|profile| {
              default
                .get(profile.state)
                .is_some_and(|base| close(&profile.dis, &base.dis))
            })
          };
          let closeness = if distance(&|a, b| izip!(a, b).all(|(x, y)| x.to_bits() == y.to_bits())) {
            "equal to the default"
          } else if distance(&|a, b| fold.is_close(a, b)) {
            "within tolerance of the default"
          } else {
            "distinct"
          };
          let entry = census.entry((destination, origin, closeness)).or_default();
          entry.0 += 1;
          entry.1 += ranges.len();
          entry.2 += span(&ranges);
        }
      }
    }
    for ((destination, origin, closeness), (tables, intervals, sites)) in census {
      eprintln!("{destination}, {origin}, {closeness}: {tables} tables, {intervals} intervals, {sites} sites");
    }
    Ok(())
  }

  fn approximate_merge_census(refined: &Refined) -> Result<(), Report> {
    let graph = &refined.graph;
    let same_bits = |a: &[f64], b: &[f64]| izip!(a, b).all(|(x, y)| x.to_bits() == y.to_bits());
    let mut census: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for part in &refined.partitions {
      let fold = part.partition.fold;
      for edge in graph.get_edges() {
        let (parent, _) = graph.edge_endpoints(edge.key())?;
        let child_no_data = &part.edges.backward[&edge.key()].child_no_data;
        let parent_no_data = &part.node_states[&parent].no_data;
        let message = &part.edges.forward[&edge.key()].msg_to_child;
        let default = &message.shared.default;
        for (id, profiles) in message.shared.ranged.profiles().iter().enumerate() {
          let ranges = message.shared.ranged.ranges_of(id);
          let rows = || {
            profiles
              .iter()
              .filter_map(|profile| default.get(profile.state).map(|base| (profile, base)))
          };
          let class = if !contained(&ranges, child_no_data) {
            "observed"
          } else if contained(&ranges, parent_no_data) {
            if rows().all(|(profile, base)| fold.is_close(&profile.dis, &base.dis)) {
              "inherited, within tolerance of the default"
            } else {
              "inherited, other"
            }
          } else if rows().all(|(profile, base)| same_bits(&profile.dis, &base.dis)) {
            "newly missing, already merged"
          } else {
            let explicit = ranges
              .iter()
              .any(|&(start, end)| message.variable.keys().any(|&pos| start <= pos && pos < end));
            match (rows().all(|(profile, base)| fold.is_close(&profile.dis, &base.dis)), explicit) {
              (true, false) => "newly missing, within tolerance on all rows",
              (true, true) => "newly missing, within tolerance on all rows, with an explicit site",
              (false, _) => "newly missing, outside tolerance",
            }
          };
          let entry = census.entry(class).or_default();
          entry.0 += 1;
          entry.1 += ranges.len();
        }
      }
    }
    for (class, (tables, intervals)) in census {
      eprintln!("approximate merging, {class}: {tables} tables, {intervals} intervals");
    }
    eprintln!(
      "bytes per table besides its intervals: {}",
      size_of::<SharedTable>() + 2 * size_of::<usize>()
    );
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_rows_towards_children_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    let graph = &refined.graph;
    let bucket = |value: f64, edges: &[f64]| edges.iter().take_while(|&&edge| value > edge).count();
    let ratio_edges = [1e-3, 1e-2, 1e-1, 1.0, 10.0];
    let abs_edges = [1e-9, 1e-6, 1e-3, 1e-1];
    for part in &refined.partitions {
      let subs = |edge: GraphEdgeKey| -> BTreeSet<usize> {
        part.partition.obs_edges()[&edge]
          .fitch_subs()
          .iter()
          .map(Sub::pos)
          .collect()
      };
      let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
      let mut ratios: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
      let mut diffs: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
      let mut by_depth: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
      for edge in graph.get_edges() {
        let (parent, child) = graph.edge_endpoints(edge.key())?;
        let forced: BTreeSet<usize> = part.edges.backward[&edge.key()]
          .msg_to_parent
          .variable
          .keys()
          .copied()
          .chain(subs(edge.key()))
          .collect();
        let mut siblings = BTreeSet::new();
        if let Some(node) = graph.get_node(parent) {
          for (sibling, sibling_edge) in graph.children_of(node) {
            if sibling.key() == child {
              continue;
            }
            let sibling_edge = sibling_edge.key();
            siblings.extend(
              part.edges.backward[&sibling_edge]
                .msg_to_parent
                .variable
                .keys()
                .copied(),
            );
            siblings.extend(subs(sibling_edge));
          }
        }
        let parent_edge = graph
          .node_parent(parent)?
          .map(|(_, edge)| subs(edge))
          .unwrap_or_default();
        let message = &part.edges.forward[&edge.key()].msg_to_child;
        let depth = {
          let mut depth = 0;
          let mut at = parent;
          while let Some((up, _)) = graph.node_parent(at)? {
            depth += 1;
            at = up;
          }
          depth
        };
        let entry = by_depth.entry(depth).or_default();
        entry.0 += 1;
        entry.1 += message.variable.len();
        for (&pos, row) in &message.variable {
          let class = if forced.contains(&pos) {
            "forced"
          } else if siblings.contains(&pos) {
            "siblings"
          } else if parent_edge.contains(&pos) {
            "parent edge"
          } else {
            "inherited"
          };
          *counts.entry(class).or_default() += 1;
          if class == "forced" {
            continue;
          }
          let Some(shared) = message.shared_at(pos, row.state) else {
            *counts.entry("no shared row").or_default() += 1;
            continue;
          };
          let (mut ratio, mut diff) = (0.0_f64, 0.0_f64);
          for (&a, &b) in izip!(row.dis, &shared.dis) {
            diff = diff.max((a - b).abs());
            if a > 0.0 && b > 0.0 {
              ratio = ratio.max((a / b).ln().abs());
            } else if (a > 0.0) != (b > 0.0) {
              ratio = f64::INFINITY;
            }
          }
          ratios.entry(class).or_insert_with(|| vec![0; ratio_edges.len() + 1])[bucket(ratio, &ratio_edges)] += 1;
          diffs.entry(class).or_insert_with(|| vec![0; abs_edges.len() + 1])[bucket(diff, &abs_edges)] += 1;
        }
      }
      eprintln!("rows towards children by origin: {counts:?}");
      eprintln!("largest log ratio against the shared row, bins split at {ratio_edges:?}: {ratios:?}");
      eprintln!("largest absolute difference, bins split at {abs_edges:?}: {diffs:?}");
      eprintln!(
        "rows per message by depth of the parent: {:?}",
        by_depth
          .iter()
          .map(|(depth, (messages, rows))| (depth, messages, rows / messages.max(&1)))
          .collect_vec()
      );
    }
    Ok(())
  }

  fn distances_from(
    refined: &Refined,
    sources: &BTreeSet<GraphNodeKey>,
  ) -> Result<BTreeMap<GraphNodeKey, usize>, Report> {
    let graph = &refined.graph;
    let mut distance: BTreeMap<GraphNodeKey, usize> = sources
      .iter()
      .filter(|&&node| graph.get_node(node).is_some())
      .map(|&node| (node, 0))
      .collect();
    let mut queue: VecDeque<GraphNodeKey> = distance.keys().copied().collect();
    while let Some(node) = queue.pop_front() {
      let next = distance[&node] + 1;
      let mut neighbours = graph
        .node_parent(node)?
        .map(|(parent, _)| parent)
        .into_iter()
        .collect_vec();
      if let Some(found) = graph.get_node(node) {
        neighbours.extend(graph.children_of(found).map(|(child, _)| child.key()));
      }
      for neighbour in neighbours {
        if let std::collections::btree_map::Entry::Vacant(entry) = distance.entry(neighbour) {
          entry.insert(next);
          queue.push_back(neighbour);
        }
      }
    }
    Ok(distance)
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_local_search_on_data() -> Result<(), Report> {
    let Some(mut refined) = load()? else {
      return Ok(());
    };
    let settings = settings();
    let bounds = [0, 1, 2, 3, 5, 10];
    let mut touched: Option<BTreeSet<GraphNodeKey>> = None;
    for number in 0..setting("SPR_ROUNDS", 10) {
      let started = std::time::Instant::now();
      let found = refined.candidates(&settings)?;
      let search = started.elapsed();
      let selection = select(&refined.graph, &found, settings.margin)?;
      if let Some(touched) = &touched {
        let distance = distances_from(&refined, touched)?;
        let edge_distance = |edge: GraphEdgeKey| -> Result<usize, Report> {
          let (parent, child) = refined.graph.edge_endpoints(edge)?;
          Ok(
            distance
              .get(&parent)
              .copied()
              .into_iter()
              .chain(distance.get(&child).copied())
              .min()
              .unwrap_or(usize::MAX),
          )
        };
        let n_edges = refined.graph.get_edges().count();
        let edge_distances = refined
          .graph
          .get_edges()
          .map(|edge| edge_distance(edge.key()))
          .collect::<Result<Vec<_>, Report>>()?;
        let chosen_gain: f64 = selection.chosen.iter().map(|c| c.gain).sum();
        eprintln!(
          "round {number}: {} candidates, {} chosen, gain {chosen_gain:.3}, search {search:.1?}",
          found.len(),
          selection.chosen.len()
        );
        for bound in bounds {
          let local = found
            .iter()
            .copied()
            .filter(|c| edge_distance(c.mv.pruned).is_ok_and(|d| d <= bound))
            .collect_vec();
          let local_selection = select(&refined.graph, &local, settings.margin)?;
          let local_gain: f64 = local_selection.chosen.iter().map(|c| c.gain).sum();
          let searched = edge_distances.iter().filter(|&&d| d <= bound).count();
          eprintln!(
            "  within {bound}: prunes {searched}/{n_edges}, candidates {}, chosen {} gain {local_gain:.3}, best {}",
            local.len(),
            local_selection.chosen.len(),
            found
              .first()
              .is_some_and(|best| edge_distance(best.mv.pruned).is_ok_and(|d| d <= bound))
          );
        }
      } else {
        eprintln!(
          "round {number}: {} candidates, {} chosen, search {search:.1?}",
          found.len(),
          selection.chosen.len()
        );
      }
      let round = refined.round(&settings, &NoopCancel)?;
      let Some(accepted) = round.accepted else {
        break;
      };
      let mut nodes = BTreeSet::new();
      for candidate in &round.selection.chosen[..accepted] {
        for edge in [candidate.mv.pruned, candidate.mv.target] {
          if let Ok((parent, child)) = refined.graph.edge_endpoints(edge) {
            nodes.insert(parent);
            nodes.insert(child);
          }
        }
      }
      touched = Some(nodes);
    }
    Ok(())
  }

  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_propagated_merging_on_data() -> Result<(), Report> {
    use crate::hacks::fix_branch_length::fix_branch_length;
    use crate::partition::marginal::sparse::message::propagate_raw;
    use crate::test_utils::make_nonuniform_gtr;

    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let (jc_refined, _) = pool.install(|| load_tree(&dir, &format!("{dir}/opt_pars.nwk")))?;
    let gtr = make_nonuniform_gtr()?;
    let mut gtr_refined = jc_refined.clone();
    for part in &mut gtr_refined.partitions {
      part.gtr = gtr.clone();
      let (updated, _) = part
        .clone()
        .marginal_update(&gtr_refined.graph, &gtr_refined.lengths, &NoopCancel)?;
      *part = updated;
    }

    for (label, refined) in [("JC69", &jc_refined), ("nonuniform-GTR", &gtr_refined)] {
      let mut total_tables = 0_usize;
      let mut after_exact_raw = 0_usize;
      let mut prop_exact_default = 0_usize;
      let mut prop_exact_dupe = 0_usize;
      let mut prop_tol_default = 0_usize;
      let mut prop_tol_dupe = 0_usize;
      let normalize_row = |row: &[f64]| -> Vec<f64> {
        let sum: f64 = row.iter().sum();
        if sum > 0.0 {
          row.iter().map(|&v| v / sum).collect()
        } else {
          row.to_vec()
        }
      };
      let norm_close = |fold: FoldTolerance, a: &SharedProfiles, b: &SharedProfiles| -> bool {
        a.len() == b.len()
          && izip!(a.iter(), b.iter()).all(|(x, y)| {
            x.state == y.state && fold.is_close(&normalize_row(&x.dis), &normalize_row(&y.dis))
          })
      };
      let norm_prop_exact = |a: &SharedProfiles, b: &SharedProfiles| -> bool {
        a.len() == b.len()
          && izip!(a.iter(), b.iter()).all(|(x, y)| {
            x.state == y.state
              && izip!(normalize_row(&x.dis), normalize_row(&y.dis)).all(|(u, v)| (u - v).abs() <= 1e-14)
          })
      };
      for part in &refined.partitions {
        let fold = part.partition.fold;
        for edge in refined.graph.get_edges() {
          let length = fix_branch_length(part.partition.total_length, refined.lengths[&edge.key()]);
          let exp_qt = part.gtr.expQt(length).t().to_owned();
          for msg in [
            &part.edges.backward[&edge.key()].msg_to_parent,
            &part.edges.forward[&edge.key()].msg_to_child,
          ] {
            total_tables += msg.shared.ranged.len();
            let prop = propagate_raw(&exp_qt, msg);
            let tables = prop.shared.ranged.profiles();
            after_exact_raw += tables.len();
            let mut exact_reps: Vec<&SharedProfiles> = Vec::new();
            let mut tol_reps: Vec<&SharedProfiles> = Vec::new();
            for table in tables {
              if norm_prop_exact(table, &prop.shared.default) {
                prop_exact_default += 1;
              } else if exact_reps.iter().any(|rep| norm_prop_exact(table, rep)) {
                prop_exact_dupe += 1;
              } else {
                exact_reps.push(table);
              }
              if norm_close(fold, table, &prop.shared.default) {
                prop_tol_default += 1;
              } else if tol_reps.iter().any(|rep| norm_close(fold, table, rep)) {
                prop_tol_dupe += 1;
              } else {
                tol_reps.push(table);
              }
            }
          }
        }
      }
      eprintln!(
        "{label}: before_prop {total_tables}, after_exact_raw {after_exact_raw}, extra_proportional (default {prop_exact_default}, dupe {prop_exact_dupe}), extra_tolerance (default {prop_tol_default}, dupe {prop_tol_dupe})"
      );
    }
    Ok(())
  }

  /// Profiles one fresh marginal pass (backward + forward) with `SPR_PRIMITIVES=summary|detail`.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_primitive_pass_on_data() -> Result<(), Report> {
    let Some(refined) = load()? else {
      return Ok(());
    };
    let part = refined.partitions[0].clone();
    let started = std::time::Instant::now();
    let (_updated, log_lh) = run_profiled(|| part.marginal_update(&refined.graph, &refined.lengths, &NoopCancel))?;
    eprintln!("marginal pass: log_lh {:.3} in {:.1?}", log_lh.value(), started.elapsed());
    Ok(())
  }

  /// Phase C exploration: (1) shadow distance/payload census across stored pass and transient SPR walk messages
  /// (JC69 and optionally nonuniform GTR via `SPR_GTR=1`), and (2) controlled A/B sweep across group-only and uniform
  /// folding tolerances measuring payload, work, wall time, likelihood error, candidate stability, and fresh-standard
  /// verified batch gain.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_group_fold_sweep_on_data() -> Result<(), Report> {
    use crate::partition::marginal::sparse::message::{
      ProductMergePolicy, PropagateMergePolicy, SHADOW_THRESHOLDS, with_group_fold_policies, with_shadow_fold_census,
      with_work_counters,
    };
    use crate::test_utils::make_nonuniform_gtr;

    struct Policy {
      name: &'static str,
      fold: FoldTolerance,
      group_def: Option<f64>,
      prod: ProductMergePolicy,
      prop: PropagateMergePolicy,
    }

    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let use_gtr = setting("SPR_GTR", 0) == 1;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    pool.install(|| -> Result<(), Report> {
      let (mut base_refined, _) = load_tree(&dir, &format!("{dir}/opt_pars.nwk"))?;
      if use_gtr {
        let gtr = make_nonuniform_gtr()?;
        for part in &mut base_refined.partitions {
          part.gtr = gtr.clone();
        }
      }
      let settings = settings();
      let seq_len = base_refined.partitions[0].partition.length;
      let scaled_tol = 0.1 / seq_len.to_f64_exact();
      let model_name = if use_gtr { "nonuniform-GTR" } else { "JC69" };
      eprintln!("=== Group Fold Exploration: {dir} ({model_name}, L={seq_len}, 0.1/L={scaled_tol:.2e}) ===");

      let run_pass = |fold: FoldTolerance,
                      group_def: Option<f64>,
                      prod: ProductMergePolicy,
                      prop: PropagateMergePolicy|
       -> Result<(Refined, Duration, usize, usize, usize), Report> {
        let mut copy = base_refined.clone();
        for part in &mut copy.partitions {
          part.partition.fold = fold;
        }
        let started = std::time::Instant::now();
        let passed = with_group_fold_policies(group_def, prod, prop, || {
          Refined::new(copy.graph, copy.lengths, copy.partitions, &NoopCancel)
        })?;
        let elapsed = started.elapsed();
        let mut tables = 0_usize;
        let mut spans = 0_usize;
        let mut explicit = 0_usize;
        for part in &passed.partitions {
          for edge in part.edges.backward.values() {
            tables += edge.msg_to_parent.shared.ranged.len();
            spans += edge.msg_to_parent.shared.ranged.spans().len();
            explicit += edge.msg_to_parent.variable.len();
          }
          for edge in part.edges.forward.values() {
            tables += edge.msg_to_child.shared.ranged.len();
            spans += edge.msg_to_child.shared.ranged.spans().len();
            explicit += edge.msg_to_child.variable.len();
          }
        }
        Ok((passed, elapsed, tables, spans, explicit))
      };

      // 1. Shadow distance & payload census under current production default (1e-8).
      let (std_pass_res, pass_census) = with_shadow_fold_census(scaled_tol, || {
        run_pass(
          FoldTolerance::default(),
          None,
          ProductMergePolicy::Approximate,
          PropagateMergePolicy::ExactRaw,
        )
      });
      let (std_refined, _, _, _, _) = std_pass_res?;
      let (std_cands, walk_census) = with_shadow_fold_census(scaled_tol, || std_refined.candidates(&settings));
      let std_cands = std_cands?;
      eprintln!("--- Shadow distance census (current 1e-8, cumulative collapsible tables at tol) ---");
      eprintln!(
        "phase\tmsgs\ttables\tspans\t0.1/L(def)\t1e-8(def)\t1e-7(def)\t1e-6(def)\t1e-5(def)\t1e-4(def)\t1e-3(def)\t1e-2(def)"
      );
      let print_bucket = |label: &str, b: &crate::partition::marginal::sparse::message::ShadowBucket| {
        let cols = (0..SHADOW_THRESHOLDS.len())
          .map(|k| format!("{}({})", b.collapsible_any[k], b.collapsible_default[k]))
          .join("\t");
        eprintln!(
          "{label}\t{}\t{}\t{}\t{}({})\t{cols}",
          b.messages, b.tables, b.spans, b.collapsible_scaled, b.collapsible_scaled_default
        );
      };
      for (phase, bucket) in &pass_census.by_phase {
        print_bucket(&format!("pass:{phase}"), bucket);
      }
      print_bucket("pass:prop_norm", &pass_census.propagated);
      for (phase, bucket) in &walk_census.by_phase {
        print_bucket(&format!("walk:{phase}"), bucket);
      }
      print_bucket("walk:prop_norm", &walk_census.propagated);

      // 2. Exact baseline (FoldTolerance::EXACT) for true log_lh error reference.
      let (exact_refined, exact_pass_t, exact_tbl, exact_sp, exact_exp) = run_pass(
        FoldTolerance::EXACT,
        None,
        ProductMergePolicy::Exact,
        PropagateMergePolicy::ExactRaw,
      )?;
      let exact_lh = exact_refined.log_lh;
      eprintln!(
        "EXACT reference: log_lh {exact_lh:.6}, pass {exact_pass_t:.1?}, stored tables {exact_tbl}, spans {exact_sp}, explicit {exact_exp}"
      );

      // Baseline candidate map (at current 1e-8) for candidate overlap & gain error comparison.
      let std_sel = select(&std_refined.graph, &std_cands, settings.margin)?;
      let std_cand_map: BTreeMap<(GraphEdgeKey, GraphEdgeKey), f64> = std_cands
        .iter()
        .map(|c| ((c.mv.pruned, c.mv.target), c.gain))
        .collect();
      let std_chosen_keys: Vec<(GraphEdgeKey, GraphEdgeKey)> = std_sel
        .chosen
        .iter()
        .map(|c| (c.mv.pruned, c.mv.target))
        .collect();
      let std_applied = std_refined.applied(&std_sel.chosen, &NoopCancel)?;
      let std_realised = std_applied.log_lh - std_refined.log_lh;

      // 3. Controlled A/B sweep: group-only policies and uniform FoldTolerance policies.
      let base_fold = FoldTolerance::default();
      let policies = [
        Policy {
          name: "grp:off",
          fold: base_fold,
          group_def: None,
          prod: ProductMergePolicy::Off,
          prop: PropagateMergePolicy::Off,
        },
        Policy {
          name: "grp:exact",
          fold: base_fold,
          group_def: None,
          prod: ProductMergePolicy::Exact,
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-8(cur)",
          fold: base_fold,
          group_def: None,
          prod: ProductMergePolicy::Approximate,
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:0.1/L",
          fold: base_fold,
          group_def: Some(scaled_tol),
          prod: ProductMergePolicy::Tolerance(scaled_tol),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-6",
          fold: base_fold,
          group_def: Some(1e-6),
          prod: ProductMergePolicy::Tolerance(1e-6),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-5",
          fold: base_fold,
          group_def: Some(1e-5),
          prod: ProductMergePolicy::Tolerance(1e-5),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-4",
          fold: base_fold,
          group_def: Some(1e-4),
          prod: ProductMergePolicy::Tolerance(1e-4),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-3",
          fold: base_fold,
          group_def: Some(1e-3),
          prod: ProductMergePolicy::Tolerance(1e-3),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "grp:1e-2",
          fold: base_fold,
          group_def: Some(1e-2),
          prod: ProductMergePolicy::Tolerance(1e-2),
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "all:0.1/L",
          fold: FoldTolerance {
            log_relative: 0.1,
            absolute: scaled_tol,
          },
          group_def: None,
          prod: ProductMergePolicy::Approximate,
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "all:1e-5",
          fold: FoldTolerance {
            log_relative: 0.1,
            absolute: 1e-5,
          },
          group_def: None,
          prod: ProductMergePolicy::Approximate,
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "all:1e-4",
          fold: FoldTolerance {
            log_relative: 0.1,
            absolute: 1e-4,
          },
          group_def: None,
          prod: ProductMergePolicy::Approximate,
          prop: PropagateMergePolicy::ExactRaw,
        },
        Policy {
          name: "all:1e-3",
          fold: FoldTolerance {
            log_relative: 0.1,
            absolute: 1e-3,
          },
          group_def: None,
          prod: ProductMergePolicy::Approximate,
          prop: PropagateMergePolicy::ExactRaw,
        },
      ];

      eprintln!(
        "--- Live A/B Sweep (std 1e-8 baseline: {} cands, {} chosen, std_realised {std_realised:.4}) ---",
        std_cands.len(),
        std_sel.chosen.len()
      );
      eprintln!(
        "policy\tpass_ms\ttbls\tspans\texpl\tlh_err_exact\tsrch_ms\tgroups\texpl_ev\tcands\trecall\tfp\tmax_gerr\tchosen_eq\tstd_gain\tgain_diff"
      );
      for policy in &policies {
        let (refined, pass_t, tbls, spans, expl) =
          run_pass(policy.fold, policy.group_def, policy.prod, policy.prop)?;
        let lh_err = refined.log_lh - exact_lh;
        let t0 = std::time::Instant::now();
        let (cands_res, work) = with_group_fold_policies(policy.group_def, policy.prod, policy.prop, || {
          with_work_counters(|| refined.candidates(&settings))
        });
        let search_t = t0.elapsed();
        let cands = cands_res?;
        let sel = select(&refined.graph, &cands, settings.margin)?;
        let cand_map: BTreeMap<(GraphEdgeKey, GraphEdgeKey), f64> = cands
          .iter()
          .map(|c| ((c.mv.pruned, c.mv.target), c.gain))
          .collect();
        let recall = std_cand_map.keys().filter(|k| cand_map.contains_key(*k)).count();
        let fp = cand_map.keys().filter(|k| !std_cand_map.contains_key(*k)).count();
        let max_gerr = std_cand_map
          .iter()
          .filter_map(|(k, &std_g)| cand_map.get(k).map(|&g| (g - std_g).abs()))
          .fold(0.0_f64, f64::max);
        let chosen_keys: Vec<(GraphEdgeKey, GraphEdgeKey)> = sel
          .chosen
          .iter()
          .map(|c| (c.mv.pruned, c.mv.target))
          .collect();
        let chosen_eq = chosen_keys == std_chosen_keys;
        // Verify chosen batch under fresh standard 1e-8 pass!
        let std_gain = if sel.chosen.is_empty() {
          0.0
        } else {
          let verified = std_refined.applied(&sel.chosen, &NoopCancel)?;
          verified.log_lh - std_refined.log_lh
        };
        eprintln!(
          "{}\t{:.1}\t{tbls}\t{spans}\t{expl}\t{lh_err:+.3e}\t{:.1}\t{}\t{}\t{}\t{recall}/{}\t{fp}\t{max_gerr:.2e}\t{chosen_eq}\t{std_gain:.4}\t{:+.4}",
          policy.name,
          pass_t.as_secs_f64() * 1e3,
          search_t.as_secs_f64() * 1e3,
          work.group_specs,
          work.explicit_evals,
          cands.len(),
          std_cand_map.len(),
          std_gain - std_realised
        );
      }
      Ok(())
    })
  }

  /// Sweeps polytomy saturation log-gap cutoffs across marginal passes (backward + forward) and SPR search,
  /// comparing payload, runtime, likelihood accuracy vs EXACT and -750, candidate recall/FP, and max gain drift.
  #[test]
  #[ignore = "measurement: needs SPR_DIR"]
  fn measure_saturation_sweep_on_data() -> Result<(), Report> {
    use crate::partition::marginal::sparse::message::with_work_counters;
    use crate::partition::marginal::sparse::vertex::with_saturation_config;
    use crate::test_utils::make_nonuniform_gtr;

    struct SatConfig {
      name: &'static str,
      gap: Option<f64>,
      pass_enabled: bool,
    }

    let Ok(dir) = std::env::var("SPR_DIR") else {
      return Ok(());
    };
    let use_gtr = setting("SPR_GTR", 0) == 1;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    pool.install(|| -> Result<(), Report> {
      let (mut base_refined, _) = load_tree(&dir, &format!("{dir}/opt_pars.nwk"))?;
      if use_gtr {
        let gtr = make_nonuniform_gtr()?;
        for part in &mut base_refined.partitions {
          part.gtr = gtr.clone();
        }
      }
      let settings = settings();
      let model_name = if use_gtr { "nonuniform-GTR" } else { "JC69" };
      eprintln!("=== Saturation Cutoff Sweep: {dir} ({model_name}) ===");

      let run_pass = |fold: FoldTolerance,
                      gap: Option<f64>,
                      pass_enabled: bool|
       -> Result<(Refined, Duration, usize, usize, usize), Report> {
        let mut copy = base_refined.clone();
        for part in &mut copy.partitions {
          part.partition.fold = fold;
        }
        let started = std::time::Instant::now();
        let passed = with_saturation_config(gap, pass_enabled, || {
          Refined::new(copy.graph, copy.lengths, copy.partitions, &NoopCancel)
        })?;
        let elapsed = started.elapsed();
        let (mut tbls, mut spans, mut expl) = (0_usize, 0_usize, 0_usize);
        for part in &passed.partitions {
          for edge in part.edges.backward.values() {
            tbls += edge.msg_to_parent.shared.ranged.len();
            spans += edge.msg_to_parent.shared.ranged.spans().len();
            expl += edge.msg_to_parent.variable.len();
          }
          for edge in part.edges.forward.values() {
            tbls += edge.msg_to_child.shared.ranged.len();
            spans += edge.msg_to_child.shared.ranged.spans().len();
            expl += edge.msg_to_child.variable.len();
          }
        }
        Ok((passed, elapsed, tbls, spans, expl))
      };

      let (exact_ref, _, _, _, _) = run_pass(FoldTolerance::EXACT, Some(-750.0), false)?;
      let exact_lh = exact_ref.log_lh;

      let (base_ref, _, _, _, _) = run_pass(FoldTolerance::default(), Some(-750.0), false)?;
      let base_lh = base_ref.log_lh;
      let base_cands = with_saturation_config(Some(-750.0), false, || base_ref.candidates(&settings))?;
      let base_sel = select(&base_ref.graph, &base_cands, settings.margin)?;
      let base_cand_map: BTreeMap<(GraphEdgeKey, GraphEdgeKey), f64> = base_cands
        .iter()
        .map(|c| ((c.mv.pruned, c.mv.target), c.gain))
        .collect();
      let base_chosen: Vec<(GraphEdgeKey, GraphEdgeKey)> = base_sel
        .chosen
        .iter()
        .map(|c| (c.mv.pruned, c.mv.target))
        .collect();
      let base_realised = with_saturation_config(Some(-750.0), false, || {
        Ok::<_, Report>(base_ref.applied(&base_sel.chosen, &NoopCancel)?.log_lh - base_ref.log_lh)
      })?;

      let configs = [
        SatConfig {
          name: "-750(no_pass)",
          gap: Some(-750.0),
          pass_enabled: false,
        },
        SatConfig {
          name: "-750(pass)",
          gap: Some(-750.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-150(pass)",
          gap: Some(-150.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-100(pass)",
          gap: Some(-100.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-80(pass)",
          gap: Some(-80.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-60(pass)",
          gap: Some(-60.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-50(pass)",
          gap: Some(-50.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-40(pass)",
          gap: Some(-40.0),
          pass_enabled: true,
        },
        SatConfig {
          name: "-35(pass)",
          gap: Some(-35.0),
          pass_enabled: true,
        },
      ];

      eprintln!(
        "config\tpass_ms\ttbls\tspans\texpl\td_exact\td_750\tsrch_ms\tgroups\texpl_ev\tcands\trecall\tfp\tmax_gerr\tchosen_eq\tstd_gain\tgain_diff"
      );
      for cfg in &configs {
        let (refined, pass_t, tbls, spans, expl) = run_pass(FoldTolerance::default(), cfg.gap, cfg.pass_enabled)?;
        let d_exact = refined.log_lh - exact_lh;
        let d_750 = refined.log_lh - base_lh;
        let t0 = std::time::Instant::now();
        let (cands_res, work) = with_saturation_config(cfg.gap, cfg.pass_enabled, || {
          with_work_counters(|| refined.candidates(&settings))
        });
        let search_t = t0.elapsed();
        let cands = cands_res?;
        let sel = select(&refined.graph, &cands, settings.margin)?;
        let cand_map: BTreeMap<(GraphEdgeKey, GraphEdgeKey), f64> = cands
          .iter()
          .map(|c| ((c.mv.pruned, c.mv.target), c.gain))
          .collect();
        let recall = base_cand_map.keys().filter(|k| cand_map.contains_key(*k)).count();
        let fp = cand_map.keys().filter(|k| !base_cand_map.contains_key(*k)).count();
        let max_gerr = base_cand_map
          .iter()
          .filter_map(|(k, &std_g)| cand_map.get(k).map(|&g| (g - std_g).abs()))
          .fold(0.0_f64, f64::max);
        let chosen_keys: Vec<(GraphEdgeKey, GraphEdgeKey)> = sel
          .chosen
          .iter()
          .map(|c| (c.mv.pruned, c.mv.target))
          .collect();
        let chosen_eq = chosen_keys == base_chosen;
        let std_gain = if sel.chosen.is_empty() {
          0.0
        } else {
          with_saturation_config(Some(-750.0), false, || {
            Ok::<_, Report>(base_ref.applied(&sel.chosen, &NoopCancel)?.log_lh - base_ref.log_lh)
          })?
        };
        eprintln!(
          "{}\t{:.1}\t{tbls}\t{spans}\t{expl}\t{d_exact:+.3e}\t{d_750:+.3e}\t{:.1}\t{}\t{}\t{}\t{recall}/{}\t{fp}\t{max_gerr:.2e}\t{chosen_eq}\t{std_gain:.4}\t{:+.4}",
          cfg.name,
          pass_t.as_secs_f64() * 1e3,
          search_t.as_secs_f64() * 1e3,
          work.group_specs,
          work.explicit_evals,
          cands.len(),
          base_cand_map.len(),
          std_gain - base_realised
        );
      }
      Ok(())
    })
  }
}
