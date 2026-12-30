//! Measurements of SPR rounds on real data, for `kb/proposals/spr-move-selection.md`. Ignored: they need a directory
//! with a tree whose branch lengths are optimised (`opt_pars.nwk`) and its alignment (`aln.fa`), given as `SPR_DIR`.
//! Settings come from `SPR_RADIUS`, `SPR_SLACK`, `SPR_ROUNDS`, `SPR_MARGIN`, `SPR_TOLERANCE` and `SPR_EXACT`.

#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::sparse::message::without_merging_missing;
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::placement::{FitSettings, Placements, audit_zero_arms};
  use crate::partition::marginal::sparse::rounds::{Candidate, Footprint, Refined, RoundSettings, select};
  use crate::partition::storage::sparse::{SharedProfiles, SharedTable};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{nuc_records, run_sparse_marginal_with_total_length};
  use eyre::Report;
  use itertools::{Itertools, izip};
  use std::collections::{BTreeMap, BTreeSet, VecDeque};
  use std::str::FromStr;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkNodeComments, NwkParse, NwkWriteOptions, nwk_read, nwk_write_str};
  use treetime_utils::cast::ToF64Exact;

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
    let records = nuc_records(&std::fs::read_to_string(format!("{dir}/aln.fa"))?)?;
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
        .filter_map(|part| part.partition.obs_edges.get(edge))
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
    tables: &[&SharedTable],
    fold: FoldTolerance,
    canonical: &[treetime_primitives::AsciiChar],
  ) {
    census.tables += tables.len();
    census.max_tables = census.max_tables.max(tables.len());
    census.profiles += tables.iter().map(|table| table.profiles.len()).sum::<usize>();
    census.ranges += tables.iter().map(|table| table.ranges.len()).sum::<usize>();
    let key_state = canonical.iter().copied().max_by_key(|&state| {
      tables
        .iter()
        .filter(|table| table.profiles.get(state).is_some())
        .count()
    });
    let key_of = |table: &SharedTable| {
      key_state.and_then(|state| {
        let index = canonical.iter().position(|&c| c == state)?;
        table.profiles.get(state).map(|profile| profile.dis[index])
      })
    };
    let (mut keyed, unkeyed): (Vec<_>, Vec<_>) = tables
      .iter()
      .map(|&table| (key_of(table), table))
      .partition(|(key, _)| key.is_some());
    keyed.sort_by(|a, b| a.0.unwrap_or(0.0).total_cmp(&b.0.unwrap_or(0.0)));
    let mut sets: Vec<(f64, SharedProfiles, Vec<(usize, usize)>)> = vec![];
    for (key, table) in keyed.into_iter().chain(unkeyed) {
      let key = key.unwrap_or(f64::NAN);
      let found = sets.iter_mut().rev().find(|(rep_key, rep, _)| {
        (key.is_nan() || rep_key.is_nan() || key - *rep_key <= fold.absolute) && compatible(fold, rep, &table.profiles)
      });
      match found {
        Some((_, rep, ranges)) => {
          for profile in table.profiles.iter() {
            if rep.get(profile.state).is_none() {
              rep.insert(profile.state, profile.count, profile.dis.clone());
            }
          }
          ranges.extend(table.ranges.iter().copied());
        },
        None => sets.push((key, table.profiles.clone(), table.ranges.to_vec())),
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
        merge_tables(
          &mut backward,
          &message.shared.ranged.tables().iter().collect_vec(),
          fold,
          &canonical,
        );
        let down = &part.edges.forward[&edge.key()].msg_to_child;
        let (kept, other): (Vec<_>, Vec<_>) = down
          .shared
          .ranged
          .tables()
          .iter()
          .partition(|table| contained(&table.ranges, &up.child_no_data));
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
    for merge in [false, true] {
      let (refined, _) = pool.install(|| {
        let go = || load_tree(&dir, &format!("{dir}/opt_pars.nwk"));
        if merge { go() } else { without_merging_missing(go) }
      })?;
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
          let tables = message.shared.ranged.tables();
          let intervals = tables.iter().map(|table| table.ranges.len()).sum::<usize>();
          entry.0 += tables.len();
          entry.1 += intervals;
          entry.2 += size_of_val(tables) + intervals * size_of::<(usize, usize, usize)>();
          for table in tables {
            if seen.insert(table.ranges.as_ptr()) {
              entry.2 += 2 * size_of::<usize>() + table.ranges.len() * size_of::<(usize, usize)>();
            }
            assert!(table.profiles.iter().all(|profile| !profile.dis.spilled()));
          }
        }
      }
      for (name, (tables, intervals, bytes)) in census {
        eprintln!(
          "merge {merge}, downward tables {name}: {tables} tables, {intervals} intervals, {:.2} MiB retained",
          bytes.to_f64_exact() / 1048576.0
        );
      }
      if merge {
        approximate_merge_census(&refined)?;
      }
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
        for table in message.shared.ranged.tables() {
          let rows = || {
            table
              .profiles
              .iter()
              .filter_map(|profile| default.get(profile.state).map(|base| (profile, base)))
          };
          let class = if !contained(&table.ranges, child_no_data) {
            "observed"
          } else if contained(&table.ranges, parent_no_data) {
            if rows().all(|(profile, base)| fold.is_close(&profile.dis, &base.dis)) {
              "inherited, within tolerance of the default"
            } else {
              "inherited, other"
            }
          } else if rows().all(|(profile, base)| same_bits(&profile.dis, &base.dis)) {
            "newly missing, already merged"
          } else {
            let explicit = table
              .ranges
              .iter()
              .any(|&(start, end)| message.variable.keys().any(|&pos| start <= pos && pos < end));
            match (
              rows().all(|(profile, base)| fold.is_close(&profile.dis, &base.dis)),
              rows().all(|(profile, base)| profile.count == 0 || fold.is_close(&profile.dis, &base.dis)),
              explicit,
            ) {
              (true, _, false) => "newly missing, within tolerance on all rows",
              (true, _, true) => "newly missing, within tolerance on all rows, with an explicit site",
              (false, true, _) => "newly missing, within tolerance on occupied rows only",
              (false, false, _) => "newly missing, outside tolerance",
            }
          };
          let entry = census.entry(class).or_default();
          entry.0 += 1;
          entry.1 += table.ranges.len();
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
        part.partition.obs_edges[&edge]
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
}
