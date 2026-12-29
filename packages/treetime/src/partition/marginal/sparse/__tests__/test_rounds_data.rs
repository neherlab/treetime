//! Measurements of SPR rounds on real data, for `kb/proposals/spr-move-selection.md`. Ignored: they need a directory
//! with a tree whose branch lengths are optimised (`opt_pars.nwk`) and its alignment (`aln.fa`), given as `SPR_DIR`.
//! Settings come from `SPR_RADIUS`, `SPR_SLACK`, `SPR_ROUNDS`, `SPR_MARGIN`, `SPR_TOLERANCE` and `SPR_EXACT`.

#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::rounds::{Candidate, Footprint, Refined, RoundSettings, select};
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

  pub(crate) fn settings() -> RoundSettings {
    RoundSettings {
      radius: setting("SPR_RADIUS", 10),
      slack: setting("SPR_SLACK", 0),
      shortlist: setting("SPR_SHORTLIST", 3),
      min_gain: setting("SPR_MIN_GAIN", 0.1),
      margin: setting("SPR_MARGIN", 0),
      tolerance: setting("SPR_TOLERANCE", 1e-3),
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
}
