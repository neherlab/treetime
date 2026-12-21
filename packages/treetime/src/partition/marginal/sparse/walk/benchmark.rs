//! Release benchmark driven by test_scripts/benchmark_sparse_screen.py.
//! Compare unoptimised placements on the exact same ordered target list.
use super::local::Screen;
use super::{Found, PrunedSite, RegraftWalker, Walk, WalkScores};
use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::NoopCancel;
use crate::optimize::params::RegraftSettings;
use crate::partition::fitch::passes::create_fitch_partition;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::test_utils::{NUC_ALPHABET, leaf_seq_inputs, make_nonuniform_gtr};
use eyre::{Report, ensure};
use itertools::Itertools;
use std::collections::BTreeMap;
use std::env;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::time::{Duration, Instant};
use treetime_graph::edge::GraphEdgeKey;
use treetime_io::fasta::fasta_read;
use treetime_io::nwk::{NwkParse, nwk_read};
use treetime_primitives::AlignmentRecord;

fn rss_kib() -> usize {
  std::fs::read_to_string("/proc/self/status")
    .unwrap_or_default()
    .lines()
    .find(|line| line.starts_with("VmRSS:"))
    .and_then(|line| line.split_whitespace().nth(1)?.parse().ok())
    .unwrap_or_default()
}

#[test]
#[ignore = "release comparison of the local and grouped SPR screens"]
fn benchmark_sparse_screen() -> Result<(), Report> {
  let dir = std::path::PathBuf::from(env::var("SPR_INPUT")?);
  let method = env::var("SPR_METHOD")?;
  let NwkParse {
    graph,
    names,
    branch_lengths,
    ..
  } = nwk_read(File::open(dir.join("bench.tree"))?)?;
  let lengths = branch_lengths_or_zero(&branch_lengths);
  let aln = fasta_read(BufReader::new(File::open(dir.join("bench.fa"))?), &*NUC_ALPHABET)?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect_vec();
  let inputs = leaf_seq_inputs(&graph, &names, aln);
  ensure!(
    graph.get_leaves().all(|n| inputs[&n.key()].seq.is_some()),
    "Unmatched leaf"
  );
  let fitch = create_fitch_partition(&graph, NUC_ALPHABET.clone(), inputs, &NoopCancel)?;
  let (partition, states) = fitch.into_marginal_sparse(&graph)?;
  let model = make_nonuniform_gtr()?;
  let mut out = BufWriter::new(File::create(env::var("SPR_OUTPUT")?)?);
  let ids: BTreeMap<_, _> = graph.get_edges().map(|e| (e.key().as_usize(), e.key())).collect();
  let mut search_time = Duration::ZERO;
  let mut filter_time = Duration::ZERO;
  let start = Instant::now();
  let setup;
  let resident;
  if method == "star" {
    drop(states);
    let mut screen = Screen::new(&graph, &lengths, [(&partition, &model)])?;
    ensure!(graph.num_leaves() == ids.len());
    setup = start.elapsed();
    for &pruned in ids.values() {
      let targets = ids.values().copied().filter(|e| *e != pruned).collect_vec();
      let start = Instant::now();
      let scores = screen.scores(pruned, &targets)?;
      search_time += start.elapsed();
      ensure!(scores.len() == ids.len());
      std::hint::black_box(scores);
    }
    resident = rss_kib();
  } else if method == "grouped" {
    let (part, _) =
      SparseReconstruction::seeded(partition, model, states).marginal_update(&graph, &lengths, &NoopCancel)?;
    let walker = RegraftWalker::new(std::slice::from_ref(&part), &graph, &lengths)?;
    setup = start.elapsed();
    let params = RegraftSettings {
      max_radius: env::var("SPR_RADIUS")?.parse()?,
      drop: f64::INFINITY,
      optimize: 0,
      ..RegraftSettings::default()
    };
    let slack = env::var("SPR_SLACK")?.parse()?;
    for &pruned in ids.values() {
      let (parent, _) = graph.edge_endpoints(pruned)?;
      if parent == walker.tree.root() && walker.tree.children(parent).len() == 2 {
        continue;
      }
      let start = Instant::now();
      let mut walk = Walk {
        parts: walker.parts,
        states: &walker.states,
        tree: &walker.tree,
        root_edges: walker.root_edges,
        branch_lengths: &lengths,
        params,
        site: PrunedSite::new(&graph, walker.tree.schedule(), pruned)?,
        targets: None,
      };
      walk.targets = Some(walk.parsimony_targets(slack)?);
      filter_time += start.elapsed();
      let start = Instant::now();
      let mut found = Found {
        trace: Some(WalkScores::default()),
        ..Found::new(0)
      };
      match walk.site.above {
        Some(above) if walk.site.binary => walk.walk_joined_edge(above, &mut found)?,
        _ => walk.walk_polytomy(&mut found)?,
      };
      search_time += start.elapsed();
      let trace = found.trace.unwrap().regrafts;
      for r in &trace {
        writeln!(
          out,
          "{} {} {}",
          pruned.as_usize(),
          r.edge.as_usize(),
          r.log_lh - trace[0].log_lh
        )?;
      }
    }
    resident = rss_kib();
  } else {
    drop(states);
    let mut screen = Screen::new(&graph, &lengths, [(&partition, &model)])?;
    setup = start.elapsed();
    let mut targets = Vec::<GraphEdgeKey>::new();
    let mut replay = |edge, targets: &[GraphEdgeKey]| -> Result<(), Report> {
      let start = Instant::now();
      let scores = screen.scores(edge, &targets[1..])?;
      search_time += start.elapsed();
      ensure!(scores.len() == targets.len());
      for (target, s) in targets.iter().zip(&scores) {
        writeln!(
          out,
          "{} {} {}",
          edge.as_usize(),
          target.as_usize(),
          s.conditional - scores[0].conditional
        )?;
      }
      Ok(())
    };
    let mut last = None;
    for line in BufReader::new(File::open(env::var("SPR_REFERENCE")?)?).lines() {
      let line = line?;
      let mut fields = line.split_whitespace();
      let pruned = ids[&fields.next().unwrap().parse::<usize>()?];
      if let Some(prev) = last
        && prev != pruned
      {
        replay(prev, &targets)?;
        targets.clear();
      }
      targets.push(ids[&fields.next().unwrap().parse::<usize>()?]);
      last = Some(pruned);
    }
    replay(last.unwrap(), &targets)?;
    resident = rss_kib();
  }
  out.flush()?;
  eprintln!(
    "SCREEN {} {} {} {} {}",
    graph.num_leaves(),
    setup.as_micros(),
    filter_time.as_micros(),
    search_time.as_micros(),
    resident
  );
  Ok(())
}

#[test]
fn test_local_wide_matches_direct_products() -> Result<(), Report> {
  // Two adjacent polytomies exercise both direct exclusions and a
  // changed incoming message after pruning at the other node.
  let group = |start: usize| (start..start + 8).map(|i| format!("t{i}:0.001")).join(",");
  let newick = format!("(({}):0.002,{},t16:0.003);", group(0), group(8));
  let NwkParse {
    graph,
    names,
    branch_lengths,
    ..
  } = nwk_read(newick.as_bytes())?;
  let fasta = (0..17)
    .map(|i| {
      let mut seq = b"ACGT".repeat(16);
      seq[i..i + 7].fill(if i % 2 == 0 { b'-' } else { b'N' });
      seq[25..40].fill(b'N');
      if i == 2 || i == 3 {
        seq[26] = b'G';
      }
      if i == 8 || i == 15 {
        seq[27] = b'C';
      }
      if i == 1 {
        seq[28] = b'R';
      }
      if i % 3 == 0 {
        seq[44] = b'G';
      }
      seq[45 + i] = b'T';
      format!(">t{i}\n{}\n", String::from_utf8(seq).unwrap())
    })
    .join("");
  let aln = fasta_read(fasta.as_bytes(), &*NUC_ALPHABET)?
    .into_iter()
    .map(AlignmentRecord::from)
    .collect_vec();
  let lengths = branch_lengths_or_zero(&branch_lengths);
  let model = make_nonuniform_gtr()?;
  let fitch = create_fitch_partition(
    &graph,
    NUC_ALPHABET.clone(),
    leaf_seq_inputs(&graph, &names, aln),
    &NoopCancel,
  )?;
  let (part, _) = fitch.into_marginal_sparse(&graph)?;
  let mut direct = Screen::new(&graph, &lengths, [(&part, &model)])?;
  direct.share_from = usize::MAX;
  let mut shared = Screen::new(&graph, &lengths, [(&part, &model)])?;
  let leaves = graph
    .get_leaves()
    .map(|n| graph.node_parent(n.key()).unwrap().unwrap().1)
    .collect_vec();
  for &pruned in leaves.iter().chain(leaves.iter().rev()) {
    let targets = graph
      .get_edges()
      .map(|e| e.key())
      .filter(|e| *e != pruned)
      .collect_vec();
    let baseline = direct.scores(pruned, &targets)?;
    let scores = shared.scores(pruned, &targets)?;
    for (a, b) in baseline.iter().zip(&scores) {
      assert_eq!(
        (a.fixed, a.explicit, a.empty_edges),
        (b.fixed, b.explicit, b.empty_edges)
      );
      assert!((a.conditional - b.conditional).abs() < 1e-9, "{pruned} {a:?} {b:?}");
    }
  }
  Ok(())
}
