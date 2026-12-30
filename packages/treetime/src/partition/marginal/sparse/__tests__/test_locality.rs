#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::storage::sparse::{SharedProfiles, SparseSeqDistribution};
  use crate::test_utils::{NUC_ALPHABET, nuc_records, run_sparse_marginal_with_total_length};
  use eyre::Report;
  use itertools::{Itertools, izip};
  use std::fmt::Write;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::AsciiChar;

  const TREE: &str = "(((A:L,B:L)n1:L,(C:L,D:L)n2:L)n3:L,((E:L,F:L)n4:L,(G:L,H:L)n5:L)n6:L)root;";
  const SEQ: &str = "ACGTACGTAC";
  const MISSING: [(&str, usize, usize); 3] = [("A", 2, 6), ("C", 3, 7), ("D", 5, 9)];

  fn normalized(dis: &[f64]) -> Vec<f64> {
    let sum = dis.iter().sum::<f64>();
    dis.iter().map(|x| x / sum).collect()
  }

  fn distance(a: &[f64], b: &[f64]) -> f64 {
    izip!(normalized(a), normalized(b))
      .map(|(x, y)| (x - y).abs())
      .fold(0.0, f64::max)
  }

  fn row(dis: &[f64]) -> String {
    normalized(dis).iter().map(|x| format!("{x:.3e}")).join(" ")
  }

  fn describe(message: &SparseSeqDistribution) -> Result<String, Report> {
    let default = &message.shared.default;
    let deviation = |profiles: &SharedProfiles| {
      profiles
        .iter()
        .filter_map(|profile| default.get(profile.state).map(|base| distance(&profile.dis, &base.dis)))
        .fold(0.0, f64::max)
    };
    let mut out = String::new();
    let counts = |profiles: &SharedProfiles| profiles.iter().map(|p| format!("{}{}", p.state, p.count)).join(",");
    writeln!(out, "    default [{}]", counts(default))?;
    for profile in default.iter() {
      writeln!(out, "      {} {}", profile.state, row(&profile.dis))?;
    }
    for table in message.shared.ranged.tables() {
      writeln!(
        out,
        "    table {:?} [{}] max deviation from default {:.2e}",
        table.ranges,
        counts(&table.profiles),
        deviation(&table.profiles)
      )?;
      for profile in table.profiles.iter() {
        writeln!(out, "      {} {}", profile.state, row(&profile.dis))?;
      }
    }
    for (pos, entry) in message.variable.iter() {
      let base = message
        .shared_at(*pos, entry.state)
        .map_or(f64::NAN, |base| distance(entry.dis, &base.dis));
      writeln!(
        out,
        "    explicit {pos} {} {} deviation from shared row {base:.2e}",
        entry.state,
        row(entry.dis)
      )?;
    }
    Ok(out)
  }

  fn positions(message: &SparseSeqDistribution) -> Result<String, Report> {
    let alphabet = &*NUC_ALPHABET;
    let mut source = String::from("    source");
    let mut off = String::from("    off   ");
    for (pos, letter) in SEQ.bytes().enumerate() {
      let state = AsciiChar::from_byte_unchecked(letter);
      let tag = if message.variable.get(pos).is_some() {
        "x".to_owned()
      } else {
        message
          .shared
          .ranged
          .index_at(pos)
          .map_or_else(|| "d".to_owned(), |table| format!("t{table}"))
      };
      let mass = message
        .profile_at(pos, state)
        .zip(alphabet.index(state).ok())
        .map_or(f64::NAN, |(dis, index)| 1.0 - normalized(dis)[index]);
      write!(source, " {tag:>8}")?;
      write!(off, " {mass:>8.1e}")?;
    }
    Ok(format!("{source}\n{off}\n"))
  }

  #[test]
  #[ignore = "prints the messages of a small tree with missing ranges"]
  fn print_missing_range_messages() -> Result<(), Report> {
    let mut fasta = String::new();
    for name in ["A", "B", "C", "D", "E", "F", "G", "H"] {
      let mut seq = SEQ.as_bytes().to_vec();
      for &(_, start, end) in MISSING.iter().filter(|(tip, ..)| *tip == name) {
        seq[start..end].fill(b'N');
      }
      writeln!(fasta, ">{name}\n{}", String::from_utf8(seq)?)?;
    }
    let records = nuc_records(&fasta)?;
    for length in [1e-2, 1e-3, 1e-4] {
      let parsed = nwk_read(TREE.replace('L', &length.to_string()).as_bytes())?;
      let (log_lh, run) = run_sparse_marginal_with_total_length(
        &parsed.graph,
        &parsed.branch_lengths,
        &parsed.names,
        &records,
        jc69(JC69Params::default())?,
        FoldTolerance::default(),
        Some(30_000),
      )?;
      eprintln!("===== branch length {length}, log-likelihood {log_lh:.6}");
      eprintln!(
        "    pos   {}",
        SEQ
          .chars()
          .enumerate()
          .map(|(pos, letter)| format!(" {:>8}", format!("{pos}{letter}")))
          .join("")
      );
      for edge in parsed.graph.get_edges() {
        let key = edge.key();
        let (parent, child) = parsed.graph.edge_endpoints(key)?;
        let (parent, child) = (&parsed.names[parent], &parsed.names[child]);
        let backward = &run.edges.backward[&key];
        eprintln!("  up {child} -> {parent}, child no data {:?}", backward.child_no_data);
        eprint!("{}", positions(&backward.msg_to_parent)?);
        eprint!("{}", describe(&backward.msg_to_parent)?);
        eprintln!("  down {parent} -> {child}");
        eprint!("{}", positions(&run.edges.forward[&key].msg_to_child)?);
        eprint!("{}", describe(&run.edges.forward[&key].msg_to_child)?);
      }
    }
    Ok(())
  }
}
