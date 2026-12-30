#[test]
#[ignore = "benchmark with ANCESTRAL_BENCH_DIR"]
fn benchmark_ancestral_phases() -> Result<(), Report> {
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::seq::gap_fill::{GapFill, apply_gap_fill};
  use std::path::PathBuf;
  use std::time::Instant;
  use treetime_primitives::AsciiChar;

  let input = PathBuf::from(std::env::var("ANCESTRAL_BENCH_DIR")?);
  let graph: GraphAncestral = nwk_read_str(&std::fs::read_to_string(input.join("opt_pars.nwk"))?)?;
  let mut records = read_many_fasta_str(&std::fs::read_to_string(input.join("aln.fa"))?, &*NUC_ALPHABET)?;
  for record in &mut records {
    apply_gap_fill(
      &mut record.seq,
      GapFill::OnlyTerminal,
      AsciiChar::from_byte_unchecked(b'-'),
      AsciiChar::from_byte_unchecked(b'N'),
    );
  }
  let alphabet = Alphabet::new(AlphabetName::Nuc)?;
  let model = jc69(JC69Params::default())?;
  let lengths = profile_branch_lengths(&graph);

  let start = Instant::now();
  let fitch = create_fitch_partition(&graph, 0, alphabet, &records)?;
  let fitch_elapsed = start.elapsed();

  let start = Instant::now();
  let partitions = [Arc::new(RwLock::new(fitch.into_marginal_sparse(model, &graph)?))];
  let setup_elapsed = start.elapsed();

  let start = Instant::now();
  let likelihood = marginal_update(&graph, &lengths, &partitions)?;
  let marginal_elapsed = start.elapsed();
  eprintln!(
    "ancestral_bench\t{}\t{}\t{}\t{:.12}",
    fitch_elapsed.as_nanos(),
    setup_elapsed.as_nanos(),
    marginal_elapsed.as_nanos(),
    likelihood.value()
  );
  Ok(())
}
