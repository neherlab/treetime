#[test]
#[ignore = "benchmark with ANCESTRAL_BENCH_DIR"]
fn benchmark_ancestral_phases() -> Result<(), Report> {
  use crate::seq::gap_fill::{GapFill, apply_gap_fill};
  use std::time::Instant;
  use treetime_primitives::AsciiChar;

  let input = PathBuf::from(std::env::var("ANCESTRAL_BENCH_DIR")?);
  let parsed = nwk_read(std::fs::read(input.join("opt_pars.nwk"))?.as_slice())?;
  let mut records = nuc_records(&std::fs::read_to_string(input.join("aln.fa"))?)?;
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
  let lengths = branch_lengths_or_zero(&parsed.branch_lengths);

  let start = Instant::now();
  let inputs = leaf_seq_inputs(&parsed.graph, &parsed.names, records);
  let fitch = create_fitch_partition(&parsed.graph, alphabet, inputs, &NoopCancel)?;
  let fitch_elapsed = start.elapsed();

  let start = Instant::now();
  let (partition, states) = fitch.into_marginal_sparse(&parsed.graph)?;
  let reconstruction = SparseReconstruction::seeded(partition, model, states);
  let setup_elapsed = start.elapsed();

  let start = Instant::now();
  let (_reconstruction, likelihood) = reconstruction.marginal_update(&parsed.graph, &lengths, &NoopCancel)?;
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
