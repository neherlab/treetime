use crate::alphabet::alphabet::Alphabet;
use crate::build::fitch_partition::fitch_partition;
use crate::build::params::NativeParsimonyParams;
use crate::build::pipeline::build_native_parsimony;
use crate::build::samples::Samples;
use crate::cancel::NoopCancel;
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::fitch::passes::create_fitch_partition;
use crate::progress::NoopProgress;
use crate::seq::alignment::NodeSeqInput;
use eyre::Report;
use itertools::izip;
use proptest::prelude::{Just, Strategy, prop, prop_oneof};
use treetime_graph::key_map::NodeMap;
use treetime_io::nwk::NwkParse;
use treetime_primitives::{AsciiChar, Seq};

/// Random states with gap blocks that random subsets of the samples share, so that a tree of them carries indels
pub(crate) fn gen_alignment_with_indels() -> impl Strategy<Value = Vec<Seq>> {
  (4_usize..=12, 8_usize..=32)
    .prop_flat_map(|(n_samples, length)| {
      let rows = prop::collection::vec(prop::collection::vec(gen_state(), length), n_samples);
      let blocks = prop::collection::vec(
        (0..length, 1..=length, prop::collection::vec(prop::bool::ANY, n_samples)),
        0..=4,
      );
      (rows, blocks)
    })
    .prop_map(|(mut rows, blocks)| {
      for (start, width, members) in blocks {
        for (row, member) in rows.iter_mut().zip(members) {
          if member {
            let end = (start + width).min(row.len());
            row[start..end].fill(AsciiChar::from_byte_unchecked(b'-'));
          }
        }
      }
      rows.into_iter().map(|row| row.into_iter().collect()).collect()
    })
}

fn gen_state() -> impl Strategy<Value = AsciiChar> {
  let state = |byte: u8| Just(AsciiChar::from_byte_unchecked(byte));
  prop_oneof![
    20 => state(b'A'),
    20 => state(b'C'),
    20 => state(b'G'),
    20 => state(b'T'),
    6 => state(b'N'),
    3 => state(b'-'),
    3 => state(b'R'),
    3 => state(b'Y'),
  ]
}

/// A native parsimony tree of the named sequences, with the Fitch partition the passes build from the alignment and
/// the one the build gives from its samples, whose nodes other than the root carry no sequence
pub(crate) struct BuiltPartitions {
  pub(crate) tree: NwkParse,
  pub(crate) from_alignment: PartitionFitch,
  pub(crate) from_samples: PartitionFitch,
}

pub(crate) fn built_partitions(names: &[String], seqs: &[Seq]) -> Result<BuiltPartitions, Report> {
  let alphabet = Alphabet::default();
  let samples = Samples::encode(izip!(names.iter().cloned(), seqs).map(Ok), &alphabet, &NoopCancel)?;
  let native = build_native_parsimony(
    samples,
    &alphabet,
    &NativeParsimonyParams::default(),
    1,
    &NoopCancel,
    &NoopProgress,
  )?;
  let tree = native.tree;
  let from_samples = fitch_partition(&native.samples, &tree.graph, &tree.names, &alphabet, &NoopCancel)?;
  let inputs = tree
    .graph
    .get_leaves()
    .map(|leaf| -> Result<_, Report> {
      let name = tree.names[leaf.key()].to_owned();
      let sample = names
        .iter()
        .position(|other| *other == name)
        .ok_or_else(|| eyre::eyre!("Leaf '{name}' names no sample"))?;
      let input = NodeSeqInput {
        name,
        seq: Some(seqs[sample].clone()),
      };
      Ok((leaf.key(), input))
    })
    .collect::<Result<NodeMap<_>, Report>>()?;
  let from_alignment = create_fitch_partition(&tree.graph, alphabet, inputs, &NoopCancel)?;
  Ok(BuiltPartitions {
    tree,
    from_alignment,
    from_samples,
  })
}
