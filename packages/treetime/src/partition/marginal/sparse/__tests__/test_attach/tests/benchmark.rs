#[cfg(test)]
mod tests {
  use super::super::{CLEAN, POLYTOMIES, SUBTREE_GAP_RUN, SUBTREE_N_RUN, Split, TREE, Tree, WIDE};
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::optimize::params::RegraftSettings;
  use crate::optimize::topology::regraft::regraft_moves_in_partitions;
  use crate::partition::marginal::sparse::regraft_round::{non_overlapping, propose_moves};
  use eyre::Report;
  use itertools::Itertools;
  use std::hint::black_box;
  use std::time::Instant;

  #[test]
  #[ignore = "release benchmark for sparse regrafting"]
  fn benchmark_regraft() -> Result<(), Report> {
    for (tree, case) in [(TREE, CLEAN), (WIDE, SUBTREE_N_RUN), (POLYTOMIES, SUBTREE_GAP_RUN)] {
      let tree = Tree::new(tree, case)?;
      let (_, parts) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
      let lengths = branch_lengths_or_zero(&tree.branch_lengths);
      for optimize in [0, 3] {
        let params = RegraftSettings {
          min_gain: 1e-3,
          max_radius: 6,
          drop: 10.0,
          optimize,
          slack: Some(2),
        };
        let start = Instant::now();
        let mut count = 0;
        for _ in 0..50 {
          let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
          count += proposed.places;
          black_box(proposed);
        }
        let elapsed = start.elapsed();
        let proposed = propose_moves(&parts, &tree.graph, &lengths, params, &NoopCancel)?;
        let chosen = non_overlapping(&tree.graph, proposed.moves)?;
        let (mut graph, mut moved, mut local) = (tree.graph.clone(), lengths.clone(), parts.clone());
        regraft_moves_in_partitions(&mut graph, &mut local, &mut moved, &chosen)?;
        eprintln!(
          "REG {optimize} {count} {} {:?} {:?}",
          elapsed.as_micros(),
          chosen.len(),
          chosen.iter().map(|m| m.gain).collect_vec()
        );
      }
    }
    Ok(())
  }
}
