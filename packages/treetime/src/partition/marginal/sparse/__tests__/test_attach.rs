#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::optimize::likelihood::evaluate_partitions_log_lh_only;
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::attach::{
    AttachLengths, KeyedMessage, KeyedSiteTable, edge_key_changes, outside_message,
  };
  use crate::partition::marginal::sparse::walk::{Regraft, WalkParams, apply_regraft, regraft_scores};
  use crate::test_utils::{NUC_ALPHABET, make_nonuniform_gtr, run_sparse_marginal, sparse_log_lh_accuracy};
  use eyre::Report;
  use itertools::{Itertools, izip};
  use rstest::rstest;
  use treetime_graph::edge::GraphEdgeKey;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_io::fasta::fasta_read;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AlignmentRecord;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::{make_report, pretty_assert_abs_diff_eq};

  const NAMES: [&str; 7] = ["A", "B", "C", "D", "E", "F", "G"];

  /// The tree that holds the subtree at its original place
  const TREE: &str = "(((A:0.1,B:0.2)AB:0.1,(C:0.15,(D:0.1,E:0.2)DE:0.05)CDE:0.1)X:0.05,(F:0.3,G:0.1)FG:0.2)root;";

  /// Sequences of A to G
  type Case = [&'static str; 7];

  #[rustfmt::skip]
  const CLEAN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const SUBTREE_N_RUN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTNNNNNNGTACGTACCTACGT",
    "ACGTTCGTACNNNNNTACCTACGT", "NNNNTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const SUBTREE_GAP_RUN: Case = [
    "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGT------GTACGTACCTACGT",
    "ACGTTCGTAC-----TACCTACGT", "----TCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTGCGA",
  ];
  #[rustfmt::skip]
  const TARGET_WITHOUT_DATA: Case = [
    "ACGTNNNNNCGTACGTACGTACGT", "ACGTNNNNNCGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGA", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGT------GTACGTGCGT", "TCGTACGTAC-----TACGTGCGA",
  ];
  #[rustfmt::skip]
  const DATA_ONLY_IN_SUBTREE: Case = [
    "ACGTACGTACGTACGTACGTNNNN", "ACGTACGTACGAACGTACGTNNNN", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGA", "ACGTTCGTACGTAGGTACCTACTA", "TCGTACGTACGTACGTACGT----", "TCGTACGTACGTACGTACGTNN--",
  ];
  #[rustfmt::skip]
  const GAPPED_ANCESTOR: Case = [
    "ACGT----ACGTACGTACGTACGT", "ACGT----ACGAACGTACGTACGT", "ACGTTCGTACGTACGTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTACCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGT----ACGTGCGA",
  ];
  #[rustfmt::skip]
  const AMBIGUOUS: Case = [
    "ACGTACGTRCGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT", "ACGTTCGTACGTACYTACCTACGT",
    "ACGTTCGTACGTAGGTACCTACGT", "ACGTTCGTACGTAGGTASCTACGA", "TCGTACGTACGTACGTACGTGCGT", "TCGTACGTACGTACGTACGTKCGA",
  ];

  #[rustfmt::skip]
  #[rstest]
  fn test_reattach_at_the_own_place_gives_the_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (expected, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    // The insertion combines messages of three folded passes
    let accuracy = 3.0 * split.accuracy(case)?;

    let mut reattached = 0;
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, _) = tree.graph.edge_endpoints(edge)?;
      let parent_node = tree.graph.get_node(parent).ok_or_else(|| make_report!("No parent"))?;
      if tree.graph.is_root(parent) || tree.graph.children_of(parent_node).count() != 2 {
        continue;
      }
      let params = WalkParams { max_radius: 0, drop: f64::INFINITY, optimize: 0 };
      let regrafts = regraft_scores(&parts, &tree.graph, &lengths, edge, params)?.regrafts;
      assert_eq!(regrafts.len(), 1);
      let actual = regrafts[0].log_lh;
      pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-9 + accuracy);
      reattached += 1;
    }
    assert_eq!(reattached, 10);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_edge_key_changes_hold_every_difference_of_the_end_sequences(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (_, reconstruction) = run_sparse_marginal(&tree.graph, &tree.branch_lengths, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;

    let sequences = reconstruction.fitch_sequences(&tree.graph)?;
    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, child) = tree.graph.edge_endpoints(edge)?;
      let parent_sequence = &sequences[&parent];
      let child_sequence = &sequences[&child];
      let expected = (0..child_sequence.len()).filter(|&pos| parent_sequence[pos] != child_sequence[pos]).collect_vec();
      let changes = edge_key_changes(&reconstruction.partition, &tree.graph, edge)?;
      let actual = expected.iter().copied().filter(|pos| changes.binary_search(pos).is_ok()).collect_vec();
      assert_eq!(expected, actual, "edge into {}", &tree.names[child]);
    }
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_walk_scores_equal_the_regrafted_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let accuracy = split.accuracy(case)?;
    let params = WalkParams { max_radius: usize::MAX, drop: f64::INFINITY, optimize: 0 };

    let mut regrafted = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, _) = tree.graph.edge_endpoints(pruned)?;
      let parent_node = tree.graph.get_node(parent).ok_or_else(|| make_report!("No parent"))?;
      if tree.graph.is_root(parent) || tree.graph.children_of(parent_node).count() != 2 {
        continue;
      }
      for regraft in regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?.regrafts {
        if regraft.radius == 0 {
          continue;
        }
        let other = Tree::new(&regrafted_newick(&tree, &lengths, pruned, &regraft)?, case)?;
        let (expected, _) = split.reconstruct(&other, &other.branch_lengths)?;
        // Each step of the walk combines folded messages once more
        let epsilon = 1e-9 + (regraft.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = epsilon);
        regrafted += 1;
      }
    }
    assert_eq!(regrafted, 82);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_optimized_regrafts_improve_and_equal_the_regrafted_tree_likelihood(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
    #[values(Split::Whole, Split::CodonPositions)] split: Split,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (_, parts) = split.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let accuracy = split.accuracy(case)?;
    let params = WalkParams { max_radius: usize::MAX, drop: f64::INFINITY, optimize: 3 };

    let mut optimized = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, _) = tree.graph.edge_endpoints(pruned)?;
      let parent_node = tree.graph.get_node(parent).ok_or_else(|| make_report!("No parent"))?;
      if tree.graph.is_root(parent) || tree.graph.children_of(parent_node).count() != 2 {
        continue;
      }
      let scores = regraft_scores(&parts, &tree.graph, &lengths, pruned, params)?;
      assert_eq!(scores.optimized[0].radius, 0);
      for regraft in &scores.optimized {
        let start = scores.regrafts.iter().find(|start| start.edge == regraft.edge).ok_or_else(|| make_report!("No start"))?;
        assert!(regraft.log_lh >= start.log_lh - 1e-9, "{} < {}", regraft.log_lh, start.log_lh);
        let other = Tree::new(&regrafted_newick(&tree, &lengths, pruned, regraft)?, case)?;
        let (expected, _) = split.reconstruct(&other, &other.branch_lengths)?;
        let epsilon = 1e-9 + (regraft.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected, regraft.log_lh, epsilon = epsilon);

        let (mut graph, mut moved) = (tree.graph.clone(), lengths.clone());
        apply_regraft(&mut graph, &mut moved, pruned, regraft)?;
        let moved = moved.iter().map(|(edge, &length)| (edge, Some(length))).collect();
        let applied = Tree { graph, branch_lengths: moved, ..Tree::new(TREE, case)? };
        let (applied, _) = split.reconstruct(&applied, &applied.branch_lengths)?;
        pretty_assert_abs_diff_eq!(expected, applied, epsilon = 1e-9);
        optimized += 1;
      }
    }
    assert_eq!(optimized, 40);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_walk_over_partitions_of_one_model_equals_the_walk_over_the_whole(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
  ) -> Result<(), Report> {
    // Sites are independent, so dividing them into partitions under one model leaves every likelihood and every
    // optimal length as it is, up to the fold of each partition
    let tree = Tree::new(TREE, case)?;
    let (whole_log_lh, whole) = Split::Whole.reconstruct(&tree, &tree.branch_lengths)?;
    let (split_log_lh, split) = Split::CodonPositionsOneModel.reconstruct(&tree, &tree.branch_lengths)?;
    let lengths = branch_lengths_or_zero(&tree.branch_lengths);
    let accuracy = Split::Whole.accuracy(case)? + Split::CodonPositionsOneModel.accuracy(case)?;
    pretty_assert_abs_diff_eq!(whole_log_lh, split_log_lh, epsilon = 1e-9 + accuracy);
    let params = WalkParams { max_radius: usize::MAX, drop: f64::INFINITY, optimize: 3 };

    let mut compared = 0;
    for pruned in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, _) = tree.graph.edge_endpoints(pruned)?;
      let parent_node = tree.graph.get_node(parent).ok_or_else(|| make_report!("No parent"))?;
      if tree.graph.is_root(parent) || tree.graph.children_of(parent_node).count() != 2 {
        continue;
      }
      let expected = regraft_scores(&whole, &tree.graph, &lengths, pruned, params)?;
      let actual = regraft_scores(&split, &tree.graph, &lengths, pruned, params)?;
      assert_eq!(expected.regrafts.len(), actual.regrafts.len());
      for (expected, actual) in izip!(&expected.regrafts, &actual.regrafts) {
        assert_eq!((expected.edge, expected.radius), (actual.edge, actual.radius));
        let epsilon = 1e-9 + (expected.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = epsilon);
        compared += 1;
      }
      // The same best places, equally good at their optimised lengths; a length on which the likelihood is flat (near
      // zero, or an arm without data) may differ
      assert_eq!(expected.optimized.len(), actual.optimized.len());
      for (expected, actual) in izip!(&expected.optimized, &actual.optimized) {
        assert_eq!(expected.edge, actual.edge);
        let epsilon = 1e-9 + (expected.radius + 3).to_f64_exact() * accuracy;
        pretty_assert_abs_diff_eq!(expected.log_lh, actual.log_lh, epsilon = epsilon);
      }
    }
    assert_eq!(compared, 92);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  fn test_keyed_site_table_contribution_follows_the_tree_likelihood_in_the_edge_length(
    #[values(CLEAN, SUBTREE_N_RUN, SUBTREE_GAP_RUN, TARGET_WITHOUT_DATA, DATA_ONLY_IN_SUBTREE, GAPPED_ANCESTOR, AMBIGUOUS)] case: Case,
  ) -> Result<(), Report> {
    let tree = Tree::new(TREE, case)?;
    let (expected_at_start, reconstruction) = run_sparse_marginal(&tree.graph, &tree.branch_lengths, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;
    let accuracy = sparse_log_lh_accuracy(tree.aln.iter().map(|record| &record.seq), &NUC_ALPHABET);
    let gtr = make_nonuniform_gtr()?;
    let sequences = reconstruction.fitch_sequences(&tree.graph)?;

    for edge in tree.graph.get_edges().map(|edge| edge.key()) {
      let (parent, child) = tree.graph.edge_endpoints(edge)?;
      let backward = &reconstruction.edges.backward[&edge];
      let outside = outside_message(&reconstruction, &tree.graph, edge, &sequences[&parent])?;
      let changes = edge_key_changes(&reconstruction.partition, &tree.graph, edge)?;
      let frame = &sequences[&child];
      let table = KeyedSiteTable::new(
        frame,
        &reconstruction.partition.obs_nodes[&child],
        &[
          KeyedMessage { message: &outside, key: &sequences[&parent], changes: &changes, no_data: &backward.child_no_data },
          KeyedMessage { message: &backward.msg_to_parent, key: frame, changes: &[], no_data: &backward.child_no_data },
        ],
        &reconstruction.partition.alphabet,
      )?;
      let contribution = table.contribution(&gtr, table.at(0), table.at(1));
      let length = tree.branch_lengths[&edge].unwrap_or_default();
      let mut longer = tree.branch_lengths.clone();
      longer.insert(edge, Some(3.0 * length + 0.01));
      let (expected_longer, _) = run_sparse_marginal(&tree.graph, &longer, &tree.names, &tree.aln, make_nonuniform_gtr()?)?;
      let actual = evaluate_partitions_log_lh_only(std::slice::from_ref(&contribution), 3.0 * length + 0.01)?.value()
        - evaluate_partitions_log_lh_only(std::slice::from_ref(&contribution), length)?.value();
      pretty_assert_abs_diff_eq!(expected_longer - expected_at_start, actual, epsilon = 1e-9 + 2.0 * accuracy);
    }
    Ok(())
  }

  /// Newick of `tree` with the subtree below `pruned` moved to the place and lengths of `regraft`
  fn regrafted_newick(
    tree: &Tree,
    lengths: &EdgeMap<f64>,
    pruned: GraphEdgeKey,
    regraft: &Regraft,
  ) -> Result<String, Report> {
    struct Writer<'a> {
      tree: &'a Tree,
      lengths: &'a EdgeMap<f64>,
      pruned: GraphEdgeKey,
      regraft: &'a Regraft,
    }
    impl Writer<'_> {
      fn children(&self, node: GraphNodeKey) -> Vec<(GraphNodeKey, GraphEdgeKey)> {
        let graph = &self.tree.graph;
        graph.children_keys_of(graph.get_node(node).unwrap()).collect_vec()
      }
      /// The subtree of `node`, entered by `edge` of `length`
      fn edge(&self, node: GraphNodeKey, edge: GraphEdgeKey, length: f64) -> String {
        let (parent, subtree) = self.tree.graph.edge_endpoints(self.pruned).unwrap();
        if node == parent {
          // The pruned node's other child takes its place, joined by both edges
          let (sibling, sibling_edge) = self
            .children(parent)
            .into_iter()
            .find(|&(child, _)| child != subtree)
            .unwrap();
          return self.edge(sibling, sibling_edge, length + self.lengths[&sibling_edge]);
        }
        if edge == self.regraft.edge {
          let AttachLengths {
            to_parent,
            to_child,
            to_subtree,
          } = self.regraft.lengths;
          return format!(
            "({}:{to_child},{}:{to_subtree}):{to_parent}",
            self.node(node),
            self.node(subtree)
          );
        }
        format!("{}:{length}", self.node(node))
      }
      fn node(&self, node: GraphNodeKey) -> String {
        let children = self.children(node);
        if children.is_empty() {
          return self.tree.names[node].to_string();
        }
        let inner = children
          .iter()
          .map(|&(child, edge)| self.edge(child, edge, self.lengths[&edge]))
          .join(",");
        format!("({inner})")
      }
    }
    let root = tree
      .graph
      .get_roots()
      .next()
      .map(|root| root.key())
      .ok_or_else(|| make_report!("No root"))?;
    Ok(format!(
      "{};",
      Writer {
        tree,
        lengths,
        pruned,
        regraft
      }
      .node(root)
    ))
  }

  /// How the sites of a case are divided into partitions, each with its own model
  #[derive(Clone, Copy, Debug)]
  enum Split {
    /// One partition under the non-uniform GTR
    Whole,
    /// Codon positions 1 and 2 under the non-uniform GTR, and position 3 under JC69 at 2.5 times the rate
    CodonPositions,
    /// Codon positions 1 and 2, and position 3, both under the non-uniform GTR
    CodonPositionsOneModel,
  }

  impl Split {
    /// The sites and the model of each partition
    fn parts(self) -> Result<Vec<(fn(usize) -> bool, GTR)>, Report> {
      Ok(match self {
        Self::Whole => vec![(|_| true, make_nonuniform_gtr()?)],
        Self::CodonPositions => {
          let mut third = jc69(JC69Params::default())?;
          third.set_mu(2.5)?;
          vec![
            (|pos| pos % 3 != 2, make_nonuniform_gtr()?),
            (|pos| pos % 3 == 2, third),
          ]
        },
        Self::CodonPositionsOneModel => {
          vec![
            (|pos| pos % 3 != 2, make_nonuniform_gtr()?),
            (|pos| pos % 3 == 2, make_nonuniform_gtr()?),
          ]
        },
      })
    }

    /// The sparse reconstruction of each partition on `tree` at `branch_lengths`, and their summed log-likelihood
    fn reconstruct(
      self,
      tree: &Tree,
      branch_lengths: &EdgeMap<Option<f64>>,
    ) -> Result<(f64, Vec<SparseReconstruction>), Report> {
      let mut total = 0.0;
      let mut parts = vec![];
      for (sites, gtr) in self.parts()? {
        let aln = tree.aln.iter().map(|record| columns(record, sites)).collect_vec();
        let (log_lh, part) = run_sparse_marginal(&tree.graph, branch_lengths, &tree.names, &aln, gtr)?;
        total += log_lh;
        parts.push(part);
      }
      Ok((total, parts))
    }

    /// The accuracy of the sparse log-likelihood of `case`, summed over the partitions
    fn accuracy(self, case: Case) -> Result<f64, Report> {
      let records = Tree::new(TREE, case)?.aln;
      Ok(
        self
          .parts()?
          .into_iter()
          .map(|(sites, _)| {
            let aln = records.iter().map(|record| columns(record, sites)).collect_vec();
            sparse_log_lh_accuracy(aln.iter().map(|record| &record.seq), &NUC_ALPHABET)
          })
          .sum(),
      )
    }
  }

  /// The columns of `record` at the positions `sites` selects
  fn columns(record: &AlignmentRecord, sites: fn(usize) -> bool) -> AlignmentRecord {
    let seq = record
      .seq
      .iter()
      .enumerate()
      .filter(|&(pos, _)| sites(pos))
      .map(|(_, &state)| state)
      .collect();
    AlignmentRecord { seq, ..record.clone() }
  }

  struct Tree {
    graph: Graph,
    names: NodeNames,
    branch_lengths: EdgeMap<Option<f64>>,
    aln: Vec<AlignmentRecord>,
  }

  impl Tree {
    fn new(newick: &str, case: Case) -> Result<Self, Report> {
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let leaves = graph
        .get_leaves()
        .map(|leaf| names[leaf.key()].to_owned())
        .collect_vec();
      let fasta = izip!(NAMES, case)
        .filter(|(name, _)| leaves.iter().any(|leaf| leaf == name))
        .map(|(name, seq)| format!(">{name}\n{seq}\n"))
        .join("");
      let aln = fasta_read(fasta.as_bytes(), &crate::alphabet::alphabet::Alphabet::default())?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect();
      Ok(Self {
        graph,
        names,
        branch_lengths,
        aln,
      })
    }
  }
}
