#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::Alphabet;
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::partition::marginal::reconstruction::SparseReconstruction;
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::path_states::NodeSeq;
  use crate::partition::marginal::sparse::path_states::PathStates;
  use crate::partition::marginal::sparse::placement::{
    Arm, FittedStay, Frame, Lengths, ParsimonySplit, Placement, Walk, cross_key, divisor_spread, down_changes,
    fold_saturated, outgoing, saturated_winner, up_changes, vertex_log_lh,
  };
  use crate::partition::marginal::sparse::vertex::FactorSide;
  use crate::partition::storage::sparse::{
    INLINE_STATES, SharedProfiles, SharedTable, SharedTables, SiteProfile, SparseSeqDistribution,
  };
  use crate::partition::storage::var_pos_map::VarPosMap;
  use crate::test_utils::{make_nonuniform_gtr, nuc_records, run_sparse_marginal_with_fold};
  use eyre::Report;
  use itertools::Itertools;
  use rstest::rstest;
  use smallvec::{SmallVec, smallvec};
  use std::collections::{BTreeMap, BTreeSet};
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node::GraphNodeKey;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_primitives::AsciiChar;
  use treetime_primitives::LogLh;
  use treetime_utils::interval::range::range_contains;
  use treetime_utils::pretty_assert_map_abs_diff_eq;

  const TREE: &str = "((A:0.3,B:0.4)AB:0.2,(C:0.35,(D:0.25,E:0.3)DE:0.2)CDE:0.25)root;";
  const POLYTOMY: &str = "((A:0.3,B:0.4,C:0.1)ABC:0.2,(D:0.25,E:0.3)DE:0.2,F:0.05)root;";

  #[rustfmt::skip]
  const CASES: &[(&str, &str, &[&str])] = &[
    ("clean",         TREE, &["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC"]),
    ("n_run",         TREE, &["ACGTNNNNNNGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC"]),
    ("gap_run",       TREE, &["ACGT------GTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC"]),
    ("all_n",         TREE, &["NNNNNNNNNNNNNNNNNNNN", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC"]),
    ("clade_n_run",   TREE, &["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGANNNNNNCTTCGTACGT", "ACGANNNNNNGTTCGTACGC"]),
    ("clade_gap_run", TREE, &["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTACGTTCGTACGT", "ACGA------CTTCGTACGT", "ACGA------GTTCGTACGC"]),
    ("ambiguous",     TREE, &["ACGTACRTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGAACGTAYGTTCGTACGT", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC"]),
    ("polytomy",      POLYTOMY, &["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGTACGTACGAACGTACAA", "ACGAACGTACCTTCGTACGT", "ACGAACGTACGTTCGTACGC", "TCGAACGTACGTTCGTACGC"]),
    ("polytomy_gaps", POLYTOMY, &["ACGT---TACGTACGTACGT", "ACGTACGTACGTACGTAC--", "ACGTACGTACGAACGTACAA", "ACGANNNNNNCTTCGTACGT", "ACGANNNNNNGTTCGTACGC", "TCGAACGTACGTTCGTAC--"]),
  ];

  struct Fixture {
    graph: Graph,
    names: NodeNames,
    lengths: EdgeMap<f64>,
    log_lh: f64,
    recon: SparseReconstruction,
  }

  fn fixture(tree: &str, seqs: &[&str], nonuniform: bool) -> Result<Fixture, Report> {
    fixture_named(tree, &["A", "B", "C", "D", "E", "F"], seqs, nonuniform)
  }

  fn fixture_named(tree: &str, names_of: &[&str], seqs: &[&str], nonuniform: bool) -> Result<Fixture, Report> {
    fixture_folded(tree, names_of, seqs, nonuniform, FoldTolerance::EXACT)
  }

  fn fixture_folded(
    tree: &str,
    names_of: &[&str],
    seqs: &[&str],
    nonuniform: bool,
    fold: FoldTolerance,
  ) -> Result<Fixture, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(tree.as_bytes())?;
    let fasta = seqs
      .iter()
      .zip(names_of.iter().copied())
      .map(|(seq, name)| format!(">{name}\n{seq}\n"))
      .join("");
    let gtr = if nonuniform {
      make_nonuniform_gtr()?
    } else {
      jc69(JC69Params::default())?
    };
    let (log_lh, recon) =
      run_sparse_marginal_with_fold(&graph, &branch_lengths, &names, &nuc_records(&fasta)?, gtr, fold)?;
    let lengths = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    Ok(Fixture {
      graph,
      names,
      lengths,
      log_lh,
      recon,
    })
  }

  /// Every subtree scored at its own place, with its message keyed to its own root, gives the log-likelihood of the
  /// tree.
  #[rstest]
  fn test_placement_of_every_subtree_at_its_own_place_gives_the_tree_log_lh(
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    for &(case, tree, seqs) in CASES {
      let fx = fixture(tree, seqs, nonuniform)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let partition = &fx.recon.partition;
      let states = PathStates::new(partition, &schedule)?;
      let root = fx.graph.root_key()?;

      let backward = &fx.recon.edges.backward;
      let forward = &fx.recon.edges.forward;

      let mut expected = BTreeMap::new();
      let mut actual = BTreeMap::new();
      for edge in fx.graph.get_edges() {
        let pruned = edge.key();
        let (p, s) = fx.graph.edge_endpoints(pruned)?;
        let name = format!("{case} {}", &fx.names[s]);
        let key = cross_key(&[], up_changes(&states, s));
        let mut arms = vec![];
        if let Some((_, parent_edge)) = fx.graph.node_parent(p)? {
          arms.push(Arm {
            message: &forward[&parent_edge].msg_to_child,
            side: FactorSide::Parent { edge: parent_edge },
            length: fx.lengths[&parent_edge],
          });
        }
        let p_node = fx.graph.get_node(p).ok_or_else(|| eyre::eyre!("no node"))?;
        for (child, child_edge) in fx.graph.children_of(p_node) {
          if child_edge.key() == pruned {
            continue;
          }
          let back = &backward[&child_edge.key()];
          arms.push(Arm {
            message: &back.msg_to_parent,
            side: FactorSide::Child {
              child: child.key(),
              edge: child_edge.key(),
              no_data: &back.child_no_data,
            },
            length: fx.lengths[&child_edge.key()],
          });
        }
        let back = &backward[&pruned];
        arms.push(Arm {
          message: &back.msg_to_parent,
          side: FactorSide::Remote {
            key: &key,
            no_data: &back.child_no_data,
            gaps: &partition.obs_nodes()[&s].ranges.gaps,
          },
          length: fx.lengths[&pruned],
        });
        let frame = Frame::new(partition, &states, &fx.recon.gtr, p)?;
        expected.insert(name.clone(), fx.log_lh);
        actual.insert(name, vertex_log_lh(&frame, &arms)?.value());
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    }
    Ok(())
  }

  /// A subtree pruned from a node that keeps two other children, attached at the middle of an edge incident to that
  /// node. The tree it describes is written out by hand, fitted from scratch, and must give the same log-likelihood.
  #[rustfmt::skip]
  #[rstest]
  //                                      pruned, frame, target edge into, rebuilt tree
  #[case::sibling_b(   "A", "ABC", "B",    "(((A:0.3,B:0.2)NEW:0.2,C:0.1)ABC:0.2,(D:0.25,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::sibling_c(   "A", "ABC", "C",    "(((A:0.3,C:0.05)NEW:0.05,B:0.4)ABC:0.2,(D:0.25,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::above_frame( "A", "ABC", "ABC",  "((A:0.3,(B:0.4,C:0.1)ABC:0.1)NEW:0.1,(D:0.25,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::at_root(     "F", "root", "ABC", "((F:0.05,(A:0.3,B:0.4,C:0.1)ABC:0.1)NEW:0.1,(D:0.25,E:0.3)DE:0.2)root;")]
  #[case::at_root_de(  "F", "root", "DE",  "((A:0.3,B:0.4,C:0.1)ABC:0.2,(F:0.05,(D:0.25,E:0.3)DE:0.1)NEW:0.1)root;")]
  #[trace]
  fn test_placement_on_an_incident_edge_gives_the_log_lh_of_the_rebuilt_tree(
    #[case] pruned_name: &str,
    #[case] frame_name: &str,
    #[case] target_name: &str,
    #[case] rebuilt: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    for &(case, tree, seqs) in CASES {
      if tree != POLYTOMY {
        continue;
      }
      let fx = fixture(tree, seqs, nonuniform)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let partition = &fx.recon.partition;
      let states = PathStates::new(partition, &schedule)?;
      let backward = &fx.recon.edges.backward;
      let forward = &fx.recon.edges.forward;

      let node_of = |name: &str| -> Result<_, Report> {
        fx.graph
          .get_nodes()
          .find(|node| &fx.names[node.key()] == name)
          .map(|node| node.key())
          .ok_or_else(|| eyre::eyre!("no node {name}"))
      };
      let edge_into = |name: &str| -> Result<_, Report> {
        let key = node_of(name)?;
        Ok(
          fx.graph
            .node_parent(key)?
            .ok_or_else(|| eyre::eyre!("node {name} has no parent edge"))?
            .1,
        )
      };
      let frame_key = node_of(frame_name)?;
      let pruned_edge = edge_into(pruned_name)?;
      let target = edge_into(target_name)?;
      let pendant = fx.lengths[&pruned_edge];
      let half = fx.lengths[&target] / 2.0;

      // The message at the frame of everything but the pruned subtree and the target side.
      let mut out_arms = vec![];
      if let Some((_, parent_edge)) = fx.graph.node_parent(frame_key)?
        && parent_edge != target
      {
        out_arms.push(Arm {
          message: &forward[&parent_edge].msg_to_child,
          side: FactorSide::Parent { edge: parent_edge },
          length: fx.lengths[&parent_edge],
        });
      }
      let frame_node = fx.graph.get_node(frame_key).ok_or_else(|| eyre::eyre!("no node"))?;
      for (child, child_edge) in fx.graph.children_of(frame_node) {
        let edge = child_edge.key();
        if edge == pruned_edge || edge == target {
          continue;
        }
        let back = &backward[&edge];
        out_arms.push(Arm {
          message: &back.msg_to_parent,
          side: FactorSide::Child {
            child: child.key(),
            edge,
            no_data: &back.child_no_data,
          },
          length: fx.lengths[&edge],
        });
      }
      let frame = Frame::new(partition, &states, &fx.recon.gtr, frame_key)?;
      let outside = outgoing(&frame, &out_arms)?;

      // The three messages that meet at the new vertex, with the frame as their reference.
      let pruned_key = cross_key(&[], up_changes(&states, node_of(pruned_name)?));
      let pruned_back = &backward[&pruned_edge];
      let mut arms = vec![Arm {
        message: &outside,
        side: FactorSide::Remote {
          key: &[],
          no_data: &[],
          gaps: &partition.obs_nodes()[&frame_key].ranges.gaps,
        },
        length: half,
      }];
      let (_, target_child) = fx.graph.edge_endpoints(target)?;
      if target_child == frame_key {
        // The target edge runs from the parent of the frame down to it, so its far side is the rest of the tree.
        arms.push(Arm {
          message: &forward[&target].msg_to_child,
          side: FactorSide::Parent { edge: target },
          length: half,
        });
      } else {
        let back = &backward[&target];
        arms.push(Arm {
          message: &back.msg_to_parent,
          side: FactorSide::Child {
            child: target_child,
            edge: target,
            no_data: &back.child_no_data,
          },
          length: half,
        });
      }
      arms.push(Arm {
        message: &pruned_back.msg_to_parent,
        side: FactorSide::Remote {
          key: &pruned_key,
          no_data: &pruned_back.child_no_data,
          gaps: &partition.obs_nodes()[&node_of(pruned_name)?].ranges.gaps,
        },
        length: pendant,
      });
      let actual = vertex_log_lh(&frame, &arms)?.value();

      let expected = fixture(rebuilt, seqs, nonuniform)?.log_lh;
      pretty_assert_map_abs_diff_eq!(
        BTreeMap::from([(case.to_owned(), expected)]),
        BTreeMap::from([(case.to_owned(), actual)]),
        epsilon = 1e-9
      );
    }
    Ok(())
  }

  /// The walk crosses edges away from the place the subtree was pruned from, and every place it scores must give the
  /// log-likelihood of the tree that place describes, written out by hand and fitted from scratch.
  #[rustfmt::skip]
  #[rstest]
  //                               pruned, target edge into, rebuilt tree
  #[case::sibling_b(  "A", "B",   "(((A:0.3,B:0.2)NEW:0.2,C:0.1)ABC:0.2,(D:0.25,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::above_abc(  "A", "ABC", "((A:0.3,(B:0.4,C:0.1)ABC:0.1)NEW:0.1,(D:0.25,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::across_de(  "A", "DE",  "((B:0.4,C:0.1)ABC:0.2,(A:0.3,(D:0.25,E:0.3)DE:0.1)NEW:0.1,F:0.05)root;")]
  #[case::across_f(   "A", "F",   "((B:0.4,C:0.1)ABC:0.2,(D:0.25,E:0.3)DE:0.2,(A:0.3,F:0.025)NEW:0.025)root;")]
  #[case::into_d(     "A", "D",   "((B:0.4,C:0.1)ABC:0.2,((A:0.3,D:0.125)NEW:0.125,E:0.3)DE:0.2,F:0.05)root;")]
  #[case::into_e(     "A", "E",   "((B:0.4,C:0.1)ABC:0.2,(D:0.25,(A:0.3,E:0.15)NEW:0.15)DE:0.2,F:0.05)root;")]
  #[case::from_d_abc( "D", "ABC", "((D:0.25,(A:0.3,B:0.4,C:0.1)ABC:0.1)NEW:0.1,(E:0.3)DE:0.2,F:0.05)root;")]
  #[trace]
  fn test_the_walk_scores_every_place_as_the_rebuilt_tree(
    #[case] pruned_name: &str,
    #[case] target_name: &str,
    #[case] rebuilt: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    for &(case, tree, seqs) in CASES {
      if tree != POLYTOMY {
        continue;
      }
      let fx = fixture(tree, seqs, nonuniform)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let states = PathStates::new(&fx.recon.partition, &schedule)?;
      let node_of = |name: &str| -> Result<_, Report> {
        fx.graph
          .get_nodes()
          .find(|node| &fx.names[node.key()] == name)
          .map(|node| node.key())
          .ok_or_else(|| eyre::eyre!("no node {name}"))
      };
      let edge_into = |name: &str| -> Result<_, Report> {
        Ok(
          fx.graph
            .node_parent(node_of(name)?)?
            .ok_or_else(|| eyre::eyre!("node {name} has no parent edge"))?
            .1,
        )
      };
      let walk = Walk {
        graph: &fx.graph,
        partition: &fx.recon.partition,
        states: &states,
        gtr: &fx.recon.gtr,
        lengths: &fx.lengths,
        backward: &fx.recon.edges.backward,
        forward: &fx.recon.edges.forward,
        pruned: edge_into(pruned_name)?,
      };
      let places = walk.scores(4)?;
      let target = edge_into(target_name)?;
      let place = places
        .iter()
        .find(|place| place.target == target)
        .ok_or_else(|| eyre::eyre!("the walk did not reach the edge into {target_name}"))?;

      let rebuilt = at_lengths(rebuilt, pruned_name, target_name, place.lengths);
      let expected = fixture(&rebuilt, seqs, nonuniform)?.log_lh;
      pretty_assert_map_abs_diff_eq!(
        BTreeMap::from([(case.to_owned(), expected)]),
        BTreeMap::from([(case.to_owned(), place.log_lh.value())]),
        epsilon = 1e-9
      );
    }
    Ok(())
  }

  /// The parsimony cost the walk reports for a place must be the substitutions that attaching the subtree there
  /// costs, counted from the states of the two ends of the edge and of the pruned subtree.
  #[rstest]
  fn test_the_walk_counts_the_substitutions_an_attachment_costs(
    #[values("A", "B", "C", "D", "E", "F")] pruned_name: &str,
  ) -> Result<(), Report> {
    for &(case, tree, seqs) in CASES {
      if tree != POLYTOMY {
        continue;
      }
      let fx = fixture(tree, seqs, false)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let states = PathStates::new(&fx.recon.partition, &schedule)?;
      let node_of = |name: &str| {
        fx.graph
          .get_nodes()
          .find(|node| &fx.names[node.key()] == name)
          .map(|node| node.key())
          .ok_or_else(|| eyre::eyre!("no node {name}"))
      };
      let pruned = fx.graph.node_parent(node_of(pruned_name)?)?.unwrap().1;
      let walk = Walk {
        graph: &fx.graph,
        partition: &fx.recon.partition,
        states: &states,
        gtr: &fx.recon.gtr,
        lengths: &fx.lengths,
        backward: &fx.recon.edges.backward,
        forward: &fx.recon.edges.forward,
        pruned,
      };
      // The reference states of every node: the root sequence with the changes of every edge down to it applied.
      // A node inherits the state of its parent where it has none of its own.
      let length = fx.recon.partition.length;
      let mut reference = BTreeMap::new();
      let root = fx.graph.root_key()?;
      reference.insert(
        root,
        fx.recon.partition.root_sequence().iter().copied().collect::<Vec<_>>(),
      );
      for key in schedule.preorder() {
        for (child, _) in fx.graph.children_keys_of(fx.graph.get_node(*key).unwrap()) {
          let mut seq = reference[key].clone();
          for (pos, parent, state) in down_changes(&states, child) {
            assert_eq!(
              seq[pos], parent,
              "the edge into {} disagrees at {pos}",
              &fx.names[child]
            );
            seq[pos] = state;
          }
          reference.insert(child, seq);
        }
      }
      let states_of = |key| reference[&key].clone();
      let (_, subtree) = fx.graph.edge_endpoints(pruned)?;
      let pruned_seq = states_of(subtree);
      let no_data = &fx.recon.edges.backward[&pruned].child_no_data;

      let mut expected = BTreeMap::new();
      let mut actual = BTreeMap::new();
      for place in walk.scores(4)? {
        let (near, far) = fx.graph.edge_endpoints(place.target)?;
        let (near, far) = (states_of(near), states_of(far));
        let cost = (0..length)
          .filter(|&pos| !range_contains(no_data, pos))
          .filter(|&pos| pruned_seq[pos] != near[pos] && pruned_seq[pos] != far[pos])
          .count();
        let name = format!("{case} {pruned_name} -> {:?}", place.target);
        expected.insert(name.clone(), cost);
        actual.insert(name, place.cost);
      }
      assert_eq!(expected, actual);
    }
    Ok(())
  }

  /// The parsimony filter must change which places are scored and nothing else: with slack enough for every place it
  /// gives the whole walk, and with no slack only the cheapest places, each with the score the whole walk gives it.
  #[rstest]
  fn test_the_filter_keeps_the_cheapest_places_and_their_scores(
    #[values("A", "B", "C", "D", "E", "F")] pruned_name: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    for &(case, tree, seqs) in CASES {
      if tree != POLYTOMY {
        continue;
      }
      let fx = fixture(tree, seqs, nonuniform)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let states = PathStates::new(&fx.recon.partition, &schedule)?;
      let pruned = fx
        .graph
        .node_parent(
          fx.graph
            .get_nodes()
            .find(|node| &fx.names[node.key()] == pruned_name)
            .map(|node| node.key())
            .ok_or_else(|| eyre::eyre!("no node {pruned_name}"))?,
        )?
        .unwrap()
        .1;
      let walk = Walk {
        graph: &fx.graph,
        partition: &fx.recon.partition,
        states: &states,
        gtr: &fx.recon.gtr,
        lengths: &fx.lengths,
        backward: &fx.recon.edges.backward,
        forward: &fx.recon.edges.forward,
        pruned,
      };
      let whole: BTreeMap<_, _> = walk.scores(4)?.into_iter().map(|p| (p.target, p)).collect();

      let wide: BTreeMap<_, _> = walk
        .scores_within_slack(4, usize::MAX)?
        .into_iter()
        .map(|p| (p.target, p))
        .collect();
      assert_eq!(
        whole.keys().collect::<Vec<_>>(),
        wide.keys().collect::<Vec<_>>(),
        "{case} {pruned_name}: slack enough for every place"
      );

      let best = whole.values().map(|p| p.cost).min().unwrap();
      let tight = walk.scores_within_slack(4, 0)?;
      assert!(!tight.is_empty(), "{case} {pruned_name}: no place survives");
      for place in tight {
        assert_eq!(
          place.cost, best,
          "{case} {pruned_name}: a place above the cheapest cost"
        );
        assert_eq!(
          place.log_lh, whole[&place.target].log_lh,
          "{case} {pruned_name}: the filter changed a score"
        );
      }
      for place in whole.values().filter(|p| p.cost == best) {
        assert!(
          walk.scores_within_slack(4, 0)?.iter().any(|p| p.target == place.target),
          "{case} {pruned_name}: the filter dropped a cheapest place"
        );
      }
    }
    Ok(())
  }

  /// A tree with polytomies large enough that the walk divides at them: `P` has five children, the root four.
  const WIDE: &str = "((A:0.3,B:0.4,C:0.1,D:0.2,E:0.15)P:0.2,(F:0.25,G:0.3,H:0.1)Q:0.2,I:0.05,J:0.12)root;";
  const WIDE_NAMES: &[&str] = &["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];
  #[rustfmt::skip]
  const WIDE_SEQS: &[&str] = &[
    "ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACAA", "ACGT---TACGAACGTACAA", "ACGTACRTACGTACGTAC--",
    "ACGAACGTACCTTCGTACGT", "ACGANNNNNNGTTCGTACGC", "ACGANNNNNNCTTCGTACGT", "TCGAACGTAYGTTCGTACGC",
    "TCGAACGTACGTTCGTAC--", "TCGTACGTACGTTCGAACGC",
  ];

  fn edge_into(fx: &Fixture, name: &str) -> Result<treetime_graph::edge::GraphEdgeKey, Report> {
    let node = fx
      .graph
      .get_nodes()
      .find(|node| &fx.names[node.key()] == name)
      .map(|node| node.key())
      .ok_or_else(|| eyre::eyre!("no node {name}"))?;
    Ok(
      fx.graph
        .node_parent(node)?
        .ok_or_else(|| eyre::eyre!("node {name} has no parent edge"))?
        .1,
    )
  }

  /// Dividing each target out of one product at a polytomy must give the scores of multiplying the other sides
  /// directly, for every subtree and every place in the tree.
  #[rstest]
  fn test_dividing_at_polytomies_gives_the_scores_of_the_direct_products(
    #[values("A", "C", "D", "F", "H", "I", "P", "Q")] pruned_name: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    let fx = fixture_named(WIDE, WIDE_NAMES, WIDE_SEQS, nonuniform)?;
    let schedule = GraphSchedule::new(&fx.graph)?;
    let states = PathStates::new(&fx.recon.partition, &schedule)?;
    let walk = Walk {
      graph: &fx.graph,
      partition: &fx.recon.partition,
      states: &states,
      gtr: &fx.recon.gtr,
      lengths: &fx.lengths,
      backward: &fx.recon.edges.backward,
      forward: &fx.recon.edges.forward,
      pruned: edge_into(&fx, pruned_name)?,
    };
    let scores = |division_from: usize| -> Result<BTreeMap<String, f64>, Report> {
      Ok(
        walk
          .scores_dividing_from(4, division_from)?
          .into_iter()
          .map(|place| (format!("{:?}", place.target), place.log_lh.value()))
          .collect(),
      )
    };
    let direct = scores(usize::MAX)?;
    // Every edge but the pruned one and those inside the subtree.
    let places = match pruned_name {
      "P" => 6,
      "Q" => 8,
      _ => 11,
    };
    assert_eq!(direct.len(), places, "the walk covers the tree");
    pretty_assert_map_abs_diff_eq!(direct, scores(0)?, epsilon = 1e-9);
    Ok(())
  }

  /// The walk with its default division at the polytomies gives the log-likelihood of the rebuilt tree, for subtrees
  /// moved within a polytomy, out of it, and across the root.
  #[rustfmt::skip]
  #[rstest]
  //                         pruned, target edge into, rebuilt tree
  #[case::a_to_b(  "A", "B", "(((A:0.3,B:0.2)NEW:0.2,C:0.1,D:0.2,E:0.15)P:0.2,(F:0.25,G:0.3,H:0.1)Q:0.2,I:0.05,J:0.12)root;")]
  #[case::a_to_q(  "A", "Q", "((B:0.4,C:0.1,D:0.2,E:0.15)P:0.2,(A:0.3,(F:0.25,G:0.3,H:0.1)Q:0.1)NEW:0.1,I:0.05,J:0.12)root;")]
  #[case::q_to_c(  "Q", "C", "((A:0.3,B:0.4,((F:0.25,G:0.3,H:0.1)Q:0.2,C:0.05)NEW:0.05,D:0.2,E:0.15)P:0.2,I:0.05,J:0.12)root;")]
  #[case::p_to_i(  "P", "I", "((F:0.25,G:0.3,H:0.1)Q:0.2,((A:0.3,B:0.4,C:0.1,D:0.2,E:0.15)P:0.2,I:0.025)NEW:0.025,J:0.12)root;")]
  #[case::p_to_g(  "P", "G", "((F:0.25,((A:0.3,B:0.4,C:0.1,D:0.2,E:0.15)P:0.2,G:0.15)NEW:0.15,H:0.1)Q:0.2,I:0.05,J:0.12)root;")]
  #[trace]
  fn test_the_walk_at_polytomies_scores_places_as_the_rebuilt_tree(
    #[case] pruned_name: &str,
    #[case] target_name: &str,
    #[case] rebuilt: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    let fx = fixture_named(WIDE, WIDE_NAMES, WIDE_SEQS, nonuniform)?;
    let schedule = GraphSchedule::new(&fx.graph)?;
    let states = PathStates::new(&fx.recon.partition, &schedule)?;
    let walk = Walk {
      graph: &fx.graph,
      partition: &fx.recon.partition,
      states: &states,
      gtr: &fx.recon.gtr,
      lengths: &fx.lengths,
      backward: &fx.recon.edges.backward,
      forward: &fx.recon.edges.forward,
      pruned: edge_into(&fx, pruned_name)?,
    };
    let target = edge_into(&fx, target_name)?;
    let place = walk
      .scores(4)?
      .into_iter()
      .find(|place| place.target == target)
      .ok_or_else(|| eyre::eyre!("the walk did not reach the edge into {target_name}"))?;
    let rebuilt = at_lengths(rebuilt, pruned_name, target_name, place.lengths);
    let expected = fixture_named(&rebuilt, WIDE_NAMES, WIDE_SEQS, nonuniform)?.log_lh;
    pretty_assert_map_abs_diff_eq!(
      BTreeMap::from([("log_lh", expected)]),
      BTreeMap::from([("log_lh", place.log_lh.value())]),
      epsilon = 1e-9
    );
    Ok(())
  }

  /// The walk on a binary tree gives the log-likelihood of the rebuilt tree: below the binary root, where the walk
  /// starts with nothing on the far side of the root, through nodes where a single side remains, and with internal
  /// subtrees with missing data crossing the root, at exact and at default folding. Where the pruning leaves the root
  /// with one child, the rebuilt tree drops the root and its edge, which leaves the likelihood unchanged under a
  /// reversible model with the stationary prior at the root.
  #[rustfmt::skip]
  #[rstest]
  //                               pruned, target edge into, rebuilt tree
  #[case::ab_to_d(   "AB",  "D",   "(C:0.35,(((A:0.3,B:0.4)AB:0.2,D:0.125)NEW:0.125,E:0.3)DE:0.2)CDE;")]
  #[case::de_to_b(   "DE",  "B",   "((A:0.3,((D:0.25,E:0.3)DE:0.2,B:0.2)NEW:0.2)AB:0.2,(C:0.35)CDE:0.25)root;")]
  #[case::a_to_d(    "A",   "D",   "((B:0.4)AB:0.2,(C:0.35,((A:0.3,D:0.125)NEW:0.125,E:0.3)DE:0.2)CDE:0.25)root;")]
  #[trace]
  fn test_the_walk_on_a_binary_tree_scores_places_as_the_rebuilt_tree(
    #[case] pruned_name: &str,
    #[case] target_name: &str,
    #[case] rebuilt: &str,
    #[values(false, true)] nonuniform: bool,
    #[values(false, true)] exact: bool,
  ) -> Result<(), Report> {
    let fold = if exact { FoldTolerance::EXACT } else { FoldTolerance::default() };
    let names = &["A", "B", "C", "D", "E"];
    let mut expected = BTreeMap::new();
    let mut actual = BTreeMap::new();
    for &(case, tree, seqs) in CASES {
      if tree != TREE {
        continue;
      }
      let fx = fixture_folded(tree, names, seqs, nonuniform, fold)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let states = PathStates::new(&fx.recon.partition, &schedule)?;
      let walk = Walk {
        graph: &fx.graph,
        partition: &fx.recon.partition,
        states: &states,
        gtr: &fx.recon.gtr,
        lengths: &fx.lengths,
        backward: &fx.recon.edges.backward,
        forward: &fx.recon.edges.forward,
        pruned: edge_into(&fx, pruned_name)?,
      };
      let target = edge_into(&fx, target_name)?;
      let place = walk
        .scores(4)?
        .into_iter()
        .find(|place| place.target == target)
        .ok_or_else(|| eyre::eyre!("{case}: the walk did not reach the edge into {target_name}"))?;
      let rebuilt = at_lengths(rebuilt, pruned_name, target_name, place.lengths);
      expected.insert(case, fixture_folded(&rebuilt, names, seqs, nonuniform, fold)?.log_lh);
      actual.insert(case, place.log_lh.value());
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  /// Where the node the subtree hangs from in the unrooted tree keeps at most two other sides, attaching on the edges
  /// to them gives back the tree, so the walk does not score them, and the stay is the log-likelihood of the tree. A
  /// binary root joins its two edges into one side: below it the subtree hangs from the other child, and a side that
  /// leads up through it continues into the other child. Cases: below a binary root, below an inner binary node, below a node of a polytomy that keeps two, and below a root that keeps two
  /// children, which in the unrooted tree is a node of three sides.
  #[rustfmt::skip]
  #[rstest]
  //                          tree,     pruned, edges into the nodes not scored
  #[case::below_binary_root(  TREE,     "AB",   &["CDE", "C", "DE"])]
  #[case::root_has_one_side(  TREE,     "CDE",  &["AB", "A", "B"])]
  #[case::through_the_root(   TREE,     "DE",   &["C", "CDE", "AB"])]
  #[case::leaf_binary(        TREE,     "A",    &["B", "AB", "CDE"])]
  #[case::polytomy_keeps_two( POLYTOMY, "D",    &["E", "DE"])]
  #[case::polytomy_keeps_more(POLYTOMY, "A",    &[])]
  #[case::root_keeps_two(     POLYTOMY, "F",    &["ABC", "DE"])]
  #[trace]
  fn test_the_walk_weighs_moves_against_the_stay(
    #[case] tree: &str,
    #[case] pruned_name: &str,
    #[case] stays: &[&str],
    #[values(false, true)] exact: bool,
  ) -> Result<(), Report> {
    let fold = if exact { FoldTolerance::EXACT } else { FoldTolerance::default() };
    let names = if tree == TREE { &["A", "B", "C", "D", "E"][..] } else { &["A", "B", "C", "D", "E", "F"][..] };
    for &(case, case_tree, seqs) in CASES {
      if case_tree != tree {
        continue;
      }
      let fx = fixture_folded(tree, names, seqs, true, fold)?;
      let schedule = GraphSchedule::new(&fx.graph)?;
      let states = PathStates::new(&fx.recon.partition, &schedule)?;
      let walk = Walk {
        graph: &fx.graph,
        partition: &fx.recon.partition,
        states: &states,
        gtr: &fx.recon.gtr,
        lengths: &fx.lengths,
        backward: &fx.recon.edges.backward,
        forward: &fx.recon.edges.forward,
        pruned: edge_into(&fx, pruned_name)?,
      };
      pretty_assert_map_abs_diff_eq!(
        BTreeMap::from([(case, fx.log_lh)]),
        BTreeMap::from([(case, walk.stay()?.value())]),
        epsilon = 1e-9
      );
      let scored = walk.scores(usize::MAX)?.into_iter().map(|place| place.target).collect::<BTreeSet<_>>();
      let (_, subtree) = fx.graph.edge_endpoints(walk.pruned)?;
      let outside = fx
        .graph
        .get_edges()
        .map(|edge| edge.key())
        .filter(|&edge| fx.graph.edge_endpoints(edge).is_ok_and(|(_, child)| !below(&fx, subtree, child)))
        .collect::<BTreeSet<_>>();
      let expected = stays.iter().map(|name| edge_into(&fx, name)).collect::<Result<BTreeSet<_>, _>>()?;
      assert_eq!(expected, outside.difference(&scored).copied().collect(), "{case}");
    }
    Ok(())
  }

  /// The parsimony split, counted by hand. The keys list where the subtree differs from the near and the far end of
  /// an edge with four changes, at 1, 5, 7 and 9. At 1 and 5 it differs from the near end only, at 7 from the far end
  /// only, and at 3 from both; at 9 and 11 it has no data. Of the changes, 1 and 5 go to the near arm, 7 to the far
  /// arm, and 9 half to each: the near arm takes 2.5 of 4. The pendant takes the one costed site, 3, of the 18 of 20
  /// sites with data. Without changes, the edge is split at its middle; without data, the pendant keeps its length.
  #[rstest]
  #[case::split(&[1, 3, 5, 11], &[3, 7], 4, &[(9, 10), (11, 12)], 18, (0.25, 0.15, 1.0 / 18.0))]
  #[case::no_changes(&[3], &[3], 0, &[], 20, (0.2, 0.2, 1.0 / 20.0))]
  #[case::no_data(&[3], &[3], 0, &[(0, 20)], 0, (0.2, 0.2, 0.3))]
  fn test_the_parsimony_split_puts_each_change_on_its_arm(
    #[case] near: &[usize],
    #[case] far: &[usize],
    #[case] changes: usize,
    #[case] no_data: &[(usize, usize)],
    #[case] sites_with_data: usize,
    #[case] expected: (f64, f64, f64),
  ) {
    let key = |positions: &[usize]| {
      positions
        .iter()
        .map(|&pos| {
          (
            pos,
            AsciiChar::from_byte_unchecked(b'A'),
            AsciiChar::from_byte_unchecked(b'C'),
          )
        })
        .collect::<Vec<_>>()
    };
    let (near, far, pendant) =
      ParsimonySplit::new(&key(near), &key(far), changes, no_data).lengths(0.4, 0.3, sites_with_data);
    pretty_assert_map_abs_diff_eq!(
      BTreeMap::from([("near", expected.0), ("far", expected.1), ("pendant", expected.2)]),
      BTreeMap::from([("near", near), ("far", far), ("pendant", pendant)]),
      epsilon = 1e-12
    );
  }

  /// The rebuilt tree with the lengths a place was scored at: the pruned subtree hangs from `NEW` at the pendant
  /// length, `NEW` sits at `above` below the parent end of the target edge, and the target at `below` below `NEW`.
  fn at_lengths(rebuilt: &str, pruned: &str, target: &str, lengths: Lengths) -> String {
    let mut rebuilt = rebuilt.to_owned();
    for (name, length) in [
      (pruned, lengths.pendant),
      (target, lengths.below),
      ("NEW", lengths.above),
    ] {
      let pattern = regex::Regex::new(&format!(r"([(,)]){name}:[0-9.eE+-]+")).unwrap();
      assert_eq!(pattern.find_iter(&rebuilt).count(), 1, "{name} in {rebuilt}");
      rebuilt = pattern.replace(&rebuilt, format!("${{1}}{name}:{length}")).into_owned();
    }
    rebuilt
  }

  /// The fitted stay is read on the unrooted tree, so it does not depend on where the root sits on its edge: the same
  /// tree rooted at two other points of that edge gives every subtree the same fitted stay, below the root, through it,
  /// and away from it. No arm across the root is shorter than its two edges can be. A root at the end of its edge is
  /// another tree, whose zero-length edge propagates at the shortest length.
  #[rstest]
  fn test_the_fitted_stay_does_not_depend_on_where_the_root_sits(
    #[values("A", "B", "AB", "C", "D", "E", "DE", "CDE")] pruned_name: &str,
  ) -> Result<(), Report> {
    let names = &["A", "B", "C", "D", "E"];
    let rooted = [
      TREE,
      "((A:0.3,B:0.4)AB:0.35,(C:0.35,(D:0.25,E:0.3)DE:0.2)CDE:0.1)root;",
      "((A:0.3,B:0.4)AB:0.05,(C:0.35,(D:0.25,E:0.3)DE:0.2)CDE:0.4)root;",
    ];
    let mut expected = BTreeMap::new();
    let mut actual = BTreeMap::new();
    for &(case, tree, seqs) in CASES {
      if tree != TREE {
        continue;
      }
      let mut stays = vec![];
      for rooted in rooted {
        let fx = fixture_folded(rooted, names, seqs, true, FoldTolerance::EXACT)?;
        let schedule = GraphSchedule::new(&fx.graph)?;
        let states = PathStates::new(&fx.recon.partition, &schedule)?;
        let walk = Walk {
          graph: &fx.graph,
          partition: &fx.recon.partition,
          states: &states,
          gtr: &fx.recon.gtr,
          lengths: &fx.lengths,
          backward: &fx.recon.edges.backward,
          forward: &fx.recon.edges.forward,
          pruned: edge_into(&fx, pruned_name)?,
        };
        let stay = walk.fitted_stay()?;
        assert_feasible(&walk, &stay, case);
        stays.push(stay.log_lh.value());
      }
      for (index, &stay) in stays.iter().enumerate().skip(1) {
        expected.insert(format!("{case}, rooted {index}"), stays[0]);
        actual.insert(format!("{case}, rooted {index}"), stay);
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-7);
    Ok(())
  }

  /// Every arm of the stay across the root spans its two edges at no less than the shortest length each.
  fn assert_feasible(walk: &Walk<'_>, stay: &FittedStay, case: &str) {
    for arm in stay.arms.iter().filter(|arm| arm.edges.len() == 2) {
      assert!(
        arm.length >= 2.0 * walk.shortest_length() * (1.0 - 1e-12),
        "{case}: an arm across the root at {}",
        arm.length
      );
    }
  }

  /// Below a binary root whose edges are shorter than a propagation allows, each propagates at the shortest length, so
  /// root edges of zero, of less than the shortest length, and of exactly the shortest length give the same tree and
  /// the same fitted stay. Below the polytomy the arm across the root is fixed, so it enters the stay at its length as
  /// the tree has it; below the binary node it is fitted from there.
  #[rstest]
  fn test_the_fitted_stay_reads_short_root_edges_as_the_tree_propagates_them(
    #[values("A", "B", "C", "D", "E")] pruned_name: &str,
  ) -> Result<(), Report> {
    let names = &["A", "B", "C", "D", "E"];
    let rooted =
      |above_p: &str, above_q: &str| format!("((A:0.3,B:0.4,C:0.1)P:{above_p},(D:0.25,E:0.3)Q:{above_q})root;");
    let mut expected = BTreeMap::new();
    let mut actual = BTreeMap::new();
    for &(case, tree, seqs) in CASES {
      if tree != TREE {
        continue;
      }
      let mut stays = vec![];
      let mut shortest = None;
      for (above_p, above_q) in [("0.0", "0.0"), ("1e-12", "0.0"), ("SHORTEST", "SHORTEST")] {
        let length = |text: &str| match (text, shortest) {
          ("SHORTEST", Some(shortest)) => format!("{shortest}"),
          _ => text.to_owned(),
        };
        let fx = fixture_folded(
          &rooted(&length(above_p), &length(above_q)),
          names,
          seqs,
          true,
          FoldTolerance::EXACT,
        )?;
        let schedule = GraphSchedule::new(&fx.graph)?;
        let states = PathStates::new(&fx.recon.partition, &schedule)?;
        let walk = Walk {
          graph: &fx.graph,
          partition: &fx.recon.partition,
          states: &states,
          gtr: &fx.recon.gtr,
          lengths: &fx.lengths,
          backward: &fx.recon.edges.backward,
          forward: &fx.recon.edges.forward,
          pruned: edge_into(&fx, pruned_name)?,
        };
        shortest = Some(walk.shortest_length());
        let stay = walk.fitted_stay()?;
        assert_feasible(&walk, &stay, case);
        expected.insert(format!("{case}, P:{above_p} Q:{above_q}, tree"), fx.log_lh);
        actual.insert(format!("{case}, P:{above_p} Q:{above_q}, tree"), walk.stay()?.value());
        stays.push((format!("{case}, P:{above_p} Q:{above_q}"), stay.log_lh.value()));
      }
      for (key, stay) in stays.iter().skip(1) {
        expected.insert(key.clone(), stays[0].1);
        actual.insert(key.clone(), *stay);
      }
    }
    pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    Ok(())
  }

  /// Whether `node` is `top` or below it.
  fn below(fx: &Fixture, top: GraphNodeKey, mut node: GraphNodeKey) -> bool {
    loop {
      if node == top {
        return true;
      }
      match fx.graph.node_parent(node) {
        Ok(Some((parent, _))) => node = parent,
        _ => return false,
      }
    }
  }

  /// On the tree with polytomies, the filter scores exactly the places within the slack of the cheapest, each with the
  /// score of the whole walk: the paths it marks reach every one of them, however many share their beginnings.
  #[rstest]
  fn test_the_filter_reaches_every_place_within_the_slack(
    #[values("A", "C", "F", "I", "P", "Q")] pruned_name: &str,
    #[values(0, 1, 2)] slack: usize,
  ) -> Result<(), Report> {
    let fx = fixture_named(WIDE, WIDE_NAMES, WIDE_SEQS, true)?;
    let schedule = GraphSchedule::new(&fx.graph)?;
    let states = PathStates::new(&fx.recon.partition, &schedule)?;
    let walk = Walk {
      graph: &fx.graph,
      partition: &fx.recon.partition,
      states: &states,
      gtr: &fx.recon.gtr,
      lengths: &fx.lengths,
      backward: &fx.recon.edges.backward,
      forward: &fx.recon.edges.forward,
      pruned: edge_into(&fx, pruned_name)?,
    };
    let whole = walk.scores(4)?;
    let best = whole.iter().map(|place| place.cost).min().unwrap();
    let kept = whole
      .iter()
      .filter(|place| place.cost <= best + slack)
      .collect::<Vec<_>>();
    let filtered = walk.scores_within_slack(4, slack)?;
    let costs = |places: &mut dyn Iterator<Item = &Placement>| -> BTreeMap<String, usize> {
      places
        .map(|place| (format!("{:?}", place.target), place.cost))
        .collect()
    };
    let scores = |places: &mut dyn Iterator<Item = &Placement>| -> BTreeMap<String, f64> {
      places
        .map(|place| (format!("{:?}", place.target), place.log_lh.value()))
        .collect()
    };
    assert_eq!(costs(&mut kept.iter().copied()), costs(&mut filtered.iter()));
    // Where the filter leaves a node one edge to cross, it multiplies instead of dividing, which can move the last bit.
    pretty_assert_map_abs_diff_eq!(
      scores(&mut kept.iter().copied()),
      scores(&mut filtered.iter()),
      epsilon = 1e-9
    );
    Ok(())
  }

  /// Parsimony reads a deleted range through its ancestral states, as the likelihood does with gaps as missing data: a
  /// subtree that carries the deleted states costs nothing on the edges of the deleted clade, and one that carries other
  /// states costs one substitution per differing site. The costs are written by hand. `D` and `E` share a deletion of
  /// the sites 2 to 4, whose states `GTA` the rest of the tree keeps.
  #[rstest]
  #[case::carries_the_deleted_states("ACGTAC", 0)]
  #[case::carries_other_states("ACCCCC", 3)]
  fn test_parsimony_reads_a_deleted_range_through_its_ancestral_states(
    #[case] pruned_seq: &str,
    #[case] cost: usize,
  ) -> Result<(), Report> {
    let seqs = [pruned_seq, "ACGTAC", "ACGTAC", "AC---C", "AC---C"];
    let fx = fixture(TREE, &seqs, false)?;
    let schedule = GraphSchedule::new(&fx.graph)?;
    let states = PathStates::new(&fx.recon.partition, &schedule)?;
    let edge_into = |name: &str| -> Result<_, Report> {
      let node = fx
        .graph
        .get_nodes()
        .find(|node| &fx.names[node.key()] == name)
        .map(|node| node.key())
        .ok_or_else(|| eyre::eyre!("no node {name}"))?;
      Ok(
        fx.graph
          .node_parent(node)?
          .ok_or_else(|| eyre::eyre!("{name} is the root"))?
          .1,
      )
    };
    let walk = Walk {
      graph: &fx.graph,
      partition: &fx.recon.partition,
      states: &states,
      gtr: &fx.recon.gtr,
      lengths: &fx.lengths,
      backward: &fx.recon.edges.backward,
      forward: &fx.recon.edges.forward,
      pruned: edge_into("A")?,
    };
    let places = walk.scores(usize::MAX)?;
    let mut expected = BTreeMap::new();
    let mut actual = BTreeMap::new();
    for target in ["DE", "D", "E", "C"] {
      let edge = edge_into(target)?;
      let place = places
        .iter()
        .find(|place| place.target == edge)
        .ok_or_else(|| eyre::eyre!("the walk did not reach {target}"))?;
      expected.insert(target, cost);
      actual.insert(target, place.cost);
    }
    assert_eq!(expected, actual);
    Ok(())
  }

  #[rstest]
  #[case::inside_the_bound(&[0.0, -760.1, -800.0, -1000.0], 10.0, Some(0))]
  #[case::on_the_bound(&[-800.0, 0.0, -760.0, -1000.0], 10.0, None)]
  #[case::outside_the_bound(&[-800.0, -755.0, 0.0, -1000.0], 10.0, None)]
  #[case::winner_not_exactly_zero(&[-1e-300, -800.0, -800.0, -800.0], 0.0, None)]
  #[case::infinite_spread(&[0.0, -800.0, -800.0, -800.0], f64::INFINITY, None)]
  #[trace]
  fn test_saturated_winner_needs_every_other_state_below_the_underflow_gap_and_the_spread(
    #[case] row: &[f64],
    #[case] spread: f64,
    #[case] expected: Option<usize>,
  ) {
    assert_eq!(saturated_winner(row, spread), expected);
  }

  struct States(Vec<(usize, u8)>);

  impl NodeSeq for States {
    fn count_states(
      &self,
      _: &Alphabet,
      _: &[(usize, usize)],
      _: &[usize],
    ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
      Ok(SmallVec::new())
    }

    fn count_reference_states(
      &self,
      _: &Alphabet,
      _: &[(usize, usize)],
      _: &[usize],
    ) -> Result<SmallVec<[usize; INLINE_STATES]>, Report> {
      Ok(SmallVec::new())
    }

    fn for_each_state(&self, ranges: &[(usize, usize)], visit: &mut dyn FnMut(usize, AsciiChar)) {
      for &(pos, state) in &self.0 {
        if range_contains(ranges, pos) {
          visit(pos, AsciiChar::from_byte_unchecked(state));
        }
      }
    }
  }

  fn saturated_log_row(winner: usize) -> SiteProfile {
    (0..4).map(|index| if index == winner { 0.0 } else { -800.0 }).collect()
  }

  fn product_with_rows(tables: Vec<SharedTable>, rows: &[(usize, u8, usize)]) -> SparseSeqDistribution {
    let char = AsciiChar::from_byte_unchecked;
    let mut default = SharedProfiles::default();
    for (index, &state) in b"ACGT".iter().enumerate() {
      default.insert(char(state), saturated_log_row(index));
    }
    let mut variable = VarPosMap::with_capacity(rows.len());
    for &(pos, label, winner) in rows {
      variable.insert(pos, char(label), &saturated_log_row(winner));
    }
    SparseSeqDistribution {
      shared: SharedTables::new(default, tables),
      variable,
      log_lh: LogLh::new(0.0),
    }
  }

  fn table(ranges: &[(usize, usize)], row: impl Fn(usize) -> SiteProfile) -> SharedTable {
    let mut profiles = SharedProfiles::default();
    for (index, &state) in b"ACGT".iter().enumerate() {
      profiles.insert(AsciiChar::from_byte_unchecked(state), row(index));
    }
    SharedTable {
      ranges: ranges.into(),
      profiles,
    }
  }

  fn kept_positions(product: &SparseSeqDistribution) -> Vec<usize> {
    product.variable.iter().map(|(&pos, _)| pos).collect()
  }

  #[test]
  fn test_saturated_explicit_rows_fold_only_onto_the_profile_they_expose() {
    let unsaturated = table(&[(0, 10)], |index| {
      (0..4).map(|other| if other == index { 0.0 } else { -1.0 }).collect()
    });
    let saturated = table(&[(30, 40)], saturated_log_row);
    let mut product = product_with_rows(
      vec![unsaturated, saturated],
      &[(5, b'A', 0), (20, b'A', 0), (35, b'C', 1)],
    );
    let states = States(vec![(5, b'A'), (20, b'A'), (35, b'C')]);
    fold_saturated(&mut product, 0.0, &states, &Alphabet::default());
    assert_eq!(product.shared.ranged.len(), 1);
    assert_eq!(kept_positions(&product), vec![5]);
  }

  #[test]
  fn test_saturated_explicit_rows_stay_where_the_vertex_has_no_canonical_state() {
    let mut product = product_with_rows(vec![], &[(7, b'A', 0), (20, b'A', 0), (25, b'C', 1)]);
    let states = States(vec![(7, b'N'), (20, b'A'), (25, b'G')]);
    fold_saturated(&mut product, 0.0, &states, &Alphabet::default());
    assert_eq!(kept_positions(&product), vec![7, 25]);
  }

  #[test]
  fn test_divisor_spread_covers_every_row_and_is_infinite_at_a_zero() {
    let char = AsciiChar::from_byte_unchecked;
    let message = |default: [f64; 4], explicit: [f64; 4]| {
      let mut shared = SharedProfiles::default();
      shared.insert(char(b'A'), smallvec![default[0], default[1], default[2], default[3]]);
      let mut variable = VarPosMap::with_capacity(1);
      variable.insert(3, char(b'C'), &explicit);
      SparseSeqDistribution {
        shared: SharedTables::new(shared, []),
        variable,
        log_lh: LogLh::new(0.0),
      }
    };
    let spread = divisor_spread(&message([0.5, 0.25, 0.125, 0.125], [0.97, 0.01, 0.01, 0.01]));
    assert!((spread - 97.0_f64.ln()).abs() < 1e-12, "{spread}");
    assert_eq!(
      divisor_spread(&message([0.5, 0.25, 0.25, 0.0], [0.25; 4])),
      f64::INFINITY
    );
  }
}
