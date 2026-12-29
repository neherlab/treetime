#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{JC69Params, jc69};
  use crate::gtr::gtr::GTR;
  use crate::partition::marginal::sparse::partition::FoldTolerance;
  use crate::partition::marginal::sparse::path_states::PathStates;
  use crate::partition::marginal::sparse::placement::{Lengths, Walk};
  use crate::test_utils::{make_nonuniform_gtr, nuc_records, run_dense_marginal, run_sparse_marginal_with_fold};
  use eyre::Report;
  use itertools::Itertools;
  use rand::RngExt;
  use rstest::rstest;
  use std::collections::{BTreeMap, BTreeSet};
  use std::fmt::Write as _;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::EdgeMap;
  use treetime_graph::node_names::NodeNames;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::{NwkParse, nwk_read};
  use treetime_utils::pretty_assert_map_abs_diff_eq;
  use treetime_utils::sync::random::get_random_number_generator;

  const N_SEEDS: u64 = 64;
  const N_SITES: usize = 24;

  /// For every subtree of random small trees, the walk reaches every edge outside the subtree, and every place it
  /// scores gives the log-likelihood, and the gain over the tree, that dense inference gives the rebuilt tree. Dense
  /// inference shares no likelihood code with sparse. The trees carry deletions above whole neighbourhoods, nested
  /// deletions and insertions, `N` runs over whole clades, and ambiguity codes.
  #[test]
  fn test_every_place_the_walk_scores_gives_the_dense_log_lh_of_the_rebuilt_tree() -> Result<(), Report> {
    for seed in 0..N_SEEDS {
      let case = Case::random(seed)?;
      let checked = walk_and_dense(&case.tree.newick(), &case.fasta(), &case.gtr()?)?;
      assert_eq!(
        checked.expected_targets, checked.actual_targets,
        "seed {seed}: the places the walk reaches"
      );
      assert!(checked.actual.len() > 1, "seed {seed}: the walk scored no place");
      pretty_assert_map_abs_diff_eq!(checked.expected, checked.actual, epsilon = 1e-9);
      pretty_assert_map_abs_diff_eq!(checked.expected_gains, checked.actual_gains, epsilon = 1e-9);
    }
    Ok(())
  }

  /// Every place of the walk fitted, and the fitted stay, give the dense log-likelihood of the tree at their lengths,
  /// at least the score at their starting lengths, and no higher dense log-likelihood when one of their fitted lengths
  /// moves by a small fraction, or up by a small step from zero: each fitted length is a maximum. For the stay, the
  /// lengths are those of its free arms, where an arm across a binary root spans both edges of the root.
  #[test]
  fn test_fitted_places_and_stays_give_the_dense_log_lh_at_their_lengths() -> Result<(), Report> {
    let mut worst_perturbed = (f64::NEG_INFINITY, String::new());
    for seed in 0..N_FITTED_SEEDS {
      let case = Case::random(seed)?;
      let newick = case.tree.newick();
      let fasta = case.fasta();
      let gtr = case.gtr()?;
      let NwkParse {
        graph,
        branch_lengths,
        names,
        ..
      } = nwk_read(newick.as_bytes())?;
      let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
      let records = nuc_records(&fasta)?;
      let (_, recon) = run_sparse_marginal_with_fold(
        &graph,
        &branch_lengths,
        &names,
        &records,
        gtr.clone(),
        FoldTolerance::EXACT,
      )?;
      let lengths: EdgeMap<f64> = branch_lengths
        .iter()
        .map(|(key, length)| (key, length.unwrap_or(0.0)))
        .collect();
      let schedule = GraphSchedule::new(&graph)?;
      let states = PathStates::new(&recon.partition, &schedule)?;
      let mut expected = Scores::new();
      let mut actual = Scores::new();
      for edge in graph.get_edges() {
        let (_, subtree) = graph.edge_endpoints(edge.key())?;
        let walk = Walk {
          graph: &graph,
          partition: &recon.partition,
          states: &states,
          gtr: &recon.gtr,
          lengths: &lengths,
          backward: &recon.edges.backward,
          forward: &recon.edges.forward,
          pruned: edge.key(),
        };
        let pruned = tree.index(&names[subtree])?;
        let starts = walk
          .scores(usize::MAX)?
          .into_iter()
          .map(|place| (place.target, place.log_lh.value()))
          .collect::<BTreeMap<_, _>>();
        for place in walk.fitted(usize::MAX, usize::MAX, usize::MAX)? {
          let (_, target_child) = graph.edge_endpoints(place.target)?;
          let target = tree.index(&names[target_child])?;
          let key = format!("seed {seed}: {} -> {}", &names[subtree], &names[target_child]);
          let at = |above: f64, below: f64, pendant: f64| tree.moved_at(pruned, target, above, below, pendant).newick();
          let Lengths { above, below, pendant } = place.lengths;
          expected.insert(key.clone(), dense_of(&at(above, below, pendant), &fasta, &gtr)?);
          actual.insert(key.clone(), place.log_lh.value());
          expected.insert(format!("{key} no worse than its start"), 0.0);
          actual.insert(
            format!("{key} no worse than its start"),
            (starts[&place.target] - place.log_lh.value()).max(0.0),
          );
          for (arm, length) in [("above", above), ("below", below), ("pendant", pendant)] {
            for moved in perturbed(length) {
              let newick = match arm {
                "above" => at(moved, below, pendant),
                "below" => at(above, moved, pendant),
                _ => at(above, below, moved),
              };
              let excess = dense_of(&newick, &fasta, &gtr)? - place.log_lh.value();
              if excess > worst_perturbed.0 {
                worst_perturbed = (excess, format!("{key}, {arm} {length} to {moved}"));
              }
            }
          }
        }
        let stay = walk.fitted_stay()?;
        // The tree with the arms of the stay at the given lengths.
        let stayed_at = |arm_lengths: &[f64]| -> Result<String, Report> {
          let mut stayed = tree.clone();
          for (arm, &length) in stay.arms.iter().zip(arm_lengths) {
            for (edge, length) in arm.edge_lengths(length, &lengths, walk.shortest_length()) {
              let (_, child) = graph.edge_endpoints(edge)?;
              let node = stayed.index(&names[child])?;
              stayed.nodes[node].length = length;
            }
          }
          Ok(stayed.newick())
        };
        let fitted_lengths = stay.arms.iter().map(|arm| arm.length).collect::<Vec<_>>();
        let key = format!("seed {seed}: stay of {}", &names[subtree]);
        expected.insert(key.clone(), dense_of(&stayed_at(&fitted_lengths)?, &fasta, &gtr)?);
        actual.insert(key.clone(), stay.log_lh.value());
        for (index, arm) in stay.arms.iter().enumerate().filter(|(_, arm)| arm.free) {
          for moved in perturbed(arm.length) {
            let mut arm_lengths = fitted_lengths.clone();
            arm_lengths[index] = moved;
            let excess = dense_of(&stayed_at(&arm_lengths)?, &fasta, &gtr)? - stay.log_lh.value();
            if excess > worst_perturbed.0 {
              worst_perturbed = (excess, format!("{key}, arm {index} {} to {moved}", arm.length));
            }
          }
        }
        expected.insert(format!("{key} no worse than the tree"), 0.0);
        actual.insert(
          format!("{key} no worse than the tree"),
          (walk.stay()?.value() - stay.log_lh.value()).max(0.0),
        );
      }
      pretty_assert_map_abs_diff_eq!(expected, actual, epsilon = 1e-9);
    }
    assert!(
      worst_perturbed.0 <= PERTURBED_TOLERANCE,
      "a perturbed length scores higher by {}: {}",
      worst_perturbed.0,
      worst_perturbed.1
    );
    Ok(())
  }

  /// At a polytomy of many divergent children, the fitted stay gives the dense log-likelihood at its lengths, is no
  /// worse than the tree, and its pendant is a maximum: the fit takes the children it does not change as one product,
  /// so no product of their many rows underflows, which would leave the pendant at its start.
  #[test]
  fn test_the_fitted_stay_at_a_large_polytomy_gives_the_dense_log_lh() -> Result<(), Report> {
    let mut rng = get_random_number_generator(7);
    let root: Vec<u8> = std::iter::repeat_with(|| BASES[rng.random_range(0..4)])
      .take(N_SITES)
      .collect();
    let mut leaves = vec![];
    let mut fasta = String::new();
    for index in 0..N_STAR_LEAVES {
      let seq = root
        .iter()
        .map(|&base| {
          if rng.random_range(0.0..1.0) < 0.3 {
            BASES[rng.random_range(0..4)]
          } else {
            base
          }
        })
        .collect::<Vec<_>>();
      writeln!(fasta, ">L{index}\n{}", String::from_utf8(seq)?)?;
      leaves.push(format!("L{index}:0.0{}", 1 + index % 9));
    }
    let newick = format!("({})root;", leaves.join(","));
    let gtr = jc69(JC69Params::default())?;
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
    let records = nuc_records(&fasta)?;
    let (_, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr.clone(),
      FoldTolerance::EXACT,
    )?;
    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    let pruned = graph.get_edges().next().ok_or_else(|| eyre::eyre!("no edge"))?.key();
    let walk = Walk {
      graph: &graph,
      partition: &recon.partition,
      states: &states,
      gtr: &recon.gtr,
      lengths: &lengths,
      backward: &recon.edges.backward,
      forward: &recon.edges.forward,
      pruned,
    };
    let stay = walk.fitted_stay()?;
    let stayed_at = |arm_lengths: &[f64]| -> Result<String, Report> {
      let mut stayed = tree.clone();
      for (arm, &length) in stay.arms.iter().zip(arm_lengths) {
        for (edge, length) in arm.edge_lengths(length, &lengths, walk.shortest_length()) {
          let (_, child) = graph.edge_endpoints(edge)?;
          let node = stayed.index(&names[child])?;
          stayed.nodes[node].length = length;
        }
      }
      Ok(stayed.newick())
    };
    let fitted_lengths = stay.arms.iter().map(|arm| arm.length).collect::<Vec<_>>();
    let mut excess = 0.0_f64;
    for (index, arm) in stay.arms.iter().enumerate().filter(|(_, arm)| arm.free) {
      for moved in perturbed(arm.length) {
        let mut arm_lengths = fitted_lengths.clone();
        arm_lengths[index] = moved;
        excess = excess.max(dense_of(&stayed_at(&arm_lengths)?, &fasta, &gtr)? - stay.log_lh.value());
      }
    }
    pretty_assert_map_abs_diff_eq!(
      BTreeMap::from([
        ("fitted stay", dense_of(&stayed_at(&fitted_lengths)?, &fasta, &gtr)?),
        ("no worse", 0.0),
        ("gain of a perturbed length", 0.0)
      ]),
      BTreeMap::from([
        ("fitted stay", stay.log_lh.value()),
        ("no worse", (walk.stay()?.value() - stay.log_lh.value()).max(0.0)),
        ("gain of a perturbed length", excess)
      ]),
      epsilon = 1e-8
    );
    Ok(())
  }

  const N_STAR_LEAVES: usize = 1500;

  const N_FITTED_SEEDS: u64 = 24;
  /// The fraction by which a fitted length moves.
  const PERTURBATION: f64 = 0.05;
  /// The step up from a fitted length at or near zero, which a fraction would leave in place.
  const STEP_FROM_ZERO: f64 = 1e-3;

  /// The lengths a fitted length moves to: a fraction down and up, or a step up from zero.
  fn perturbed(length: f64) -> Vec<f64> {
    if length < STEP_FROM_ZERO {
      vec![length + STEP_FROM_ZERO]
    } else {
      vec![length * (1.0 - PERTURBATION), length * (1.0 + PERTURBATION)]
    }
  }
  /// What moving one fitted length may gain: the fit stops when a round gains less than its tolerance.
  const PERTURBED_TOLERANCE: f64 = 1e-9;

  type Scores = BTreeMap<String, f64>;

  struct Checked {
    /// The log-likelihood of the tree and of every rebuilt tree, from dense inference and from the walk.
    expected: Scores,
    actual: Scores,
    /// The gain of every move over the tree, which the walk scores as the stay of the subtree.
    expected_gains: Scores,
    actual_gains: Scores,
    /// For every pruned subtree, the edges outside it whose places change the topology, named by their child node, and
    /// those the walk scored.
    expected_targets: BTreeMap<String, BTreeSet<String>>,
    actual_targets: BTreeMap<String, BTreeSet<String>>,
  }

  fn walk_and_dense(newick: &str, fasta: &str, gtr: &GTR) -> Result<Checked, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    let tree = Tree::from_graph(&graph, &names, &branch_lengths)?;
    let records = nuc_records(fasta)?;
    let (sparse_log_lh, recon) = run_sparse_marginal_with_fold(
      &graph,
      &branch_lengths,
      &names,
      &records,
      gtr.clone(),
      FoldTolerance::EXACT,
    )?;
    let dense_log_lh = dense_of(newick, fasta, gtr)?;
    let mut checked = Checked {
      expected: BTreeMap::from([(format!("tree {newick}"), dense_log_lh)]),
      actual: BTreeMap::from([(format!("tree {newick}"), sparse_log_lh)]),
      expected_gains: BTreeMap::new(),
      actual_gains: BTreeMap::new(),
      expected_targets: BTreeMap::new(),
      actual_targets: BTreeMap::new(),
    };

    let lengths: EdgeMap<f64> = branch_lengths
      .iter()
      .map(|(key, length)| (key, length.unwrap_or(0.0)))
      .collect();
    let schedule = GraphSchedule::new(&graph)?;
    let states = PathStates::new(&recon.partition, &schedule)?;
    for edge in graph.get_edges() {
      let (_, subtree) = graph.edge_endpoints(edge.key())?;
      let walk = Walk {
        graph: &graph,
        partition: &recon.partition,
        states: &states,
        gtr: &recon.gtr,
        lengths: &lengths,
        backward: &recon.edges.backward,
        forward: &recon.edges.forward,
        pruned: edge.key(),
      };
      let pruned = tree.index(&names[subtree])?;
      let inside = tree.nodes_below(pruned);
      // A place that gives back the leaf bipartitions of the tree gives back its unrooted topology: it is the stay.
      let splits = tree.splits();
      let moved = |target: usize| {
        tree.moved(
          pruned,
          target,
          tree.nodes[target].length / 2.0,
          tree.nodes[pruned].length,
        )
      };
      let stay = walk.stay()?.value();
      checked
        .expected
        .insert(format!("stay of {}", &names[subtree]), dense_log_lh);
      checked.actual.insert(format!("stay of {}", &names[subtree]), stay);
      checked.expected_targets.insert(
        names[subtree].to_owned(),
        (0..tree.nodes.len())
          .filter(|&node| node != tree.root && !inside.contains(&node) && moved(node).splits() != splits)
          .map(|node| tree.nodes[node].name.clone())
          .collect(),
      );
      let reached = checked.actual_targets.entry(names[subtree].to_owned()).or_default();
      for place in walk
        .scores(usize::MAX)
        .map_err(|e| eyre::eyre!("pruning {}: {e}", &names[subtree]))?
      {
        let (_, target_child) = graph.edge_endpoints(place.target)?;
        reached.insert(names[target_child].to_owned());
        let target = tree.index(&names[target_child])?;
        let rebuilt = tree
          .moved(pruned, target, place.lengths.above, place.lengths.pendant)
          .newick();
        let key = format!("{} -> {}: {rebuilt}", &names[subtree], &names[target_child]);
        let expected = dense_of(&rebuilt, fasta, gtr)?;
        checked.expected_gains.insert(key.clone(), expected - dense_log_lh);
        checked.actual_gains.insert(key.clone(), place.log_lh.value() - stay);
        // The two arms of the split edge add up to its length.
        checked
          .expected
          .insert(format!("split of {key}"), tree.nodes[target].length);
        checked
          .actual
          .insert(format!("split of {key}"), place.lengths.above + place.lengths.below);
        checked.expected.insert(key.clone(), expected);
        checked.actual.insert(key, place.log_lh.value());
      }
    }
    Ok(checked)
  }

  fn dense_of(newick: &str, fasta: &str, gtr: &GTR) -> Result<f64, Report> {
    let NwkParse {
      graph,
      branch_lengths,
      names,
      ..
    } = nwk_read(newick.as_bytes())?;
    Ok(run_dense_marginal(&graph, &branch_lengths, &names, &nuc_records(fasta)?, gtr.clone())?.0)
  }

  /// A random small tree with sequences evolved along it, then marred by missing data.
  struct Case {
    tree: Tree,
    seqs: BTreeMap<String, Vec<u8>>,
    nonuniform: bool,
  }

  impl Case {
    fn random(seed: u64) -> Result<Self, Report> {
      let mut rng = get_random_number_generator(seed);
      let n_leaves = rng.random_range(4..=10);
      let tree = Tree::random(&mut rng, n_leaves);
      let mut seqs = BTreeMap::new();
      let root: Vec<u8> = std::iter::repeat_with(|| BASES[rng.random_range(0..4)])
        .take(N_SITES)
        .collect();
      tree.evolve(&mut rng, tree.root, root, &mut seqs);
      // Up to three events on clades, which nest and overlap: a deletion in the clade, which above a whole
      // neighbourhood leaves the walk inside the deleted range; an insertion, a stretch that only the clade has; and a
      // stretch, up to the whole sequence, that the clade has no data at.
      for _ in 0..rng.random_range(0..=3) {
        let clade = rng.random_range(0..tree.nodes.len());
        let below = tree.leaves_below(clade);
        let (letter, leaves, max_len) = match rng.random_range(0..3) {
          0 => (b'-', below, 10),
          1 => (
            b'-',
            tree
              .leaves_below(tree.root)
              .into_iter()
              .filter(|leaf| !below.contains(leaf))
              .collect(),
            10,
          ),
          _ => (b'N', below, N_SITES),
        };
        let (start, end) = random_run(&mut rng, max_len);
        for leaf in leaves {
          if let Some(seq) = seqs.get_mut(&tree.nodes[leaf].name) {
            seq[start..end].fill(letter);
          }
        }
      }
      for seq in seqs.values_mut() {
        if rng.random_bool(0.3) {
          let (start, end) = random_run(&mut rng, 6);
          seq[start..end].fill(b'-');
        }
        if rng.random_bool(0.3) {
          let (start, end) = random_run(&mut rng, 6);
          seq[start..end].fill(b'N');
        }
        if rng.random_bool(0.3) {
          let pos = rng.random_range(0..N_SITES);
          seq[pos] = b"RYKMSW"[rng.random_range(0..6)];
        }
      }
      Ok(Self {
        tree,
        seqs,
        nonuniform: seed % 2 == 1,
      })
    }

    fn gtr(&self) -> Result<GTR, Report> {
      if self.nonuniform {
        make_nonuniform_gtr()
      } else {
        jc69(JC69Params::default())
      }
    }

    fn fasta(&self) -> String {
      self
        .seqs
        .iter()
        .map(|(name, seq)| format!(">{name}\n{}\n", String::from_utf8_lossy(seq)))
        .join("")
    }
  }

  const BASES: [u8; 4] = *b"ACGT";

  fn random_run(rng: &mut impl RngExt, max_len: usize) -> (usize, usize) {
    let len = rng.random_range(2..=max_len);
    let start = rng.random_range(0..=N_SITES - len);
    (start, start + len)
  }

  #[derive(Clone)]
  struct TreeNode {
    name: String,
    children: Vec<usize>,
    parent: Option<usize>,
    /// The length of the edge into the node.
    length: f64,
  }

  /// A tree on the side of the test, from which both the original and the rebuilt trees are written as Newick, so
  /// that the expected log-likelihoods never pass through the graph the walk reads.
  #[derive(Clone)]
  struct Tree {
    nodes: Vec<TreeNode>,
    root: usize,
  }

  impl Tree {
    /// Grows a tree leaf by leaf: mostly by splitting a random edge, sometimes by adding a child to an internal node,
    /// which makes polytomies.
    fn random(rng: &mut impl RngExt, n_leaves: usize) -> Self {
      let mut tree = Self { nodes: vec![], root: 0 };
      let root = tree.add("n0", None, 0.0);
      let a = tree.add("L0", Some(root), random_length(rng));
      let b = tree.add("L1", Some(root), random_length(rng));
      tree.nodes[root].children = vec![a, b];
      for leaf in 2..n_leaves {
        let internal = (0..tree.nodes.len())
          .filter(|&node| !tree.nodes[node].children.is_empty())
          .collect_vec();
        if rng.random_bool(0.25) {
          let parent = internal[rng.random_range(0..internal.len())];
          let child = tree.add(&format!("L{leaf}"), Some(parent), random_length(rng));
          tree.nodes[parent].children.push(child);
        } else {
          let edges = (0..tree.nodes.len()).filter(|&node| node != tree.root).collect_vec();
          let below = edges[rng.random_range(0..edges.len())];
          let name = format!("n{}", tree.nodes.len());
          let at = rng.random_range(0.1..0.9) * tree.nodes[below].length;
          let new = tree.split(below, at, &name);
          let child = tree.add(&format!("L{leaf}"), Some(new), random_length(rng));
          tree.nodes[new].children.push(child);
        }
      }
      tree
    }

    /// The same tree as the graph, with the names of its nodes, every one of which must be named.
    fn from_graph(graph: &Graph, names: &NodeNames, lengths: &EdgeMap<Option<f64>>) -> Result<Self, Report> {
      let mut tree = Self { nodes: vec![], root: 0 };
      let mut index = BTreeMap::new();
      for node in graph.get_nodes() {
        index.insert(node.key(), tree.add(&names[node.key()], None, 0.0));
      }
      for edge in graph.get_edges() {
        let (parent, child) = graph.edge_endpoints(edge.key())?;
        let (parent, child) = (index[&parent], index[&child]);
        tree.nodes[child].parent = Some(parent);
        tree.nodes[child].length = lengths[edge.key()].unwrap_or(0.0);
        tree.nodes[parent].children.push(child);
      }
      tree.root = index[&graph.root_key()?];
      Ok(tree)
    }

    fn add(&mut self, name: &str, parent: Option<usize>, length: f64) -> usize {
      self.nodes.push(TreeNode {
        name: name.to_owned(),
        children: vec![],
        parent,
        length,
      });
      self.nodes.len() - 1
    }

    /// Splits the edge into `below` at distance `at` from its upper end with a new node, and returns the new node.
    fn split(&mut self, below: usize, at: f64, name: &str) -> usize {
      let parent = self.nodes[below].parent.expect("the root has no edge to split");
      let new = self.add(name, Some(parent), at);
      for child in &mut self.nodes[parent].children {
        if *child == below {
          *child = new;
        }
      }
      self.nodes[below].parent = Some(new);
      self.nodes[below].length -= at;
      self.nodes[new].children.push(below);
      new
    }

    fn index(&self, name: &str) -> Result<usize, Report> {
      self
        .nodes
        .iter()
        .position(|node| node.name == name)
        .ok_or_else(|| eyre::eyre!("no node {name}"))
    }

    fn nodes_below(&self, node: usize) -> BTreeSet<usize> {
      std::iter::once(node)
        .chain(
          self.nodes[node]
            .children
            .iter()
            .flat_map(|&child| self.nodes_below(child)),
        )
        .collect()
    }

    /// The leaf bipartitions of the unrooted tree, each as the side without the first leaf by name.
    fn splits(&self) -> BTreeSet<BTreeSet<String>> {
      let leaves = self.leaves_below(self.root);
      let first = leaves.iter().map(|&leaf| self.nodes[leaf].name.clone()).min();
      (0..self.nodes.len())
        .filter(|&node| node != self.root)
        .map(|node| {
          let below = self
            .leaves_below(node)
            .into_iter()
            .map(|leaf| self.nodes[leaf].name.clone())
            .collect::<BTreeSet<_>>();
          if first.as_ref().is_some_and(|first| below.contains(first)) {
            leaves
              .iter()
              .map(|&leaf| self.nodes[leaf].name.clone())
              .filter(|name| !below.contains(name))
              .collect()
          } else {
            below
          }
        })
        .filter(|side| side.len() > 1 && side.len() + 1 < leaves.len())
        .collect()
    }

    fn leaves_below(&self, node: usize) -> Vec<usize> {
      if self.nodes[node].children.is_empty() {
        return vec![node];
      }
      self.nodes[node]
        .children
        .iter()
        .flat_map(|&child| self.leaves_below(child))
        .collect()
    }

    fn evolve(&self, rng: &mut impl RngExt, node: usize, seq: Vec<u8>, seqs: &mut BTreeMap<String, Vec<u8>>) {
      if self.nodes[node].children.is_empty() {
        seqs.insert(self.nodes[node].name.clone(), seq);
        return;
      }
      for &child in &self.nodes[node].children {
        let p = 0.75 * (1.0 - (-4.0 / 3.0 * self.nodes[child].length).exp());
        let child_seq = seq
          .iter()
          .map(|&base| {
            if rng.random_bool(p) {
              BASES[rng.random_range(0..4)]
            } else {
              base
            }
          })
          .collect();
        self.evolve(rng, child, child_seq, seqs);
      }
    }

    /// The tree with the subtree of `pruned` moved onto the edge into `target`, joined at distance `at` below the
    /// upper end of that edge, on a pendant edge of length `pendant`. The node the subtree leaves stays, with whatever
    /// neighbours remain, as the walk sees it, except a root left with one child, which is dropped with its edge: under
    /// a reversible model with the stationary prior at the root, neither changes the likelihood.
    /// The same, with the lengths from `NEW` up and down the split edge both given.
    fn moved_at(&self, pruned: usize, target: usize, above: f64, below: f64, pendant: f64) -> Self {
      let mut tree = self.moved(pruned, target, above, pendant);
      tree.nodes[target].length = below;
      if let Ok(new) = tree.index("NEW") {
        tree.nodes[new].length = above;
      }
      tree
    }

    fn moved(&self, pruned: usize, target: usize, at: f64, pendant: f64) -> Self {
      let mut tree = self.clone();
      let parent = tree.nodes[pruned].parent.expect("the root is not pruned");
      tree.nodes[parent].children.retain(|&child| child != pruned);
      let new = tree.split(target, at, "NEW");
      tree.nodes[new].children.push(pruned);
      tree.nodes[pruned].parent = Some(new);
      tree.nodes[pruned].length = pendant;
      while tree.nodes[tree.root].children.len() == 1 {
        let child = tree.nodes[tree.root].children[0];
        tree.nodes[child].parent = None;
        tree.root = child;
      }
      tree
    }

    fn newick(&self) -> String {
      format!("{};", self.newick_of(self.root))
    }

    fn newick_of(&self, node: usize) -> String {
      let TreeNode {
        name, children, length, ..
      } = &self.nodes[node];
      let label = if node == self.root {
        name.clone()
      } else {
        format!("{name}:{length}")
      };
      if children.is_empty() {
        label
      } else {
        format!(
          "({}){label}",
          children.iter().map(|&child| self.newick_of(child)).join(",")
        )
      }
    }
  }

  fn random_length(rng: &mut impl RngExt) -> f64 {
    rng.random_range(0.02..0.3)
  }

  /// Cases the random ones found, kept with the smallest data that shows them.
  #[rstest]
  #[case::seed_16(
    "(((L0:0.015,(L2:0.11,(L3:0.23,L4:0.074)n7:0.034)n5:0.18)n3:0.036,L5:0.16)n9:0.0098,L1:0.11)n0;",
    ">L0\nCAGGCGGTGC------CGCGAAAA\n>L1\nCAGGCAGTGNN----CAGCGAAKA\n>L2\nCAGAMG---CCCAACTCGCGAAAA\n>L3\nNNNNNNNNN---------NTAAAC\n>L4\nNNNNNNNNN---------NGAAAA\n>L5\nCAGCCGGTCG-----CCACGAAAA\n"
  )]
  #[case::seed_3(
    "(L0:0.2,((L1:0.21,L2:0.07)n3:0.04,L3:0.18)n5:0.006)n0;",
    ">L0\nCCCACACTGCCATTAAGACTCGCG\n>L1\nACCGCA------NNNNWACTGTCT\n>L2\nACCGCW------ATGTGACTCGCT\n>L3\nACCACATTA----TGTGACTCGCT\n"
  )]
  fn test_found_cases_give_the_dense_log_lh_of_the_rebuilt_tree(
    #[case] newick: &str,
    #[case] fasta: &str,
    #[values(false, true)] nonuniform: bool,
  ) -> Result<(), Report> {
    let gtr = if nonuniform {
      make_nonuniform_gtr()?
    } else {
      jc69(JC69Params::default())?
    };
    let checked = walk_and_dense(newick, fasta, &gtr)?;
    assert_eq!(checked.expected_targets, checked.actual_targets);
    pretty_assert_map_abs_diff_eq!(checked.expected, checked.actual, epsilon = 1e-9);
    pretty_assert_map_abs_diff_eq!(checked.expected_gains, checked.actual_gains, epsilon = 1e-9);
    Ok(())
  }
}
