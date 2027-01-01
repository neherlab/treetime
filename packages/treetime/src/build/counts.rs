use crate::alphabet::alphabet::Alphabet;
use crate::build::mat::Mat;
use crate::gtr::infer_gtr::common::MutationCounts;
use crate::make_internal_report;
use crate::partition::resolve::{PartitionLayout, PartitionPlan};
use eyre::Report;
use itertools::izip;
use ndarray::{Array1, Array2};
use num_traits::ToPrimitive;
use treetime_utils::cast::ToF64Exact;

/// Validated total assignment of alignment columns `0..length` to `0..n_partitions`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ColumnAssignment {
  n_partitions: usize,
  site_partition: Vec<usize>,
}

impl ColumnAssignment {
  #[cfg(test)]
  pub(crate) fn whole(length: usize) -> Self {
    Self {
      n_partitions: 1,
      site_partition: vec![0; length],
    }
  }

  pub(crate) fn from_plans(length: usize, plans: &[PartitionPlan]) -> Result<Self, Report> {
    let layouts: Vec<&PartitionLayout> = plans.iter().map(|plan| &plan.layout).collect();
    Self::from_layout_refs(length, &layouts)
  }

  #[cfg(test)]
  pub(crate) fn from_layouts(length: usize, layouts: &[PartitionLayout]) -> Result<Self, Report> {
    let refs: Vec<&PartitionLayout> = layouts.iter().collect();
    Self::from_layout_refs(length, &refs)
  }

  fn from_layout_refs(length: usize, layouts: &[&PartitionLayout]) -> Result<Self, Report> {
    if layouts.is_empty() {
      return Err(make_internal_report!("Partition layout list cannot be empty"));
    }
    let first_alignment = layouts[0].alignment;
    let mut assigned = vec![None::<usize>; length];

    for (part_idx, layout) in layouts.iter().enumerate() {
      if layout.alignment != first_alignment {
        return Err(make_internal_report!(
          "Builder partition layouts must belong to one alignment, but saw alignments {} and {}",
          first_alignment,
          layout.alignment
        ));
      }
      for &col in &layout.columns {
        let Some(slot) = assigned.get_mut(col) else {
          return Err(make_internal_report!(
            "Partition {} references column {col}, outside alignment length {length}",
            layout.label()
          ));
        };
        if let Some(prev) = *slot {
          return Err(make_internal_report!(
            "Column {col} is assigned to both partition {} and partition {}",
            layouts[prev].label(),
            layout.label()
          ));
        }
        *slot = Some(part_idx);
      }
    }

    let mut site_partition = Vec::with_capacity(length);
    for (col, slot) in assigned.into_iter().enumerate() {
      let Some(part_idx) = slot else {
        return Err(make_internal_report!(
          "Column {col} is not covered by any partition layout"
        ));
      };
      site_partition.push(part_idx);
    }

    Ok(Self {
      n_partitions: layouts.len(),
      site_partition,
    })
  }

  #[inline]
  pub(crate) fn n_partitions(&self) -> usize {
    self.n_partitions
  }

  #[inline]
  pub(crate) fn length(&self) -> usize {
    self.site_partition.len()
  }

  #[inline]
  pub(crate) fn partition_of(&self, pos: usize) -> usize {
    self.site_partition[pos]
  }

  #[inline]
  pub(crate) fn site_partition(&self) -> &[usize] {
    &self.site_partition
  }
}

/// Exact substitution counts, branch-length state exposures, root composition, and per-site
/// substitution counts collected from a `Mat`.
#[derive(Clone, Debug)]
pub(crate) struct MatMutationStats {
  pub(crate) partitions: Vec<MutationCounts>,
  pub(crate) site_hits: Vec<usize>,
  pub(crate) total_mutations: usize,
}

/// Collects exact per-partition `MutationCounts` (`nij[[to, from]]`, `Ti[state]`,
/// `root_state[state]`) and per-site branch hit counts from a `Mat`.
///
/// When `observed` is `Some(mask)`, columns with `mask[pos] == false` (entirely unobserved across
/// all samples) are excluded from `root_state`, `Ti`, `nij`, and `site_hits` so fallback consensus
/// characters do not inject artificial state exposures.
///
/// Edge lengths use the standard MAT parsimony convention `len(e) = edge_subs(e).len() / L`.
/// State exposures `Ti` are accumulated in exact `i128` half-mutation units (`2 * L * Ti`) via a
/// postorder descendant-mutation telescoping sum:
///
/// - Start with `Ti_half[p][s] = 2 * root_count[p][s] * total_muts`.
/// - For each edge `e = (u -> v)` with `m_e` substitutions and `desc_muts[v]` substitutions
///   strictly below `v`, every substitution `from -> to` at site `pos` transfers
///   `shift = 2 * desc_muts[v] + m_e` half-mutation units from `from` to `to`.
///
/// Because each site's state transitions telescope along every root-to-leaf path, the result is
/// mathematically identical to summing midpoint branch exposures over every edge, requires no
/// per-edge `P * K` pass, and is bit-for-bit invariant under sibling permutations.
pub(crate) fn collect_mat_mutation_stats(
  mat: &Mat,
  alphabet: &Alphabet,
  assignment: &ColumnAssignment,
  observed: Option<&[bool]>,
) -> Result<MatMutationStats, Report> {
  let length = mat.reference().len();
  if assignment.length() != length {
    return Err(make_internal_report!(
      "Column assignment length {} does not match MAT reference length {length}",
      assignment.length()
    ));
  }
  if let Some(mask) = observed
    && mask.len() != length
  {
    return Err(make_internal_report!(
      "Observed column mask length {} does not match MAT reference length {length}",
      mask.len()
    ));
  }

  let n_states = alphabet.n_canonical();
  let n_partitions = assignment.n_partitions();
  let mut root_counts = vec![vec![0_usize; n_states]; n_partitions];
  for (pos, &ch) in mat.reference().iter().enumerate() {
    if observed.is_some_and(|mask| !mask[pos]) {
      continue;
    }
    let state = alphabet.index(ch)?;
    let part = assignment.partition_of(pos);
    root_counts[part][state] += 1;
  }

  let mut nij = vec![Array2::<f64>::zeros((n_states, n_states)); n_partitions];
  let mut site_hits = vec![0_usize; length];

  if length == 0 {
    let partitions = root_counts
      .into_iter()
      .zip(nij)
      .map(|(root_row, nij)| MutationCounts {
        nij,
        Ti: Array1::zeros(n_states),
        root_state: Array1::from_vec(root_row.into_iter().map(ToF64Exact::to_f64_exact).collect()),
      })
      .collect();
    return Ok(MatMutationStats {
      partitions,
      site_hits,
      total_mutations: 0,
    });
  }

  let preorder = mat.preorder();
  let max_node_idx = preorder.iter().map(|node| node.as_usize()).max().unwrap_or(0);
  let mut desc_muts = vec![0_u128; max_node_idx + 1];
  for &node in preorder.iter().rev() {
    let mut below = 0_u128;
    for (child, edge) in mat.children(node) {
      let m_e = u128::try_from(mat.edge_subs(edge).len())?;
      below = below
        .checked_add(m_e)
        .and_then(|acc| acc.checked_add(desc_muts[child.as_usize()]))
        .ok_or_else(|| make_internal_report!("Mutation count overflow while accumulating descendant lengths"))?;
    }
    desc_muts[node.as_usize()] = below;
  }

  let total_muts_u128 = desc_muts[mat.root().as_usize()];
  let total_muts_i128 = i128::try_from(total_muts_u128)?;
  let total_mutations = usize::try_from(total_muts_u128)?;

  let mut ti_half_muts: Vec<Vec<i128>> = root_counts
    .iter()
    .map(|row| {
      row
        .iter()
        .map(|&count| {
          let count_i128 = i128::try_from(count)?;
          2_i128
            .checked_mul(count_i128)
            .and_then(|v| v.checked_mul(total_muts_i128))
            .ok_or_else(|| make_internal_report!("Exposure count overflow"))
        })
        .collect::<Result<Vec<_>, Report>>()
    })
    .collect::<Result<Vec<_>, Report>>()?;

  for &node in &preorder {
    for (child, edge) in mat.children(node) {
      let edge_subs = mat.edge_subs(edge);
      if edge_subs.is_empty() {
        continue;
      }
      let m_e = i128::try_from(edge_subs.len())?;
      let child_desc = i128::try_from(desc_muts[child.as_usize()])?;
      let shift = 2_i128
        .checked_mul(child_desc)
        .and_then(|v| v.checked_add(m_e))
        .ok_or_else(|| make_internal_report!("Exposure shift overflow"))?;

      for sub in edge_subs {
        sub.check_canonical(alphabet)?;
        let pos = sub.pos();
        if pos >= length {
          return Err(make_internal_report!(
            "Substitution position {pos} exceeds MAT reference length {length}"
          ));
        }
        if observed.is_some_and(|mask| !mask[pos]) {
          continue;
        }
        let from = alphabet.index(sub.reff())?;
        let to = alphabet.index(sub.qry())?;
        if from == to {
          continue;
        }
        let part = assignment.partition_of(pos);
        nij[part][[to, from]] += 1.0;
        ti_half_muts[part][from] -= shift;
        ti_half_muts[part][to] += shift;
        site_hits[pos] += 1;
      }
    }
  }

  let denom = 2.0 * length.to_f64_exact();
  let partitions = izip!(root_counts, nij, ti_half_muts)
    .map(|(root_row, nij, ti_row)| {
      let mut Ti = Array1::<f64>::zeros(n_states);
      for (slot, val) in Ti.iter_mut().zip(ti_row) {
        if val < 0 {
          return Err(make_internal_report!(
            "Negative state exposure ({val}) indicates inconsistent MAT edge substitutions"
          ));
        }
        let val_f64 = val
          .to_f64()
          .ok_or_else(|| make_internal_report!("Failed to convert exposure count {val} to f64"))?;
        *slot = val_f64 / denom;
      }
      let root_state = Array1::from_vec(root_row.into_iter().map(ToF64Exact::to_f64_exact).collect());
      Ok(MutationCounts { nij, Ti, root_state })
    })
    .collect::<Result<Vec<_>, Report>>()?;

  Ok(MatMutationStats {
    partitions,
    site_hits,
    total_mutations,
  })
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::alphabet::alphabet::AlphabetName;
  use crate::build::fitch_partition::fitch_partition;
  use crate::build::samples::Samples;
  use crate::cancel::NoopCancel;
  use crate::gtr::infer_gtr::common::{GtrSharing, InferGtrOptions, infer_gtr_group};
  use crate::partition::fitch::gtr_inference::get_mutation_counts_fitch;
  use crate::partition::resolve::PartitionOrigin;
  use crate::progress::NoopProgress;
  use crate::seq::alignment::NodeSeqInput;
  use crate::seq::mutation::Sub;
  use std::collections::BTreeMap;
  use treetime_graph::graph::Graph;
  use treetime_graph::key_map::{EdgeMap, NodeMap};
  use treetime_graph::node::GraphNodeKey;
  use treetime_primitives::{AsciiChar, Seq};

  fn make_seq(s: &str) -> Seq {
    s.bytes().map(AsciiChar::from_byte_unchecked).collect()
  }

  /// Independent edge-by-edge reference oracle that materializes the sequence at every node.
  fn oracle_counts(
    mat: &Mat,
    alphabet: &Alphabet,
    assignment: &ColumnAssignment,
  ) -> (Vec<MutationCounts>, Vec<usize>) {
    let n_states = alphabet.n_canonical();
    let n_parts = assignment.n_partitions();
    let length = mat.reference().len();
    let length_f = length.to_f64_exact();

    let mut root_state = vec![Array1::<f64>::zeros(n_states); n_parts];
    for (pos, &ch) in mat.reference().iter().enumerate() {
      let s = alphabet.index(ch).expect("canonical");
      root_state[assignment.partition_of(pos)][s] += 1.0;
    }

    let mut nij = vec![Array2::<f64>::zeros((n_states, n_states)); n_parts];
    let mut Ti = vec![Array1::<f64>::zeros(n_states); n_parts];
    let mut site_hits = vec![0_usize; length];

    let mut node_seqs: BTreeMap<GraphNodeKey, Seq> = BTreeMap::new();
    node_seqs.insert(mat.root(), mat.reference().clone());

    for node in mat.preorder() {
      let parent_seq = node_seqs[&node].clone();
      for (child, edge) in mat.children(node) {
        let mut child_seq = parent_seq.clone();
        let edge_subs = mat.edge_subs(edge);
        let branch_len = edge_subs.len().to_f64_exact() / length_f;

        for sub in edge_subs {
          assert_eq!(parent_seq[sub.pos()], sub.reff());
          child_seq[sub.pos()] = sub.qry();
        }

        for (pos, &ch) in child_seq.iter().enumerate() {
          let s = alphabet.index(ch).expect("canonical");
          Ti[assignment.partition_of(pos)][s] += branch_len;
        }
        for sub in edge_subs {
          let from = alphabet.index(sub.reff()).expect("canonical");
          let to = alphabet.index(sub.qry()).expect("canonical");
          let p = assignment.partition_of(sub.pos());
          nij[p][[to, from]] += 1.0;
          Ti[p][to] -= 0.5 * branch_len;
          Ti[p][from] += 0.5 * branch_len;
          site_hits[sub.pos()] += 1;
        }

        node_seqs.insert(child, child_seq);
      }
    }

    let partitions = izip!(nij, Ti, root_state)
      .map(|(nij, Ti, root_state)| MutationCounts { nij, Ti, root_state })
      .collect();
    (partitions, site_hits)
  }

  fn sub(reff: u8, pos: usize, qry: u8) -> Sub {
    Sub::new(
      AsciiChar::from_byte_unchecked(reff),
      pos,
      AsciiChar::from_byte_unchecked(qry),
    )
    .expect("valid sub")
  }

  fn assert_counts_close(actual: &[MutationCounts], expected: &[MutationCounts], tol: f64) {
    assert_eq!(actual.len(), expected.len());
    for (a, e) in izip!(actual, expected) {
      assert_eq!(a.nij.dim(), e.nij.dim());
      for (&av, &ev) in izip!(a.nij.iter(), e.nij.iter()) {
        assert!((av - ev).abs() <= tol, "nij mismatch: {av} vs {ev}");
      }
      for (&av, &ev) in izip!(a.Ti.iter(), e.Ti.iter()) {
        assert!((av - ev).abs() <= tol, "Ti mismatch: {av} vs {ev}");
      }
      for (&av, &ev) in izip!(a.root_state.iter(), e.root_state.iter()) {
        assert!((av - ev).abs() <= tol, "root_state mismatch: {av} vs {ev}");
      }
    }
  }

  fn make_layout(number: usize, columns: Vec<usize>) -> PartitionLayout {
    PartitionLayout {
      number,
      name: None,
      alignment: 1,
      columns,
      origin: PartitionOrigin::default(),
    }
  }

  #[test]
  fn two_sibling_counterexample_has_exact_exposures() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let mut graph = Graph::new();
    let root = graph.add_node();
    let c1 = graph.add_node();
    let c2 = graph.add_node();
    let e1 = graph.add_edge(root, c1)?;
    let e2 = graph.add_edge(root, c2)?;

    let mut subs = vec![vec![]; e1.as_usize().max(e2.as_usize()) + 1];
    subs[e1.as_usize()] = vec![sub(b'A', 0, b'C')];
    subs[e2.as_usize()] = vec![sub(b'A', 1, b'C')];
    let samples = BTreeMap::from([(c1, 0), (c2, 1)]);
    let mat = Mat::from_parts(graph, root, make_seq("AA"), subs, samples);

    let stats = collect_mat_mutation_stats(&mat, &alphabet, &ColumnAssignment::whole(2), None)?;
    let counts = &stats.partitions[0];
    let idx_a = alphabet.index(AsciiChar::from_byte_unchecked(b'A'))?;
    let idx_c = alphabet.index(AsciiChar::from_byte_unchecked(b'C'))?;

    assert!((counts.Ti[idx_a] - 1.5).abs() < 1e-12, "Ti[A] = {}", counts.Ti[idx_a]);
    assert!((counts.Ti[idx_c] - 0.5).abs() < 1e-12, "Ti[C] = {}", counts.Ti[idx_c]);
    assert!((counts.nij[[idx_c, idx_a]] - 2.0).abs() < 1e-12);
    assert!((counts.root_state[idx_a] - 2.0).abs() < 1e-12);
    assert_eq!(stats.site_hits, vec![1, 1]);
    assert_eq!(stats.total_mutations, 2);
    Ok(())
  }

  #[test]
  fn matches_oracle_sibling_permutations_and_partition_sum() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    // Complex tree with multifurcation at root, zero-length internal & terminal edges,
    // multi-hit branches, and back-mutations (A -> C -> G -> A).
    let build_tree = |reverse_siblings: bool| -> Result<Mat, Report> {
      let mut graph = Graph::new();
      let root = graph.add_node();
      let a = graph.add_node();
      let b = graph.add_node();
      let c = graph.add_node();
      let a1 = graph.add_node();
      let a2 = graph.add_node();
      let a3 = graph.add_node();
      let b1 = graph.add_node();
      let b2 = graph.add_node();
      let a2x = graph.add_node();
      let a2y = graph.add_node();

      let mut add_children = |parent: GraphNodeKey, list: &[(GraphNodeKey, Vec<Sub>)]| -> Result<Vec<(usize, Vec<Sub>)>, Report> {
        let mut out = vec![];
        if reverse_siblings {
          for (child, s) in list.iter().rev() {
            let e = graph.add_edge(parent, *child)?;
            out.push((e.as_usize(), s.clone()));
          }
        } else {
          for (child, s) in list {
            let e = graph.add_edge(parent, *child)?;
            out.push((e.as_usize(), s.clone()));
          }
        }
        Ok(out)
      };

      let mut edge_entries = vec![];
      // Reference: "ACGTTACG" (len 8)
      edge_entries.extend(add_children(
        root,
        &[
          (a, vec![sub(b'A', 0, b'C'), sub(b'G', 2, b'T')]),
          (b, vec![]), // zero-length internal edge
          (c, vec![sub(b'T', 3, b'A'), sub(b'G', 7, b'C')]),
        ],
      )?);
      edge_entries.extend(add_children(
        a,
        &[
          (a1, vec![sub(b'C', 0, b'G')]),
          (a2, vec![sub(b'C', 0, b'A'), sub(b'T', 2, b'G')]), // back-mutation at pos 0 & 2
          (a3, vec![]),                                       // zero-length terminal edge
        ],
      )?);
      edge_entries.extend(add_children(
        a2,
        &[
          (a2x, vec![sub(b'A', 0, b'T'), sub(b'C', 1, b'A')]),
          (a2y, vec![sub(b'G', 2, b'A')]),
        ],
      )?);
      edge_entries.extend(add_children(
        b,
        &[
          (b1, vec![sub(b'A', 5, b'G'), sub(b'C', 6, b'T')]),
          (b2, vec![sub(b'A', 5, b'T')]),
        ],
      )?);

      let max_edge = edge_entries.iter().map(|(e, _)| *e).max().unwrap_or(0);
      let mut subs = vec![vec![]; max_edge + 1];
      for (e, s) in edge_entries {
        subs[e] = s;
      }
      let samples = BTreeMap::from([(a1, 0), (a2x, 1), (a2y, 2), (a3, 3), (b1, 4), (b2, 5), (c, 6)]);
      Ok(Mat::from_parts(graph, root, make_seq("ACGTTACG"), subs, samples))
    };

    let mat_fwd = build_tree(false)?;
    let mat_rev = build_tree(true)?;

    let layouts = vec![
      make_layout(1, vec![0, 3, 6]),
      make_layout(2, vec![1, 4, 7]),
      make_layout(3, vec![2, 5]),
    ];
    let part_assign = ColumnAssignment::from_layouts(8, &layouts)?;
    let whole_assign = ColumnAssignment::whole(8);

    let stats_fwd = collect_mat_mutation_stats(&mat_fwd, &alphabet, &part_assign, None)?;
    let stats_rev = collect_mat_mutation_stats(&mat_rev, &alphabet, &part_assign, None)?;
    let (oracle_parts, oracle_hits) = oracle_counts(&mat_fwd, &alphabet, &part_assign);

    // Exact match against independent edge-by-edge oracle.
    assert_counts_close(&stats_fwd.partitions, &oracle_parts, 1e-12);
    assert_eq!(stats_fwd.site_hits, oracle_hits);

    // Bit-for-bit identical across sibling permutations.
    for (a, b) in izip!(&stats_fwd.partitions, &stats_rev.partitions) {
      assert_eq!(a.nij, b.nij);
      assert_eq!(a.Ti, b.Ti);
      assert_eq!(a.root_state, b.root_state);
    }
    assert_eq!(stats_fwd.site_hits, stats_rev.site_hits);

    // Sum across partitions equals whole-alignment counts.
    let stats_whole = collect_mat_mutation_stats(&mat_fwd, &alphabet, &whole_assign, None)?;
    let n_states = alphabet.n_canonical();
    let mut sum_nij = Array2::<f64>::zeros((n_states, n_states));
    let mut sum_ti = Array1::<f64>::zeros(n_states);
    let mut sum_root = Array1::<f64>::zeros(n_states);
    for p in &stats_fwd.partitions {
      sum_nij += &p.nij;
      sum_ti += &p.Ti;
      sum_root += &p.root_state;
    }
    assert_counts_close(
      &[MutationCounts {
        nij: sum_nij,
        Ti: sum_ti,
        root_state: sum_root,
      }],
      &stats_whole.partitions,
      1e-12,
    );

    // Directly feeds `infer_gtr_group`.
    let refs: Vec<&MutationCounts> = stats_fwd.partitions.iter().collect();
    let fitted = infer_gtr_group(&refs, GtrSharing::default(), &InferGtrOptions::default(), &NoopProgress)?;
    assert_eq!(fitted.len(), 3);
    Ok(())
  }

  #[test]
  fn agrees_with_fitch_gtr_inference_on_whole_alignment() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let seqs = [
      ("s0", make_seq("AACCGGTT")),
      ("s1", make_seq("AATCGGTT")),
      ("s2", make_seq("AATCGGTA")),
      ("s3", make_seq("GACCGGTT")),
      ("s4", make_seq("GACCAGTT")),
    ];
    let samples = Samples::encode(
      seqs.iter().map(|(n, s)| Ok(((*n).to_owned(), s))),
      &alphabet,
      &NoopCancel,
    )?;

    let mut graph = Graph::new();
    let root = graph.add_node();
    let left = graph.add_node();
    let right = graph.add_node();
    let l0 = graph.add_node();
    let l1 = graph.add_node();
    let l2 = graph.add_node();
    let l3 = graph.add_node();
    let l4 = graph.add_node();
    graph.add_edge(root, left)?;
    graph.add_edge(root, right)?;
    graph.add_edge(left, l0)?;
    graph.add_edge(left, l1)?;
    graph.add_edge(left, l2)?;
    graph.add_edge(right, l3)?;
    graph.add_edge(right, l4)?;
    graph.build()?;

    let leaf_map = BTreeMap::from([(l0, 0), (l1, 1), (l2, 2), (l3, 3), (l4, 4)]);
    let node_inputs: NodeMap<NodeSeqInput> = leaf_map
      .iter()
      .map(|(&node, &idx)| {
        (
          node,
          NodeSeqInput {
            name: seqs[idx].0.to_owned(),
            seq: None,
          },
        )
      })
      .collect();
    let fitch = fitch_partition(&samples, None, &graph, &node_inputs, &NoopCancel)?;

    // Build equivalent MAT from the exact Fitch reconstruction.
    let root_seq = fitch.nodes[&root].seq.sequence.clone();
    let max_edge = graph.get_edges().map(|e| e.key().as_usize() + 1).max().unwrap_or(0);
    let mut subs = vec![vec![]; max_edge];
    let mut branch_lengths = EdgeMap::new();
    let len_f = root_seq.len().to_f64_exact();
    for edge in graph.get_edges() {
      let edge_subs = fitch
        .edges
        .get(edge.key())
        .map_or_else(Vec::new, |e| e.fitch_subs().to_vec());
      branch_lengths.insert(edge.key(), edge_subs.len().to_f64_exact() / len_f);
      subs[edge.key().as_usize()] = edge_subs;
    }

    let fitch_counts = get_mutation_counts_fitch(&graph, &fitch, &branch_lengths)?;
    let mat = Mat::from_parts(graph, root, root_seq, subs, leaf_map);
    let mat_stats = collect_mat_mutation_stats(&mat, &alphabet, &ColumnAssignment::whole(8), None)?;

    assert_counts_close(&mat_stats.partitions, &[fitch_counts], 1e-12);
    Ok(())
  }

  #[test]
  fn unobserved_columns_do_not_inflate_root_state_or_exposures() -> Result<(), Report> {
    let alphabet = Alphabet::new(AlphabetName::Nuc)?;
    let mut graph = Graph::new();
    let root = graph.add_node();
    let c1 = graph.add_node();
    let c2 = graph.add_node();
    let e1 = graph.add_edge(root, c1)?;
    let e2 = graph.add_edge(root, c2)?;
    let mut subs = vec![vec![]; e1.as_usize().max(e2.as_usize()) + 1];
    subs[e1.as_usize()] = vec![sub(b'A', 0, b'C')];
    subs[e2.as_usize()] = vec![sub(b'A', 1, b'C')];
    let samples = BTreeMap::from([(c1, 0), (c2, 1)]);
    // Columns 2..10 are completely unobserved fallback 'A's.
    let mat = Mat::from_parts(graph, root, make_seq("AAAAAAAAAA"), subs, samples);
    let mut observed = vec![false; 10];
    observed[0] = true;
    observed[1] = true;

    let stats = collect_mat_mutation_stats(&mat, &alphabet, &ColumnAssignment::whole(10), Some(&observed))?;
    let counts = &stats.partitions[0];
    let idx_a = alphabet.index(AsciiChar::from_byte_unchecked(b'A'))?;
    let idx_c = alphabet.index(AsciiChar::from_byte_unchecked(b'C'))?;
    // Only the 2 observed sites contribute to root_state and Ti (branch len = 1/10 = 0.1 each).
    assert!((counts.root_state[idx_a] - 2.0).abs() < 1e-12);
    assert!((counts.Ti[idx_a] - 0.3).abs() < 1e-12, "Ti[A] = {}", counts.Ti[idx_a]);
    assert!((counts.Ti[idx_c] - 0.1).abs() < 1e-12, "Ti[C] = {}", counts.Ti[idx_c]);
    Ok(())
  }
}
