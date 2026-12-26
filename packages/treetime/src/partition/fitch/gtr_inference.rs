use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::{InferGtrOptions, InferGtrResult, MutationCounts, infer_gtr_from_counts};
use crate::partition::fitch::partition::PartitionFitch;
use crate::progress::LogSink;
use eyre::Report;
use ndarray::{Array1, Array2};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::AsciiTable;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn infer_gtr_fitch(
  partition: &PartitionFitch,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  log: &dyn LogSink,
) -> Result<GTR, Report> {
  let counts = get_mutation_counts_fitch(graph, partition, branch_lengths)?;
  gtr_from_inference(
    partition,
    infer_gtr_from_counts(&counts, &InferGtrOptions::default(), log)?,
  )
}

pub(crate) fn gtr_from_inference(partition: &PartitionFitch, result: InferGtrResult) -> Result<GTR, Report> {
  let InferGtrResult { W, pi, mu } = result;
  let n_states = partition.alphabet.n_canonical();
  GTR::builder().n_states(n_states).mu(mu).W(W).pi(pi).build()
}

pub(crate) fn get_mutation_counts_fitch(
  graph: &Graph,
  partition: &PartitionFitch,
  branch_lengths: &EdgeMap<f64>,
) -> Result<MutationCounts, Report> {
  let alphabet = &partition.alphabet;

  let schedule = GraphSchedule::new(graph)?;
  let mut root_state = Array1::<f64>::zeros(alphabet.n_canonical());
  for root_key in partition.inheritance.roots(&schedule) {
    let root_composition = &partition.nodes[&root_key].seq.obs.composition;
    for (count, nuc) in root_state.iter_mut().zip(alphabet.canonical()) {
      *count += root_composition.get(nuc).unwrap_or(0).to_f64_exact();
    }
  }

  let N = alphabet.n_canonical();
  let mut nij = Array2::zeros((N, N));
  let mut Ti = Array1::zeros(N);

  for edge in graph.get_edges() {
    let target_key = edge.target();
    let edge_key = edge.key();
    if !partition.inheritance.carries(edge_key) {
      continue;
    }
    let branch_length = branch_lengths[&edge_key];

    let node_composition = &partition.nodes[&target_key].seq.obs.composition;
    let obs = partition.edges.get(edge_key);
    let mut inserted = AsciiTable::<usize>::default();
    for indel in obs
      .into_iter()
      .flat_map(|edge| &edge.indels)
      .filter(|indel| !indel.is_deletion())
    {
      for &state in &indel.seq {
        inserted[state] += 1;
      }
    }
    for (i, nuc) in alphabet.canonical().enumerate() {
      root_state[i] += inserted[nuc].to_f64_exact();
      let inherited = node_composition
        .get(nuc)
        .unwrap_or(0)
        .checked_sub(inserted[nuc])
        .ok_or_else(|| {
          treetime_utils::make_internal_report!("Inserted {nuc} count exceeds child composition on edge {edge_key}")
        })?;
      Ti[i] += branch_length * inherited.to_f64_exact();
    }

    for m in obs.into_iter().flat_map(|edge| edge.fitch_subs()) {
      m.check_canonical(alphabet)?;
      let i = alphabet.index(m.qry())?;
      let j = alphabet.index(m.reff())?;
      nij[[i, j]] += 1.0;
      Ti[i] -= 0.5 * branch_length;
      Ti[j] += 0.5 * branch_length;
    }
  }

  Ok(MutationCounts { nij, Ti, root_state })
}
