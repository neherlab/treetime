use crate::substitution_model::{NUCLEOTIDES, SubstitutionModel};
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::Array1;
use rand::Rng;
use rand_distr::{Distribution, Exp1, Gamma, Uniform};
use std::iter::repeat_with;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AlignmentRecord, Seq};
use treetime_utils::{make_error, make_internal_error};

pub fn evolve_site(
  state: usize,
  duration: f64,
  model: &SubstitutionModel,
  rng: &mut impl Rng,
) -> Result<SiteEvolution, Report> {
  if state >= NUCLEOTIDES.len() {
    return make_error!(
      "State {state} is not one of the {} nucleotide states",
      NUCLEOTIDES.len()
    );
  }
  validate_duration(duration, "Duration")?;
  Ok(jump_process(state, duration, model, rng))
}

pub fn evolve_sequences(
  graph: &Graph,
  durations: &EdgeMap<f64>,
  model: &SubstitutionModel,
  length: usize,
  rng: &mut impl Rng,
) -> Result<SimulatedSequences, Report> {
  evolve_sequences_at_site_rates(graph, durations, model, &Array1::ones(length), rng)
}

pub fn gamma_site_rates(alpha: f64, length: usize, rng: &mut impl Rng) -> Result<Array1<f64>, Report> {
  if !(alpha.is_finite() && alpha > 0.0) {
    return make_error!("The shape of the site-rate distribution must be finite and positive, got {alpha}");
  }
  let gamma = Gamma::new(alpha, 1.0 / alpha)?;
  Ok(repeat_with(|| gamma.sample(rng)).take(length).collect())
}

pub fn evolve_sequences_at_site_rates(
  graph: &Graph,
  durations: &EdgeMap<f64>,
  model: &SubstitutionModel,
  site_rates: &Array1<f64>,
  rng: &mut impl Rng,
) -> Result<SimulatedSequences, Report> {
  let length = site_rates.len();
  if length == 0 {
    return make_error!("Sequence length must be positive, got 0");
  }
  validate_rates(site_rates, "Rate of site")?;
  let schedule = GraphSchedule::new(graph)?;
  schedule.require_tree()?;
  for edge in graph.get_edges() {
    let key = edge.key();
    let Some(&duration) = durations.get(key) else {
      return make_error!("Edge {key} has no duration");
    };
    validate_edge_duration(key, duration)?;
  }

  let mut states: NodeMap<Vec<usize>> = NodeMap::new();
  let mut substitutions = EdgeMap::new();
  for &node in schedule.preorder() {
    let node_states = match schedule.parents(node) {
      [] => repeat_with(|| model.sample_state(rng)).take(length).collect_vec(),
      [(parent, edge)] => {
        let duration = durations[edge];
        let evolutions = izip!(&states[parent], site_rates)
          .map(|(&state, &rate)| jump_process(state, duration * rate, model, rng))
          .collect_vec();
        substitutions.insert(*edge, evolutions.iter().map(|evolution| evolution.jumps).sum());
        evolutions.iter().map(|evolution| evolution.state).collect_vec()
      },
      parents => {
        return make_internal_error!("Node {node} has {} parents in a tree", parents.len());
      },
    };
    states.insert(node, node_states);
  }

  let sequences = states
    .into_iter()
    .map(|(node, node_states)| (node, node_states.into_iter().map(|state| NUCLEOTIDES[state]).collect()))
    .collect();
  Ok(SimulatedSequences {
    sequences,
    substitutions,
  })
}

pub fn draw_site_rates(category_rates: &Array1<f64>, length: usize, rng: &mut impl Rng) -> Result<Array1<f64>, Report> {
  if category_rates.is_empty() {
    return make_error!("Site rates need at least one rate category, got none");
  }
  validate_rates(category_rates, "Rate of category")?;
  let category = Uniform::new(0, category_rates.len())?;
  Ok(
    category
      .sample_iter(rng)
      .take(length)
      .map(|k| category_rates[k])
      .collect(),
  )
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SimulatedSequences {
  pub sequences: NodeMap<Seq>,
  pub substitutions: EdgeMap<usize>,
}

impl SimulatedSequences {
  pub fn leaf_records(&self, graph: &Graph, names: &NodeNames) -> Vec<AlignmentRecord> {
    leaf_records(graph, names, &self.sequences)
  }
}

pub fn leaf_records(graph: &Graph, names: &NodeNames, sequences: &NodeMap<Seq>) -> Vec<AlignmentRecord> {
  graph
    .get_leaves()
    .map(|leaf| AlignmentRecord {
      name: names[leaf.key()].to_owned(),
      seq: sequences[&leaf.key()].clone(),
    })
    .collect()
}

pub(crate) fn validate_edge_duration(edge: GraphEdgeKey, duration: f64) -> Result<(), Report> {
  validate_duration(duration, &format!("Duration of edge {edge}"))
}

fn validate_duration(duration: f64, what: &str) -> Result<(), Report> {
  if !(duration.is_finite() && duration >= 0.0) {
    return make_error!("{what} must be finite and non-negative, got {duration}");
  }
  Ok(())
}

fn validate_rates(rates: &Array1<f64>, what: &str) -> Result<(), Report> {
  match rates.iter().position(|&rate| !(rate.is_finite() && rate >= 0.0)) {
    Some(index) => make_error!("{what} {index} must be finite and non-negative, got {}", rates[index]),
    None => Ok(()),
  }
}

fn jump_process(state: usize, duration: f64, model: &SubstitutionModel, rng: &mut impl Rng) -> SiteEvolution {
  let mut state = state;
  let mut jumps = 0;
  let mut elapsed = 0.0;
  while let Some(jump) = model.jump(state) {
    let exp1: f64 = Exp1.sample(rng);
    elapsed += exp1 / jump.exit_rate;
    if elapsed > duration {
      break;
    }
    state = jump.targets.sample(rng);
    jumps += 1;
  }
  SiteEvolution { state, jumps }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SiteEvolution {
  pub state: usize,
  pub jumps: usize,
}
