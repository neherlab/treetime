use crate::timetree::inference::result::TimeInference;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn capture_node_times(graph: &Graph, inference: &TimeInference) -> NodeTimeSnapshot {
  graph
    .get_nodes()
    .map(|node| {
      let key = node.key();
      let time = inference.posterior[&key].time.filter(|time| time.is_finite());
      (key, time)
    })
    .collect()
}

pub(crate) fn measure_node_time_change(previous: &NodeTimeSnapshot, current: &NodeTimeSnapshot) -> NodeTimeChange {
  let pairs = previous
    .iter()
    .filter_map(|(key, &prev)| Some((prev, *current.get(key)?)))
    .collect::<Vec<_>>();
  let changes: Vec<f64> = pairs
    .iter()
    .filter_map(|&(prev, curr)| Some((curr? - prev?).abs()))
    .collect();
  let date_presence_changes = pairs
    .iter()
    .filter(|(prev, curr)| prev.is_some() != curr.is_some())
    .count();

  if changes.is_empty() {
    return NodeTimeChange {
      date_presence_changes,
      ..NodeTimeChange::default()
    };
  }

  let max = changes.iter().copied().fold(f64::NEG_INFINITY, f64::max);
  let rms = (changes.iter().map(|change| change * change).sum::<f64>() / changes.len().to_f64_exact()).sqrt();
  NodeTimeChange {
    max: Some(max),
    rms: Some(rms),
    date_presence_changes,
  }
}

pub(crate) type NodeTimeSnapshot = NodeMap<Option<f64>>;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NodeTimeChange {
  pub(crate) max: Option<f64>,
  pub(crate) rms: Option<f64>,
  pub(crate) date_presence_changes: usize,
}
