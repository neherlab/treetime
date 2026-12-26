use crate::partition::marginal::sample::SampleMode;
use eyre::Report;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq};

pub(crate) fn inherit_calls(seq: &mut Seq, parent: Option<&Seq>, ranges: &[(usize, usize)], unknown: AsciiChar) {
  for &(start, end) in ranges {
    if let Some(source) = parent {
      seq[start..end].copy_from_slice(&source[start..end]);
    } else {
      seq[start..end].fill(unknown);
    }
  }
}

pub(crate) fn sample_internal_sequences(
  graph: &Graph,
  inheritance: &Inheritance,
  sample_mode: SampleMode,
  mut sample: impl FnMut(GraphNodeKey, Option<&Seq>) -> Result<Seq, Report>,
) -> Result<NodeMap<Seq>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let mut sampled = NodeMap::new();
  for &key in schedule.preorder() {
    let parent = inheritance.parent(&schedule, key);
    if inheritance.children(&schedule, key).next().is_some() && sample_mode.samples_node(parent.is_none()) {
      let source = parent.and_then(|(_, p, _)| sampled.get(p));
      let seq = sample(key, source)?;
      sampled.insert(key, seq);
    }
  }
  Ok(sampled)
}
