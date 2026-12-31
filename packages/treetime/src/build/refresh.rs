use crate::alphabet::alphabet::Alphabet;
use crate::build::mat::Mat;
use crate::build::monitor::Phase;
use crate::build::query::Query;
use crate::make_internal_report;
use crate::partition::fitch::passes::create_fitch_partition;
use crate::seq::alignment::NodeSeqInput;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use std::collections::BTreeMap;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::Seq;

pub(crate) fn fitch_refresh(
  mat: Mat,
  queries: &[Query],
  frame: &Seq,
  alphabet: &Alphabet,
  phase: &Phase<'_>,
) -> Result<Mat, Report> {
  let root = mat.root();
  let (mut graph, _, samples) = mat.into_parts();
  graph.build()?;
  let columns = samples
    .values()
    .flat_map(|&sample| queries[sample].entries().iter().map(|&(pos, _)| pos))
    .sorted_unstable()
    .dedup()
    .collect_vec();
  if columns.is_empty() {
    return Ok(Mat::from_parts(graph, root, frame.clone(), vec![], samples));
  }
  let frame_columns: Seq = columns.iter().map(|&pos| frame[pos]).collect();
  let unknown = alphabet.unknown();
  let inputs = samples
    .iter()
    .map(|(&leaf, &sample)| {
      phase.cancel().check()?;
      let query = &queries[sample];
      let mut seq = frame_columns.clone();
      let seq_slice = seq.as_mut_slice();
      // Patch missing ranges onto the reference column slice in O(missing + affected columns).
      let mut col_idx = 0_usize;
      for &(start, end) in query.missing() {
        if col_idx >= columns.len() {
          break;
        }
        if columns[col_idx] < start {
          col_idx += columns[col_idx..].partition_point(|&pos| pos < start);
        }
        while col_idx < columns.len() && columns[col_idx] < end {
          seq_slice[col_idx] = unknown;
          col_idx += 1;
        }
      }
      // Patch differing sites (takes precedence over missing, matching `Query::states`).
      let mut col_idx = 0_usize;
      for &(pos, states) in query.entries() {
        if col_idx >= columns.len() {
          break;
        }
        if columns[col_idx] < pos {
          col_idx += columns[col_idx..].partition_point(|&c| c < pos);
        }
        if col_idx < columns.len() && columns[col_idx] == pos {
          seq_slice[col_idx] = alphabet.ambiguity_char(states);
          col_idx += 1;
        }
      }
      Ok((
        leaf,
        NodeSeqInput {
          name: sample.to_string(),
          seq: Some(seq),
        },
      ))
    })
    .collect::<Result<NodeMap<_>, Report>>()?;
  let fitch = create_fitch_partition(&graph, alphabet.clone(), inputs, phase.cancel())?;
  let schedule = GraphSchedule::new(&graph)?;
  let mut subs = vec![
    vec![];
    graph
      .get_edges()
      .map(|edge| edge.key().as_usize() + 1)
      .max()
      .unwrap_or(0)
  ];
  let mut pending: BTreeMap<GraphNodeKey, (Seq, usize)> = BTreeMap::new();
  let mut reference = frame.clone();
  let preorder = schedule.preorder();
  for (done, &node) in preorder.iter().enumerate() {
    phase.step(done, preorder.len())?;
    let fitch_seq = &fitch
      .nodes
      .get(node)
      .ok_or_else(|| make_internal_report!("Fitch reconstruction has no node {node}"))?
      .seq
      .sequence;
    let parent = schedule.parents(node).first().copied();
    let parent_seq = match parent {
      Some((parent, _)) => &pending[&parent].0,
      None => &frame_columns,
    };
    let seq: Seq = izip!(fitch_seq.as_slice(), parent_seq.as_slice())
      .map(|(&state, &inherited)| if alphabet.is_canonical(state) { state } else { inherited })
      .collect();
    if let Some((parent, edge)) = parent {
      subs[edge.as_usize()] = izip!(parent_seq.as_slice(), seq.as_slice())
        .enumerate()
        .filter(|(_, (from, to))| from != to)
        .map(|(column, (&from, &to))| Sub::new(from, columns[column], to))
        .collect::<Result<Vec<_>, Report>>()?;
      let remaining = &mut pending
        .get_mut(&parent)
        .ok_or_else(|| make_internal_report!("Parent {parent} is not pending"))?
        .1;
      *remaining -= 1;
      if *remaining == 0 {
        pending.remove(&parent);
      }
    } else {
      for (&pos, &state) in izip!(&columns, seq.as_slice()) {
        reference[pos] = state;
      }
    }
    let n_children = schedule.children(node).len();
    if n_children > 0 {
      pending.insert(node, (seq, n_children));
    }
  }
  Ok(Mat::from_parts(graph, root, reference, subs, samples))
}
