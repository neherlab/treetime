use crate::alphabet::alphabet::Alphabet;
use crate::error::OperationError;
use crate::partition::assembly::AlignmentLayout;
use crate::partition::history::{EdgeEdits, History, Observations};
use crate::partition::marginal::reconstruction::ReconstructionRef;
use crate::partition::result::TipObservations;
use crate::seq::indel::InDel;
use crate::seq::mutation::{EdgeCalls, Mutation, MutationTrack, SequenceMutations, Sub, emit_node};
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use eyre::Report;
use itertools::Itertools;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::borrow::Cow;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

struct Reporting<'a> {
  history: History<'a>,
  impute: bool,
  report_unknown: bool,
  track: MutationTrack,
}

impl History<'_> {
  pub(crate) fn stream(
    self,
    graph: &Graph,
    impute: bool,
    track: SeqTrack<'_>,
    include_leaves: bool,
    report_unknown: bool,
    sink: Option<SeqStream<'_>>,
  ) -> Result<SequenceMutations, OperationError> {
    let schedule = GraphSchedule::new(graph).map_err(OperationError::classify)?;
    let inheritance = self.inheritance();
    inheritance
      .require_one_parent(&schedule)
      .map_err(OperationError::classify)?;
    if let Some(sink) = sink {
      let result = stream_preorder(
        graph,
        &schedule,
        &[(self, impute)],
        None,
        track,
        (include_leaves, report_unknown),
        sink,
      )?;
      return result
        .into_iter()
        .next()
        .ok_or_else(|| OperationError::classify(make_internal_report!("History produced no output")));
    }
    let first = inheritance
      .roots(&schedule)
      .next()
      .ok_or_else(|| OperationError::classify(make_internal_report!("History has no root")))?;
    let mut root_sequences: NodeMap<Seq> = inheritance
      .roots(&schedule)
      .map(|root| (root, self.output_root(&schedule, root, impute)))
      .collect();
    let reporting = Reporting {
      history: self,
      impute,
      report_unknown,
      track: track.mutation_track(),
    };

    let edge_mutations = schedule
      .preorder()
      .par_iter()
      .filter_map(|&key| {
        inheritance
          .parent(&schedule, key)
          .map(|(_, parent, edge)| (key, parent, edge))
      })
      .map(|(child, parent, key)| {
        let edge = self.edge(key)?;
        let leaf = inheritance.children(&schedule, child).next().is_none();
        let mut path = None;
        let calls = reporting.calls(child, leaf, &edge, |start, end| {
          let path = match &path {
            Some(path) => path,
            None => path.insert(self.path(&schedule, parent)?),
          };
          Ok(path.window(&root_sequences[&path.root], start, end))
        })?;
        Ok((key, calls))
      })
      .collect::<Result<EdgeMap<_>, Report>>()
      .map_err(OperationError::classify)?;
    let root_sequence = root_sequences
      .remove(first)
      .ok_or_else(|| OperationError::classify(make_internal_report!("History lost the sequence of root {first}")))?;
    Ok(SequenceMutations {
      root_sequence,
      edge_mutations,
    })
  }

  fn output_root(self, schedule: &GraphSchedule<'_>, root: GraphNodeKey, impute: bool) -> Seq {
    let mut sequence = self.root(root);
    if self.inheritance().children(schedule, root).next().is_none() {
      self.finish_leaf(root, root, &mut sequence, impute);
    }
    sequence
  }
}

pub(crate) fn stream_preorder(
  graph: &Graph,
  schedule: &GraphSchedule<'_>,
  histories: &[(History<'_>, bool)],
  layout: Option<&AlignmentLayout>,
  track: SeqTrack<'_>,
  (include_leaves, report_unknown): (bool, bool),
  mut sink: SeqStream<'_>,
) -> Result<Vec<SequenceMutations>, OperationError> {
  let inheritance = histories[0].0.inheritance();
  let root = inheritance
    .roots(schedule)
    .next()
    .ok_or_else(|| OperationError::classify(make_internal_report!("History has no root")))?;
  let reporting = histories
    .iter()
    .map(|&(history, impute)| Reporting {
      history,
      impute,
      report_unknown,
      track: track.mutation_track(),
    })
    .collect_vec();
  let mut results = reporting
    .iter()
    .map(|r| SequenceMutations {
      root_sequence: r.history.output_root(schedule, root, r.impute),
      edge_mutations: EdgeMap::new(),
    })
    .collect_vec();
  let need_tips = include_leaves || sink.needs_unemitted(track);
  let mut pending = NodeMap::<(Vec<Seq>, usize, GraphNodeKey)>::new();
  for &key in schedule.preorder() {
    if !inheritance.holds(schedule, key) {
      continue;
    }
    let count = inheritance.children(schedule, key).count();
    let leaf = count == 0;
    let (sequences, tree) = if let Some((_, parent, id)) = inheritance.parent(schedule, key) {
      let (sources, left, tree) = pending.get_mut(parent).ok_or_else(|| {
        OperationError::classify(make_internal_report!(
          "Missing parent {parent} while emitting node {key}"
        ))
      })?;
      *left -= 1;
      let last = *left == 0;
      let tree = *tree;
      let mut next = Vec::with_capacity(sources.len());
      for ((source, r), result) in sources.iter_mut().zip(&reporting).zip(&mut results) {
        let edit = r.history.edge(id).map_err(OperationError::classify)?;
        let calls = r
          .calls(key, leaf, &edit, |start, end| Ok(Cow::Borrowed(&source[start..end])))
          .map_err(OperationError::classify)?;
        result.edge_mutations.insert(id, calls);
        if leaf && !need_tips {
          continue;
        }
        let mut seq = if last { std::mem::take(source) } else { source.clone() };
        #[cfg(test)]
        super::DESCENDANT_SEQUENCES.set(super::DESCENDANT_SEQUENCES.get() + 1);
        edit.apply(&mut seq);
        if leaf {
          r.history.finish_leaf(tree, key, &mut seq, r.impute);
        }
        next.push(seq);
      }
      if last {
        pending.remove(parent);
      }
      (next, tree)
    } else if key == root {
      (results.iter().map(|m| m.root_sequence.clone()).collect_vec(), key)
    } else {
      let sequences = reporting
        .iter()
        .map(|r| r.history.output_root(schedule, key, r.impute))
        .collect_vec();
      (sequences, key)
    };
    if !leaf || need_tips {
      let assembled;
      let seq = if let Some(layout) = layout {
        assembled = layout.assemble_sequence(&sequences).map_err(OperationError::classify)?;
        &assembled
      } else {
        &sequences[0]
      };
      emit_node(
        &mut sink,
        key,
        track,
        seq,
        include_leaves || !leaf,
        &mut |key, threshold| {
          let mut reports = reporting.iter().map(|r| match r.history {
            History::Fitch(_) => Ok(AmbiguousSites::new()),
            History::Marginal(part) => ReconstructionRef::Sparse(part).node_ambiguity(graph, r.impute, key, threshold),
          });
          match layout {
            Some(layout) => layout.assemble_ambiguity(&reports.try_collect::<_, Vec<_>, _>()?),
            None => reports.next().unwrap_or_else(|| Ok(AmbiguousSites::new())),
          }
        },
      )?;
    }
    if !leaf {
      pending.insert(key, (sequences, count, tree));
    }
  }
  Ok(results)
}

impl Reporting<'_> {
  fn calls<'s>(
    &self,
    child: GraphNodeKey,
    leaf: bool,
    edge: &EdgeEdits<'_>,
    parent: impl FnMut(usize, usize) -> Result<Cow<'s, [AsciiChar]>, Report>,
  ) -> Result<Vec<Mutation>, Report> {
    let alphabet = self.history.alphabet();
    let mut calls = EdgeCalls::new(&self.track, leaf.then(|| alphabet.unknown()));
    if leaf && !self.impute {
      let observations = self.history.observations(child);
      observations.report(&mut calls, edge, self.report_unknown, parent)?;
      calls.finish(&observations.observed_insertions(edge.indels, alphabet))
    } else {
      for sub in edge.subs {
        calls.push(sub.clone());
      }
      calls.finish(edge.indels)
    }
  }
}

impl Observations<'_> {
  fn observed_insertions<'i>(&self, indels: &'i [InDel], alphabet: &Alphabet) -> Cow<'i, [InDel]> {
    let observed =
      |indel: &InDel| !indel.is_deletion() && self.fitch.variable.range(indel.range.0..indel.range.1).next().is_some();
    if !indels.iter().any(observed) {
      return Cow::Borrowed(indels);
    }
    Cow::Owned(
      indels
        .iter()
        .map(|indel| {
          let mut indel = indel.clone();
          if observed(&indel) {
            let (start, end) = indel.range;
            for (&pos, &set) in self.fitch.variable.range(start..end) {
              indel.seq[pos - start] = alphabet.set_to_char(set);
            }
          }
          indel
        })
        .collect(),
    )
  }

  fn report<'s>(
    &self,
    calls: &mut EdgeCalls<'_>,
    edge: &EdgeEdits<'_>,
    report_unknown: bool,
    mut parent: impl FnMut(usize, usize) -> Result<Cow<'s, [AsciiChar]>, Report>,
  ) -> Result<(), Report> {
    let alphabet = edge.alphabet;
    let unknown = self
      .unknown
      .iter()
      .filter(|_| report_unknown)
      .map(|&(start, end)| (start, end, None));
    let ambiguous = self
      .fitch
      .ambiguous_calls(alphabet)
      .map(|(pos, symbol)| (pos, pos + 1, Some(symbol)));
    let mut subs = edge.subs.iter().peekable();
    for (start, end, symbol) in ambiguous.merge_by(unknown, |a, b| a.0 < b.0) {
      while let Some(sub) = subs.next_if(|s| s.pos() < start) {
        calls.push(sub.clone());
      }
      while subs.next_if(|s| s.pos() < end).is_some() {}
      let letters = parent(start, end)?;
      if let Some(to) = symbol {
        let from = letters[0];
        if from != to && !alphabet.is_gap(from) && !range_contains(self.gaps, start) {
          calls.push(Sub::new(from, start, to)?);
        }
      } else {
        let mut pos = start;
        let first = self.gaps.partition_point(|&(_, stop)| stop <= start);
        for &(lo, hi) in self.gaps[first..].iter().take_while(|&&(lo, _)| lo < end) {
          if pos < lo {
            calls.push_unknown(pos, &letters[pos - start..lo - start], alphabet);
          }
          pos = hi;
        }
        if pos < end {
          calls.push_unknown(pos, &letters[pos - start..], alphabet);
        }
      }
    }
    for sub in subs {
      calls.push(sub.clone());
    }
    Ok(())
  }
}

pub(crate) fn tip_observations(
  graph: &Graph,
  layout: &AlignmentLayout,
  histories: &[(History<'_>, bool)],
) -> Result<NodeMap<TipObservations>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let inheritance = histories[0].0.inheritance();
  let mut tips = NodeMap::new();
  for &key in schedule.preorder() {
    if !inheritance.holds(&schedule, key) || inheritance.children(&schedule, key).next().is_some() {
      continue;
    }
    let observations = histories.iter().map(|(h, _)| h.observations(key)).collect_vec();
    if observations
      .iter()
      .all(|o| o.unknown.is_empty() && o.gaps.is_empty() && o.fitch.variable.is_empty())
    {
      continue;
    }
    let mut tip = TipObservations {
      unknown: layout.assemble_ranges(&observations.iter().map(|o| o.unknown).collect_vec())?,
      gaps: layout.assemble_ranges(&observations.iter().map(|o| o.gaps).collect_vec())?,
      ..TipObservations::default()
    };
    for (i, (obs, &(history, impute))) in observations.iter().zip(histories).enumerate() {
      for (pos, symbol) in obs.fitch.ambiguous_calls(history.alphabet()) {
        tip.ambiguous.insert(layout.column(i, pos)?, symbol);
      }
      if !impute
        && !obs.fitch.variable.is_empty()
        && let Some((_, id)) = inheritance.sole_parent(&schedule, key)?
      {
        for sub in history.edge(id)?.subs {
          if obs.fitch.variable.contains_key(&sub.pos()) {
            tip
              .masked_substitutions
              .push(Sub::new(sub.reff(), layout.column(i, sub.pos())?, sub.qry())?);
          }
        }
      }
    }
    tip.masked_substitutions.sort_by_key(Sub::pos);
    tips.insert(key, tip);
  }
  Ok(tips)
}
