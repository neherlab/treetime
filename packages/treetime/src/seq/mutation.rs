use crate::alphabet::alphabet::Alphabet;
use crate::error::OperationError;
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::seq::indel::{InDel, InDelKind};
use crate::seq::sink::{AmbiguousSites, SeqStream, SeqTrack};
use crate::{make_error, make_internal_error, make_internal_report};
use derive_more::Display;
use eyre::{Report, WrapErr};
use getset::CopyGetters;
use itertools::Itertools;
use regex::regex;
use std::cmp::Ordering;
use std::str::FromStr;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::AsciiChar;
use treetime_primitives::Seq;
use treetime_utils::error::{report_to_string, to_eyre_error};

#[expect(
  clippy::too_many_arguments,
  reason = "dense and sparse reconstructions supply node sequences, ambiguous sites, and edge indels as closures over their own state, next to the output switches and the optional sink"
)]
pub(crate) fn stream_sequence_mutations(
  graph: &Graph,
  inheritance: &Inheritance,
  alphabet: &Alphabet,
  seq_track: SeqTrack<'_>,
  include_leaves: bool,
  report_unknown: bool,
  mut node_sequence: impl FnMut(GraphNodeKey) -> Result<Seq, Report>,
  mut node_ambiguity: impl FnMut(GraphNodeKey, AmbiguityThreshold) -> Result<AmbiguousSites, Report>,
  edge_indels: impl Fn(GraphEdgeKey) -> Vec<InDel>,
  mut sink: Option<SeqStream<'_>>,
) -> Result<SequenceMutations, OperationError> {
  let schedule = GraphSchedule::new(graph).map_err(OperationError::classify)?;
  inheritance
    .require_one_parent(&schedule)
    .map_err(OperationError::classify)?;
  let track = seq_track.mutation_track();
  let mut pending_parents: NodeMap<(Seq, usize)> = NodeMap::new();
  let mut root_sequence = None;
  let mut edge_mutations = EdgeMap::new();
  for &key in schedule.preorder() {
    if !inheritance.holds(&schedule, key) {
      continue;
    }
    let seq = node_sequence(key).map_err(OperationError::classify)?;
    let child_count = inheritance.children(&schedule, key).count();
    if let Some(sink) = sink.as_mut() {
      emit_node(
        sink,
        key,
        seq_track,
        &seq,
        include_leaves || child_count > 0,
        &mut node_ambiguity,
      )?;
    }
    match inheritance.parent(&schedule, key) {
      None => {
        if root_sequence.is_none() {
          root_sequence = Some(seq.clone());
        }
      },
      Some((_, parent_key, edge_key)) => {
        let (parent_seq, pending_children) = pending_parents.get_mut(parent_key).ok_or_else(|| {
          OperationError::InferenceFailed(make_internal_report!(
            "Parent {parent_key} of node {key} was not visited first"
          ))
        })?;
        let skip_unknown = !report_unknown && child_count == 0;
        let subs = sequence_subs(parent_seq, &seq, alphabet, skip_unknown).map_err(OperationError::classify)?;
        let mut indels = edge_indels(edge_key);
        for indel in &mut indels {
          let source = if indel.is_deletion() { &*parent_seq } else { &seq };
          let (start, end) = indel.range;
          indel.seq.as_mut_slice().copy_from_slice(&source[start..end]);
        }
        *pending_children -= 1;
        if *pending_children == 0 {
          pending_parents.remove(parent_key);
        }
        let mutations = reported_mutations(subs, &indels, &track, (child_count == 0).then(|| alphabet.unknown()))
          .map_err(OperationError::classify)?;
        edge_mutations.insert(edge_key, mutations);
      },
    }
    if child_count > 0 {
      pending_parents.insert(key, (seq, child_count));
    }
  }
  let root_sequence = root_sequence
    .ok_or_else(|| OperationError::InferenceFailed(make_internal_report!("Graph traversal visited no root")))?;
  Ok(SequenceMutations {
    root_sequence,
    edge_mutations,
  })
}

#[derive(Clone, Debug)]
pub(crate) struct SequenceMutations {
  pub(crate) root_sequence: Seq,
  pub(crate) edge_mutations: EdgeMap<Vec<Mutation>>,
}

pub(crate) fn emit_sequences(
  graph: &Graph,
  inheritance: &Inheritance,
  seq_track: SeqTrack<'_>,
  include_leaves: bool,
  mut node_sequence: impl FnMut(GraphNodeKey) -> Result<Seq, Report>,
  mut node_ambiguity: impl FnMut(GraphNodeKey, AmbiguityThreshold) -> Result<AmbiguousSites, Report>,
  mut sink: SeqStream<'_>,
) -> Result<(), OperationError> {
  let schedule = GraphSchedule::new(graph).map_err(OperationError::classify)?;
  for &key in schedule.preorder() {
    if !inheritance.holds(&schedule, key) {
      continue;
    }
    let seq = node_sequence(key).map_err(OperationError::classify)?;
    let emitted = include_leaves || inheritance.children(&schedule, key).next().is_some();
    emit_node(&mut sink, key, seq_track, &seq, emitted, &mut node_ambiguity)?;
  }
  Ok(())
}

pub(crate) fn emit_node(
  sink: &mut SeqStream<'_>,
  key: GraphNodeKey,
  seq_track: SeqTrack<'_>,
  seq: &Seq,
  emitted: bool,
  node_ambiguity: &mut impl FnMut(GraphNodeKey, AmbiguityThreshold) -> Result<AmbiguousSites, Report>,
) -> Result<(), OperationError> {
  let ambiguous_sites = match sink.ambiguity() {
    Some(threshold) if emitted || sink.needs_unemitted(seq_track) => {
      node_ambiguity(key, threshold).map_err(OperationError::classify)?
    },
    _ => AmbiguousSites::new(),
  };
  sink
    .emit(key, seq_track, seq, &ambiguous_sites, emitted)
    .map_err(OperationError::SinkFailed)
}

pub(crate) fn sequence_subs(
  parent: &Seq,
  child: &Seq,
  alphabet: &Alphabet,
  skip_unknown: bool,
) -> Result<Vec<Sub>, Report> {
  if parent.len() != child.len() {
    return make_internal_error!(
      "Parent sequence has length {}, but child sequence has length {}",
      parent.len(),
      child.len()
    );
  }
  state_subs(
    parent
      .iter()
      .zip(child.iter())
      .enumerate()
      .map(|(pos, (&reff, &qry))| (pos, reff, qry)),
    alphabet,
    skip_unknown,
  )
}

pub(crate) fn state_subs(
  states: impl Iterator<Item = (usize, AsciiChar, AsciiChar)>,
  alphabet: &Alphabet,
  skip_unknown: bool,
) -> Result<Vec<Sub>, Report> {
  states
    .filter(|&(_, reff, qry)| {
      reff != qry && !alphabet.is_gap(reff) && !alphabet.is_gap(qry) && (!skip_unknown || qry != alphabet.unknown())
    })
    .map(|(pos, reff, qry)| Sub::new(reff, pos, qry))
    .collect()
}

pub fn edge_state_change_counts(
  edge_mutations: &EdgeMap<Vec<Mutation>>,
  alphabet: &Alphabet,
) -> Result<EdgeMap<usize>, Report> {
  edge_mutations
    .iter()
    .map(|(edge_key, mutations)| {
      let changes = mutations
        .iter()
        .map(|mutation| match &mutation.event {
          MutationEvent::Substitution(substitution) => substitution.changes_state(alphabet),
          MutationEvent::UnknownRun(_) | MutationEvent::Insertion(_) | MutationEvent::Deletion(_) => Ok(false),
        })
        .process_results(|changes| changes.filter(|&changed| changed).count())?;
      Ok((edge_key, changes))
    })
    .collect()
}

pub(crate) fn combine_edge_mutations(
  subs: Vec<Sub>,
  indels: &[InDel],
  track: &MutationTrack,
) -> Result<Vec<Mutation>, Report> {
  reported_mutations(subs, indels, track, None)
}

pub(crate) fn reported_mutations(
  subs: Vec<Sub>,
  indels: &[InDel],
  track: &MutationTrack,
  leaf_unknown: Option<AsciiChar>,
) -> Result<Vec<Mutation>, Report> {
  let mut output = EdgeCalls::new(track, leaf_unknown);
  for sub in subs {
    output.push(sub);
  }
  output.finish(indels)
}

pub(crate) struct EdgeCalls<'a> {
  track: &'a MutationTrack,
  leaf_unknown: Option<AsciiChar>,
  calls: Vec<Mutation>,
}

impl<'a> EdgeCalls<'a> {
  pub(crate) fn new(track: &'a MutationTrack, leaf_unknown: Option<AsciiChar>) -> Self {
    Self {
      track,
      leaf_unknown,
      calls: Vec::new(),
    }
  }

  pub(crate) fn push(&mut self, sub: Sub) {
    if self.leaf_unknown == Some(sub.qry)
      && let Some(last) = self.calls.last_mut()
    {
      match &mut last.event {
        MutationEvent::UnknownRun(run) if run.start.checked_add(run.parents.len()) == Some(sub.pos) => {
          run.parents.push(sub.reff);
          return;
        },
        MutationEvent::Substitution(prev) if prev.qry == sub.qry && prev.pos.checked_add(1) == Some(sub.pos) => {
          last.event = MutationEvent::UnknownRun(UnknownRun {
            start: prev.pos,
            parents: [prev.reff, sub.reff].into_iter().collect(),
            unknown: sub.qry,
          });
          return;
        },
        MutationEvent::UnknownRun(_)
        | MutationEvent::Substitution(_)
        | MutationEvent::Insertion(_)
        | MutationEvent::Deletion(_) => {},
      }
    }
    self.calls.push(Mutation::substitution(self.track.clone(), sub));
  }

  pub(crate) fn push_unknown(&mut self, mut start: usize, parents: &[AsciiChar], alphabet: &Alphabet) {
    let unknown = alphabet.unknown();
    let report = |c: AsciiChar| c != unknown && !alphabet.is_gap(c);
    for span in parents.chunk_by(|&a, &b| report(a) == report(b)) {
      if report(span[0]) {
        if let &[reff] = span {
          self.push(Sub {
            pos: start,
            reff,
            qry: unknown,
          });
        } else {
          self.calls.push(Mutation {
            track: self.track.clone(),
            event: MutationEvent::UnknownRun(UnknownRun {
              start,
              parents: Seq::from(span),
              unknown,
            }),
          });
        }
      }
      start += span.len();
    }
  }

  pub(crate) fn finish(mut self, indels: &[InDel]) -> Result<Vec<Mutation>, Report> {
    for indel in indels {
      self.calls.push(Mutation::indel(self.track.clone(), indel)?);
    }
    Ok(self.calls)
  }
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub struct Mutation {
  pub track: MutationTrack,
  pub event: MutationEvent,
}

impl Mutation {
  pub fn substitution(track: MutationTrack, substitution: Sub) -> Self {
    Self {
      track,
      event: MutationEvent::Substitution(substitution),
    }
  }

  pub fn indel(track: MutationTrack, indel: &InDel) -> Result<Self, Report> {
    let segment = AlignedMutation::new(indel.range, indel.seq.clone())?;
    let event = match indel.kind {
      InDelKind::Insertion => MutationEvent::Insertion(segment),
      InDelKind::Deletion => MutationEvent::Deletion(segment),
    };
    Ok(Self { track, event })
  }
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub enum MutationTrack {
  Nucleotide,
  AminoAcid(String),
}

pub fn mutation_strings<'a>(
  events: impl IntoIterator<Item = &'a MutationEvent>,
  positions: PositionBase,
) -> Result<Vec<String>, Report> {
  site_mutations(events)
    .iter()
    .map(|site| site.label(positions))
    .collect()
}

pub fn site_mutations<'a>(events: impl IntoIterator<Item = &'a MutationEvent>) -> Vec<SiteMutation> {
  events
    .into_iter()
    .flat_map(MutationEvent::sites)
    .sorted_by_key(SiteMutation::pos)
    .collect()
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub enum MutationEvent {
  Substitution(Sub),
  UnknownRun(UnknownRun),
  Insertion(AlignedMutation),
  Deletion(AlignedMutation),
}

impl MutationEvent {
  pub fn substitutions(&self) -> impl Iterator<Item = Sub> + '_ {
    let (single, run) = match self {
      Self::Substitution(sub) => (Some(sub.clone()), None),
      Self::UnknownRun(run) => (None, Some(run)),
      Self::Insertion(_) | Self::Deletion(_) => (None, None),
    };
    single.into_iter().chain(run.into_iter().flat_map(|run| {
      run.parents.iter().enumerate().map(|(offset, &reff)| Sub {
        pos: run.start + offset,
        reff,
        qry: run.unknown,
      })
    }))
  }

  fn sites(&self) -> Vec<SiteMutation> {
    let gap = AsciiChar::from_byte_unchecked(b'-');
    match self {
      Self::Substitution(_) | Self::UnknownRun(_) => self
        .substitutions()
        .map(|substitution| SiteMutation {
          pos: substitution.pos(),
          reff: substitution.reff(),
          qry: substitution.qry(),
        })
        .collect(),
      Self::Insertion(segment) => segment
        .sites()
        .map(|(pos, state)| SiteMutation {
          pos,
          reff: gap,
          qry: state,
        })
        .collect(),
      Self::Deletion(segment) => segment
        .sites()
        .map(|(pos, state)| SiteMutation {
          pos,
          reff: state,
          qry: gap,
        })
        .collect(),
    }
  }
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub struct UnknownRun {
  start: usize,
  parents: Seq,
  unknown: AsciiChar,
}

#[derive(Clone, Copy, Debug, Ord, PartialOrd, Eq, PartialEq, CopyGetters)]
#[getset(get_copy = "pub")]
pub struct SiteMutation {
  pos: usize,
  reff: AsciiChar,
  qry: AsciiChar,
}

impl SiteMutation {
  pub fn label(&self, positions: PositionBase) -> Result<String, Report> {
    let position = mutation_position(self.pos, positions)?;
    Ok(format!("{}{position}{}", self.reff, self.qry))
  }
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub struct AlignedMutation {
  pub range: (usize, usize),
  pub sequence: Seq,
}

impl AlignedMutation {
  pub(crate) fn new(range: (usize, usize), sequence: Seq) -> Result<Self, Report> {
    if range.0 >= range.1 {
      return make_error!(
        "Aligned mutation range must be non-empty and ordered, but found {}..{}",
        range.0,
        range.1
      );
    }
    let range_length = range
      .1
      .checked_sub(range.0)
      .ok_or_else(|| eyre::eyre!("Aligned mutation range underflow for {}..{}", range.0, range.1))?;
    if sequence.len() != range_length {
      return make_error!(
        "Aligned mutation range {}..{} has length {range_length}, but its sequence has length {}",
        range.0,
        range.1,
        sequence.len()
      );
    }
    Ok(Self { range, sequence })
  }

  fn sites(&self) -> impl Iterator<Item = (usize, AsciiChar)> + '_ {
    (self.range.0..self.range.1).zip(self.sequence.iter().copied())
  }
}

fn mutation_position(pos: usize, positions: PositionBase) -> Result<usize, Report> {
  pos
    .checked_add(positions.first())
    .ok_or_else(|| eyre::eyre!("Mutation coordinate overflow at position {pos}"))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PositionBase {
  Zero,
  One,
}

impl PositionBase {
  pub fn from_zero_based(zero_based: bool) -> Self {
    if zero_based { Self::Zero } else { Self::One }
  }

  pub fn first(self) -> usize {
    match self {
      Self::Zero => 0,
      Self::One => 1,
    }
  }
}

pub(crate) fn compose_substitutions(parent_subs: &[Sub], child_subs: &[Sub]) -> Result<Vec<Sub>, Report> {
  debug_assert!(
    parent_subs.is_sorted_by(|a, b| a.pos() < b.pos()),
    "parent_subs not sorted by unique position"
  );
  debug_assert!(
    child_subs.is_sorted_by(|a, b| a.pos() < b.pos()),
    "child_subs not sorted by unique position"
  );

  let mut result = Vec::with_capacity(parent_subs.len() + child_subs.len());
  let mut pi = 0;
  let mut ci = 0;

  while pi < parent_subs.len() && ci < child_subs.len() {
    let ps = &parent_subs[pi];
    let cs = &child_subs[ci];

    match ps.pos().cmp(&cs.pos()) {
      Ordering::Less => {
        result.push(ps.clone());
        pi += 1;
      },
      Ordering::Greater => {
        result.push(cs.clone());
        ci += 1;
      },
      Ordering::Equal => {
        debug_assert_eq!(
          ps.qry(),
          cs.reff(),
          "Substitution chain broken at position {}: parent produces {} but child expects {}",
          ps.pos(),
          ps.qry(),
          cs.reff()
        );
        if ps.reff() != cs.qry() {
          result.push(Sub::new(ps.reff(), ps.pos(), cs.qry())?);
        }
        pi += 1;
        ci += 1;
      },
    }
  }

  result.extend_from_slice(&parent_subs[pi..]);
  result.extend_from_slice(&child_subs[ci..]);

  Ok(result)
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq, CopyGetters, Display)]
#[getset(get_copy = "pub")]
#[display("{reff}{}{qry}", pos + 1)]
pub struct Sub {
  pos: usize,
  qry: AsciiChar,
  reff: AsciiChar,
}

impl Sub {
  pub fn new<P: Into<usize>>(reff: AsciiChar, pos: P, qry: AsciiChar) -> Result<Self, Report> {
    let pos = pos.into();

    if qry == AsciiChar::from_byte_unchecked(b'-') || reff == AsciiChar::from_byte_unchecked(b'-') {
      return make_internal_error!("Substitution cannot be from or to gap, but found: '{reff}{pos}{qry}'");
    }

    Ok(Self { pos, qry, reff })
  }

  #[cfg_attr(
    dylint_lib = "custom",
    expect(
      result_defaulted,
      reason = "a search miss gives the insertion index, not a substitution"
    )
  )]
  pub(crate) fn at_position(sorted: &[Self], pos: usize) -> Option<&Self> {
    sorted
      .binary_search_by_key(&pos, Self::pos)
      .ok()
      .map(|index| &sorted[index])
  }

  pub(crate) fn check_determined(&self, alphabet: &Alphabet) -> Result<(), Report> {
    if !alphabet.is_determined(self.qry()) || !alphabet.is_determined(self.reff()) {
      make_internal_error!("Substitution is not determined: '{self}'")
    } else {
      Ok(())
    }
  }

  pub(crate) fn check_canonical(&self, alphabet: &Alphabet) -> Result<(), Report> {
    if !alphabet.is_canonical(self.qry()) || !alphabet.is_canonical(self.reff()) {
      make_internal_error!("Substitution is not canonical: '{self}'")
    } else {
      Ok(())
    }
  }

  pub(crate) fn changes_state(&self, alphabet: &Alphabet) -> Result<bool, Report> {
    let states = |c| {
      alphabet.canonical_states(c).map_err(|report| {
        make_internal_report!(
          "Substitution '{self}' holds a character outside the alphabet: {}",
          report_to_string(&report)
        )
      })
    };
    Ok(states(self.reff)?.intersection(&states(self.qry)?).is_empty())
  }

  pub(crate) fn invert(&mut self) {
    std::mem::swap(&mut self.reff, &mut self.qry);
  }
}

impl FromStr for Sub {
  type Err = Report;

  fn from_str(s: &str) -> Result<Self, Self::Err> {
    if let Some(captures) = regex!(r"^(?P<ref>[A-Z*])(?P<pos>\d{1,10})(?P<qry>[A-Z*])$").captures(s) {
      return match (captures.name("ref"), captures.name("pos"), captures.name("qry")) {
        (Some(reff), Some(pos), Some(qry)) => {
          let reff =
            parse_mutation_char(reff.as_str()).wrap_err_with(|| format!("When parsing ref character in '{s}'"))?;
          let pos = parse_pos(pos.as_str()).wrap_err_with(|| format!("When parsing mutation position in '{s}'"))?;
          let qry =
            parse_mutation_char(qry.as_str()).wrap_err_with(|| format!("When parsing qry character in '{s}'"))?;
          Sub::new(reff, pos, qry)
        },
        _ => make_error!("Unable to parse nucleotide mutation: '{s}'"),
      };
    }
    make_error!("Unable to parse nucleotide mutation: '{s}'")
  }
}

fn parse_pos(s: &str) -> Result<usize, Report> {
  let pos = to_eyre_error(s.parse::<usize>()).wrap_err_with(|| format!("Unable to parse position: '{s}'"))?;
  if pos < 1 {
    return make_error!("Mutation position is expected to be >= 1");
  }
  Ok(pos - 1)
}

fn parse_mutation_char(text: &str) -> Result<AsciiChar, Report> {
  let &[byte] = text.as_bytes() else {
    return make_error!("Expected one character, found '{text}'");
  };
  AsciiChar::try_new(byte)
}
