//! Partition covered sites before folding. Stream partial groups so that
//! the factor budget in group_specs also bounds the working set here.
use super::candidate_sites::CandidateSites;
use super::counts::Counts;
#[cfg(test)]
use super::path_states::NodeSeq;
use crate::alphabet::alphabet::Alphabet;
use crate::make_internal_report;
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::Report;
use indexmap::IndexMap;
use itertools::Itertools;
use itertools::izip;
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;

/// For each canonical residue, covered sites are the disjoint union of
/// default sites, partial groups and explicit sites. Group ranges are
/// pairwise disjoint and their counts exclude every explicit position.
pub(super) struct Layout<'a, I> {
  pub(super) sites: &'a CandidateSites,
  groups: I,
  defaults: DefaultCounts,
}

enum DefaultCounts {
  // Covered counts less the explicit positions. Each partial group
  // consumes its own counts as we visit it.
  Remaining(Counts),
  // Propagation preserves the counts already computed during division.
  Exact(Counts),
}

pub(super) fn exclude_site(
  alphabet: &Alphabet,
  remaining: &mut Counts,
  pos: usize,
  state: AsciiChar,
) -> Result<(), Report> {
  if let Some(i) = alphabet.canonical().position(|c| c == state) {
    remaining[i] = remaining[i]
      .checked_sub(1)
      .ok_or_else(|| make_internal_report!("Explicit sites exceed covered count for {state} at {pos}"))?;
  }
  Ok(())
}

impl<'a, I: Iterator<Item = Result<(GroupSpec, Counts), Report>>> Layout<'a, I> {
  pub(super) fn new(
    alphabet: &Alphabet,
    covered: &Counts,
    sites: &'a CandidateSites,
    groups: I,
  ) -> Result<Self, Report> {
    let mut remaining = covered.clone();
    for (pos, state, _) in sites.iter() {
      exclude_site(alphabet, &mut remaining, pos, state)?;
    }
    Ok(Self {
      sites,
      groups,
      defaults: DefaultCounts::Remaining(remaining),
    })
  }

  pub(super) fn from_division(
    alphabet: &Alphabet,
    divided: &SparseSeqDistribution,
    #[cfg(debug_assertions)] covered: &Counts,
    sites: &'a CandidateSites,
    groups: I,
  ) -> Self {
    let counts: Counts = alphabet.canonical().map(|c| divided.fixed[c].count).collect();
    #[cfg(debug_assertions)]
    {
      let mut accounted = counts.clone();
      for group in divided.partial.iter() {
        for (state, n) in alphabet.canonical().zip(&mut accounted) {
          *n += group.fixed[state].count;
        }
      }
      for (_, state, _) in sites.iter() {
        if let Some(i) = alphabet.canonical().position(|c| c == state) {
          accounted[i] += 1;
        }
      }
      debug_assert_eq!(
        &accounted, covered,
        "Forward division must partition the child's covered Fitch counts"
      );
    }
    Self {
      sites,
      groups,
      defaults: DefaultCounts::Exact(counts),
    }
  }

  /// Return the default multiplicities only once all groups have been accounted for.
  pub(super) fn visit_groups(
    self,
    mut visit: impl FnMut(GroupSpec, Counts) -> Result<(), Report>,
  ) -> Result<Counts, Report> {
    let mut defaults = self.defaults;
    for group in self.groups {
      let (spec, counts) = group?;
      if let DefaultCounts::Remaining(remaining) = &mut defaults {
        debug_assert_eq!(remaining.len(), counts.len());
        for (n, &count) in remaining.iter_mut().zip(&counts) {
          *n = n.checked_sub(count).ok_or_else(|| {
            make_internal_report!("Partial groups exceed remaining covered counts at {}", spec.ranges[0].0)
          })?;
        }
      }
      visit(spec, counts)?;
    }
    let (DefaultCounts::Remaining(counts) | DefaultCounts::Exact(counts)) = defaults;
    Ok(counts)
  }
}

#[cfg(test)]
pub(super) fn counted_groups<'a>(
  specs: impl IntoIterator<Item = GroupSpec> + 'a,
  sites: &CandidateSites,
  sequence: &'a dyn NodeSeq,
  alphabet: &'a Alphabet,
) -> impl Iterator<Item = Result<(GroupSpec, Counts), Report>> + 'a {
  let mut specs = specs.into_iter().peekable();
  let listed = if specs.peek().is_some() {
    sites.iter().map(|(pos, _, _)| pos).collect_vec()
  } else {
    Vec::new()
  };
  specs.map(move |spec| {
    let counts = sequence.count_states(alphabet, &spec.ranges, &listed);
    Ok((spec, counts))
  })
}

pub(super) fn group_specs<'a>(
  messages: &'a [&'a SparseSeqDistribution],
  missing: &'a [&'a [(usize, usize)]],
  exclude: &'a [(usize, usize)],
) -> impl Iterator<Item = GroupSpec> + 'a {
  group_specs_with_mask(messages, missing, exclude, &[])
}

/// The extra mask separates spans even if all message factors agree.
/// Masked defaults become groups too. The mask is never a message index
/// in the returned factors, and the first position classifies each group.
pub(super) fn group_specs_with_mask<'a>(
  messages: &'a [&'a SparseSeqDistribution],
  missing: &'a [&'a [(usize, usize)]],
  exclude: &'a [(usize, usize)],
  mask: &'a [(usize, usize)],
) -> impl Iterator<Item = GroupSpec> + 'a {
  debug_assert_eq!(messages.len(), missing.len());
  let mut events = Vec::new();
  for (index, (message, ranges)) in izip!(messages, missing).enumerate() {
    for &(start, end) in ranges
      .iter()
      .chain(message.partial.iter().flat_map(|g| g.ranges.iter()))
    {
      events.extend([(start, index), (end, index)]);
    }
  }
  for &(start, end) in mask {
    events.extend([(start, messages.len()), (end, messages.len())]);
  }
  if !events.is_empty() {
    for &(start, end) in exclude {
      events.extend([(start, messages.len()), (end, messages.len())]);
    }
  }
  events.sort_unstable();
  events.dedup();
  let mut factor_budget = events.len();
  let mut events = events.into_iter().peekable();
  let mut active = BTreeMap::new();
  let mut spans = std::iter::from_fn(move || {
    loop {
      let (start, index) = events.next()?;
      if index < messages.len() {
        if range_contains(missing[index], start) {
          active.insert(index, Factor::Missing);
        } else if let Some(group) = messages[index].group_at(start) {
          active.insert(index, Factor::Group(group));
        } else {
          active.remove(&index);
        }
      }
      let &(end, _) = events.peek()?;
      let masked = !mask.is_empty() && range_contains(mask, start);
      if start == end || (active.is_empty() && !masked) || range_contains(exclude, start) {
        continue;
      }
      let factors = active.iter().map(|(&i, &f)| (i, f)).collect_vec();
      return Some(((factors, masked), (start, end)));
    }
  });
  let mut grouped: IndexMap<_, Vec<(usize, usize)>> = IndexMap::new();
  for (key, (start, end)) in spans.by_ref() {
    let cost = key.0.len() + usize::from(key.1);
    let ranges = grouped.entry(key).or_default();
    if ranges.is_empty() {
      factor_budget = factor_budget.saturating_sub(cost);
    }
    match ranges.last_mut() {
      Some(last) if last.1 == start => last.1 = end,
      _ => ranges.push((start, end)),
    }
    if factor_budget == 0 {
      break;
    }
  }
  grouped
    .into_iter()
    .map(|((factors, _), ranges)| GroupSpec {
      ranges: ranges.into(),
      factors,
      force_keep: false,
    })
    .chain(spans.map(|((factors, _), range)| GroupSpec {
      ranges: [range].into(),
      factors,
      force_keep: false,
    }))
}

#[derive(Clone, Debug)]
pub(super) struct GroupSpec {
  pub(super) ranges: Arc<[(usize, usize)]>,
  /// Non-default factors in strictly increasing message-index order.
  pub(super) factors: Vec<(usize, Factor)>,
  /// Preserve this group even when its profile would fold into the default.
  pub(super) force_keep: bool,
}

impl GroupSpec {
  pub(super) fn factors_of(&self, n_messages: usize) -> impl Iterator<Item = Factor> + '_ {
    debug_assert!(self.factors.is_sorted_by(|a, b| a.0 < b.0));
    let mut listed = self.factors.iter().peekable();
    (0..n_messages).map(move |message| {
      listed
        .next_if(|(index, _)| *index == message)
        .map_or(Factor::Default, |&(_, factor)| factor)
    })
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum Factor {
  Missing,
  Default,
  Group(usize),
}
