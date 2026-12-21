use crate::partition::coding::{CodingView, SiteCoding};
use crate::partition::resolve::AlignmentLabel;
use crate::partition::resolve_error::{ResolveError, ResolveErrorKind};
use crate::partition::rule_labels::{cds_index, cds_without_sites_error, check_peptide_labels};
use crate::partition::rules::{Axis, CodonPosition, RuleSelection, RuleSpec};
use itertools::Itertools;
use std::collections::{BTreeMap, BTreeSet};
use treetime_utils::fmt::string::counted;

pub(crate) fn coding_selections(item: &Item<'_>) -> Result<CodingSelections, ResolveError> {
  let Some(view) = item.coding else {
    return Ok(CodingSelections::default());
  };
  let peptide_ids = view
    .cds()
    .iter()
    .flat_map(|cds| cds.peptides.iter().cloned())
    .sorted()
    .dedup()
    .collect_vec();
  let keys = view
    .sites()
    .iter()
    .map(|coding| coding.map(|coding| site_key(view, &peptide_ids, &coding)))
    .collect_vec();
  let mut selections = item
    .rules
    .iter()
    .zip(1..)
    .map(|(rule, number)| initial_selection(item, view, &peptide_ids, rule, number))
    .collect::<Result<Vec<_>, ResolveError>>()?;
  let context = RestContext {
    item,
    view,
    keys: &keys,
    peptide_ids: &peptide_ids,
  };
  check_listed_peptides(item, view, &selections, false)?;
  resolve_rest(&context, &mut selections, AxisKind::Cds)?;
  check_listed_peptides(item, view, &selections, true)?;
  resolve_rest(&context, &mut selections, AxisKind::Peptides)?;
  resolve_rest(&context, &mut selections, AxisKind::Codon)?;
  Ok(CodingSelections {
    selections,
    peptide_ids,
    keys,
  })
}

#[derive(Default)]
pub(crate) struct CodingSelections {
  pub(crate) selections: Vec<Option<Selection>>,
  pub(crate) peptide_ids: Vec<String>,
  pub(crate) keys: Vec<Option<SiteKey>>,
}

const AXES: [AxisKind; 3] = [AxisKind::Cds, AxisKind::Peptides, AxisKind::Codon];

fn site_key(view: &CodingView, peptide_ids: &[String], coding: &SiteCoding) -> SiteKey {
  let peptide = view
    .peptide_label(coding)
    .and_then(|label| peptide_index(peptide_ids, label))
    .map_or(PeptideValue::Outside, PeptideValue::Label);
  SiteKey([
    Value::Cds(coding.cds),
    Value::Peptide(peptide),
    Value::Codon(coding.codon_position),
  ])
}

fn initial_selection(
  item: &Item<'_>,
  view: &CodingView,
  peptide_ids: &[String],
  rule: &RuleSpec,
  number: usize,
) -> Result<Option<Selection>, ResolveError> {
  let RuleSelection::Coding {
    cds,
    peptides,
    codon_positions,
    ..
  } = &rule.selection
  else {
    return Ok(None);
  };
  let cds_lists = cds
    .listed()
    .iter()
    .map(|block| {
      block
        .iter()
        .map(|label| cds_index(item, view, number, label))
        .collect::<Result<Vec<_>, ResolveError>>()
    })
    .collect::<Result<Vec<_>, ResolveError>>()?;
  if let Some(&lone) = cds_lists
    .iter()
    .filter_map(|block| match block.as_slice() {
      [only] => Some(only),
      _ => None,
    })
    .find(|&&lone| view.cds()[lone].owned_sites == 0)
  {
    return Err(cds_without_sites_error(item, view, number, lone));
  }
  let cds_set = listed_set(cds, || cds_lists.iter().flatten().map(|&cds| Value::Cds(cds)).collect());
  let peptide_set = peptides.as_ref().and_then(|peptides| {
    listed_set(peptides, || {
      peptides
        .listed()
        .iter()
        .flatten()
        .filter_map(|label| peptide_index(peptide_ids, label))
        .map(|id| Value::Peptide(PeptideValue::Label(id)))
        .collect()
    })
  });
  let codon_set = listed_set(codon_positions, || {
    codon_positions
      .listed()
      .iter()
      .flatten()
      .map(|&position| Value::Codon(position))
      .collect()
  });
  let rest = [
    cds.is_rest().then_some(AxisKind::Cds),
    peptides
      .as_ref()
      .is_some_and(Axis::is_rest)
      .then_some(AxisKind::Peptides),
    codon_positions.is_rest().then_some(AxisKind::Codon),
  ]
  .into_iter()
  .flatten()
  .next();
  Ok(Some(Selection {
    sets: [cds_set, peptide_set, codon_set],
    rest,
  }))
}

fn listed_set<T>(axis: &Axis<T>, listed: impl FnOnce() -> BTreeSet<Value>) -> Option<BTreeSet<Value>> {
  matches!(axis, Axis::Blocks(_)).then(listed)
}

fn check_listed_peptides(
  item: &Item<'_>,
  view: &CodingView,
  selections: &[Option<Selection>],
  cds_rest: bool,
) -> Result<(), ResolveError> {
  for ((rule, selection), number) in item.rules.iter().zip(selections).zip(1..) {
    let Some(selection) = selection
      .as_ref()
      .filter(|selection| (selection.rest == Some(AxisKind::Cds)) == cds_rest)
    else {
      continue;
    };
    check_peptide_labels(item, view, number, rule, &selection.cds_set(view))?;
  }
  Ok(())
}

fn resolve_rest(
  context: &RestContext<'_>,
  selections: &mut [Option<Selection>],
  axis: AxisKind,
) -> Result<(), ResolveError> {
  let resolved = selections
    .iter()
    .enumerate()
    .filter(|(_, selection)| selection.as_ref().is_some_and(|selection| selection.rest == Some(axis)))
    .map(|(index, _)| rest_values(context, selections, index, axis).map(|values| (index, values)))
    .collect::<Result<Vec<_>, ResolveError>>()?;
  for (index, values) in resolved {
    if let Some(selection) = selections[index].as_mut() {
      selection.sets[axis.index()] = Some(values);
    }
  }
  Ok(())
}

fn rest_values(
  context: &RestContext<'_>,
  selections: &[Option<Selection>],
  index: usize,
  axis: AxisKind,
) -> Result<BTreeSet<Value>, ResolveError> {
  let Some(own) = selections[index].as_ref() else {
    return Ok(BTreeSet::new());
  };
  let namers = selections
    .iter()
    .enumerate()
    .filter(|&(other, _)| other != index)
    .filter_map(|(other, selection)| selection.as_ref().map(|selection| (other, selection)))
    .filter(|(_, selection)| selection.rest != Some(axis))
    .collect_vec();
  let mut tallies = BTreeMap::<Value, Tally>::new();
  for (column, key) in context.keys.iter().enumerate() {
    let Some(key) = key.as_ref().filter(|key| own.holds_except(axis, key)) else {
      continue;
    };
    let tally = tallies.entry(key.on(axis)).or_insert_with(|| Tally::new(column));
    tally.sites += 1;
    let holders = namers
      .iter()
      .filter(|(_, namer)| namer.holds(key))
      .map(|(other, _)| other + 1)
      .collect_vec();
    if !holders.is_empty() {
      tally.named += 1;
      tally.namers.extend(holders);
    }
  }
  if let Some((value, tally)) = tallies
    .iter()
    .filter(|(_, tally)| tally.named > 0 && tally.named < tally.sites)
    .min_by_key(|(_, tally)| tally.first)
  {
    return Err(partial_rest_error(context, index + 1, *value, tally));
  }
  let domain = match axis {
    AxisKind::Cds => (0..context.view.cds().len()).map(Value::Cds).collect_vec(),
    AxisKind::Peptides => peptide_domain(context.view, context.peptide_ids, &own.cds_set(context.view)),
    AxisKind::Codon => CodonPosition::ALL.into_iter().map(Value::Codon).collect_vec(),
  };
  Ok(
    domain
      .into_iter()
      .filter(|value| match tallies.get(value) {
        Some(tally) => tally.named == 0,
        None => !namers.iter().any(|(_, namer)| namer.holds_value(axis, value)),
      })
      .collect(),
  )
}

#[derive(Clone, Debug)]
pub(crate) struct Selection {
  sets: [Option<BTreeSet<Value>>; 3],
  rest: Option<AxisKind>,
}

impl Selection {
  pub(crate) fn set(&self, axis: AxisKind) -> Option<&BTreeSet<Value>> {
    self.sets[axis.index()].as_ref()
  }

  pub(crate) fn holds_value(&self, axis: AxisKind, value: &Value) -> bool {
    self.set(axis).is_none_or(|set| set.contains(value))
  }

  fn holds(&self, key: &SiteKey) -> bool {
    AXES.iter().all(|&axis| self.holds_value(axis, &key.on(axis)))
  }

  fn holds_except(&self, excluded: AxisKind, key: &SiteKey) -> bool {
    AXES
      .iter()
      .filter(|&&axis| axis != excluded)
      .all(|&axis| self.holds_value(axis, &key.on(axis)))
  }

  pub(crate) fn cds_set(&self, view: &CodingView) -> Vec<usize> {
    (0..view.cds().len())
      .filter(|&cds| self.holds_value(AxisKind::Cds, &Value::Cds(cds)))
      .collect()
  }
}

pub(crate) fn peptide_domain(view: &CodingView, peptide_ids: &[String], cds_set: &[usize]) -> Vec<Value> {
  cds_set
    .iter()
    .flat_map(|&cds| view.cds()[cds].peptides.iter())
    .filter_map(|label| peptide_index(peptide_ids, label))
    .sorted()
    .dedup()
    .map(PeptideValue::Label)
    .chain([PeptideValue::Outside])
    .map(Value::Peptide)
    .collect()
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    result_defaulted,
    reason = "a label outside this domain has no peptide index; binary search returns its insertion point"
  )
)]
pub(crate) fn peptide_index(peptide_ids: &[String], label: &str) -> Option<usize> {
  peptide_ids.binary_search_by(|id| id.as_str().cmp(label)).ok()
}

fn partial_rest_error(context: &RestContext<'_>, number: usize, value: Value, tally: &Tally) -> ResolveError {
  let value_text = describe_value(context.view, context.peptide_ids, value);
  let namers = tally.namers.iter().join(" and ");
  let rules = if tally.namers.len() == 1 {
    format!("partition rule {namers} selects")
  } else {
    format!("partition rules {namers} select")
  };
  ResolveError::of_rule(
    ResolveErrorKind::PartialRest,
    context.item.alignment.number,
    number,
    format!(
      "{}, partition rule {number}: {rules} {value_text} at only {} of its {} in this rule, so the 'rest' of this \
       rule can neither take {value_text} nor leave it out: select its other {} in another rule",
      context.item.alignment.subject(),
      tally.named,
      counted(tally.sites, "site"),
      counted(tally.sites - tally.named, "site"),
    ),
  )
}

pub(crate) fn describe_value(view: &CodingView, peptide_ids: &[String], value: Value) -> String {
  match value {
    Value::Cds(cds) => format!("CDS '{}'", view.cds_label(cds)),
    Value::Peptide(PeptideValue::Label(id)) => format!("peptide '{}'", peptide_ids[id]),
    Value::Peptide(PeptideValue::Outside) => "the sites outside every peptide".to_owned(),
    Value::Codon(position) => format!("codon position {position}"),
  }
}

struct RestContext<'a> {
  item: &'a Item<'a>,
  view: &'a CodingView,
  keys: &'a [Option<SiteKey>],
  peptide_ids: &'a [String],
}

pub(crate) struct Item<'a> {
  pub(crate) alignment: &'a AlignmentLabel,
  pub(crate) n_alignments: usize,
  pub(crate) length: usize,
  pub(crate) coding: Option<&'a CodingView>,
  pub(crate) rules: &'a [RuleSpec],
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct SiteKey([Value; 3]);

impl SiteKey {
  pub(crate) const fn on(&self, axis: AxisKind) -> Value {
    self.0[axis.index()]
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum AxisKind {
  Cds,
  Peptides,
  Codon,
}

impl AxisKind {
  const fn index(self) -> usize {
    match self {
      Self::Cds => 0,
      Self::Peptides => 1,
      Self::Codon => 2,
    }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Value {
  Cds(usize),
  Peptide(PeptideValue),
  Codon(CodonPosition),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum PeptideValue {
  Label(usize),
  Outside,
}

struct Tally {
  sites: usize,
  named: usize,
  first: usize,
  namers: BTreeSet<usize>,
}

impl Tally {
  const fn new(first: usize) -> Self {
    Self {
      sites: 0,
      named: 0,
      first,
      namers: BTreeSet::new(),
    }
  }
}
