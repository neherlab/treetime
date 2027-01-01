use crate::partition::coding::CodingView;
use crate::partition::resolve::partition_full_name;
use crate::partition::resolve_error::{ResolveError, ResolveErrorKind, ResolveFix};
use crate::partition::rule_blocks::{Draft, DraftKind, NameParts, coding_drafts, columns_draft, site_mask};
use crate::partition::rule_names::bare_name;
use crate::partition::rule_select::{Item, coding_selections};
use crate::partition::rules::{Axis, RuleSelection, RuleSpec};
use crate::partition::sites::SiteRange;
use itertools::Itertools;
use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use treetime_utils::fmt::string::counted;

const MAX_UNNAMED_BLOCK: usize = 3;

pub(crate) fn item_partitions(item: &Item<'_>) -> Result<ItemPartitions, ResolveError> {
  item_drafts(item).map_err(|error| with_cds_rest_fix(item, error))
}

pub(crate) fn check_length_free_rules(item: &Item<'_>) -> Result<(), ResolveError> {
  check_rule_forms(item, None)?;
  check_unnamed_blocks(item)?;
  check_rule_names(item)
}

fn with_cds_rest_fix(item: &Item<'_>, error: ResolveError) -> ResolveError {
  if error.kind != ResolveErrorKind::UncoveredSites {
    return error;
  }
  let rules = item.rules.iter().cloned().chain([cds_rest_rule()]).collect_vec();
  if item_drafts(&Item { rules: &rules, ..*item }).is_err() {
    return error;
  }
  ResolveError {
    message: format!("{}, or 'cds: rest'", error.message),
    ..error
  }
  .with_fix(Some(ResolveFix::AddCdsRest))
}

fn item_drafts(item: &Item<'_>) -> Result<ItemPartitions, ResolveError> {
  check_rule_forms(item, Some(item.length))?;
  let selections = coding_selections(item)?;
  let mut cds_without_sites = BTreeSet::new();
  let explicit = item
    .rules
    .iter()
    .enumerate()
    .map(|(index, rule)| match &rule.selection {
      RuleSelection::Coding { .. } => coding_drafts(item, &selections, index, &mut cds_without_sites),
      RuleSelection::Noncoding { sites } => noncoding_columns(item, sites.as_deref())
        .and_then(|columns| columns_draft(index, DraftKind::Noncoding, columns))
        .into_iter()
        .collect(),
      RuleSelection::Sites(ranges) => {
        columns_draft(index, DraftKind::Sites, mask_columns(&site_mask(ranges, item.length)))
          .into_iter()
          .collect()
      },
      RuleSelection::Fallback => vec![],
    })
    .collect_vec();
  let assignment = assign_sites(item.length, &explicit);
  let tail = remaining_draft(item, &assignment.remaining)?;
  if let Some(overlap) = assignment.overlap {
    return Err(overlap_error(item, overlap));
  }
  let drafts = explicit.into_iter().flatten().chain(tail).collect_vec();
  check_rules_select_sites(item, &drafts)?;
  check_unnamed_blocks(item)?;
  let named = drafts
    .into_iter()
    .map(|draft| bare_name(item, &draft).map(|name| NamedDraft { draft, name }))
    .collect::<Result<Vec<_>, ResolveError>>()?;
  check_rule_names(item)?;
  check_partition_names(item, &named)?;
  Ok(ItemPartitions {
    drafts: ordered(item, named),
    cds_without_sites: cds_without_sites
      .into_iter()
      .filter_map(|cds| item.coding.and_then(|view| view.cds()[cds].label.clone()))
      .collect(),
  })
}

pub(crate) struct ItemPartitions {
  pub(crate) drafts: Vec<NamedDraft>,
  pub(crate) cds_without_sites: Vec<String>,
}

fn cds_rest_rule() -> RuleSpec {
  RuleSpec {
    name: None,
    selection: RuleSelection::Coding {
      cds: Axis::Rest,
      peptides: None,
      codon_positions: Axis::All,
      sites: None,
    },
    model: None,
    order: None,
  }
}

fn check_rule_forms(item: &Item<'_>, length: Option<usize>) -> Result<(), ResolveError> {
  for (rule, number) in item.rules.iter().zip(1..) {
    check_rule_form(item, rule, number, length)?;
  }
  let fallbacks = item
    .rules
    .iter()
    .zip(1..)
    .filter(|(rule, _)| matches!(rule.selection, RuleSelection::Fallback))
    .map(|(_, number)| number)
    .collect_vec();
  if let [first, second, ..] = fallbacks.as_slice() {
    return Err(ResolveError::of_rule(
      ResolveErrorKind::RuleForm,
      item.alignment.number,
      *second,
      format!(
        "{}: partition rules {first} and {second} both have no selecting key, but only one rule of an alignment can \
         take the sites that the other rules leave",
        item.alignment.subject()
      ),
    ));
  }
  Ok(())
}

fn check_rule_form(item: &Item<'_>, rule: &RuleSpec, number: usize, length: Option<usize>) -> Result<(), ResolveError> {
  let error = |message: String| {
    ResolveError::of_rule(
      ResolveErrorKind::RuleForm,
      item.alignment.number,
      number,
      format!("{}, partition rule {number}: {message}", item.alignment.subject()),
    )
  };
  if let Some((range, length)) = length.and_then(|length| {
    rule
      .selection
      .sites()
      .and_then(|sites| sites.iter().find(|range| range.last() > length))
      .map(|range| (range, length))
  }) {
    return Err(error(format!(
      "the site range '{range}' ends after the last site {length} of the alignment"
    )));
  }
  match (&rule.selection, item.coding) {
    (RuleSelection::Coding { .. } | RuleSelection::Noncoding { .. }, None) => Err(error(
      "the rule selects sites by CDS, but the alignment has no `annotation` and no `reading_frame` that defines its \
       CDSs: add one of them, or select the sites with `sites`"
        .to_owned(),
    )),
    (RuleSelection::Coding { cds, peptides, .. }, Some(view))
      if view.is_reading_frame() && (!matches!(cds, Axis::All) || peptides.is_some()) =>
    {
      Err(error(
        "with `reading_frame`, the alignment is one CDS without a label and without peptides, so a rule takes only \
         `cds: all` and no `peptides`"
          .to_owned(),
      ))
    },
    (
      RuleSelection::Coding {
        cds,
        peptides,
        codon_positions,
        ..
      },
      _,
    ) => {
      let rest_axes = [
        cds.is_rest().then_some("cds"),
        peptides.as_ref().is_some_and(Axis::is_rest).then_some("peptides"),
        codon_positions.is_rest().then_some("codon_positions"),
      ]
      .into_iter()
      .flatten()
      .collect_vec();
      if rest_axes.len() > 1 {
        return Err(error(format!(
          "the rule takes 'rest' or 'each-rest' on {}, but only one axis of a rule can take the values that other \
           rules leave",
          rest_axes.join(" and ")
        )));
      }
      Ok(())
    },
    (RuleSelection::Noncoding { .. } | RuleSelection::Sites(_) | RuleSelection::Fallback, _) => Ok(()),
  }
}

fn noncoding_columns(item: &Item<'_>, sites: Option<&[SiteRange]>) -> Option<Vec<usize>> {
  let view = item.coding?;
  let mask = sites.map(|ranges| site_mask(ranges, item.length));
  Some(
    view
      .sites()
      .iter()
      .positions(Option::is_none)
      .filter(|&column| mask.as_ref().is_none_or(|mask| mask[column]))
      .collect(),
  )
}

fn mask_columns(mask: &[bool]) -> Vec<usize> {
  mask.iter().positions(|&selected| selected).collect()
}

fn assign_sites(length: usize, explicit: &[Vec<Draft>]) -> Assignment {
  let mut owners: Vec<Option<usize>> = vec![None; length];
  let mut overlap: Option<Overlap> = None;
  for (index, drafts) in explicit.iter().enumerate() {
    for &column in drafts.iter().flat_map(|draft| &draft.columns) {
      match owners[column] {
        None => owners[column] = Some(index),
        Some(first) => {
          let found = Overlap {
            column,
            first,
            second: index,
          };
          overlap = Some(overlap.map_or(found, |known| known.min(found)));
        },
      }
    }
  }
  Assignment {
    remaining: owners.iter().positions(Option::is_none).collect(),
    overlap,
  }
}

struct Assignment {
  remaining: Vec<usize>,
  overlap: Option<Overlap>,
}

fn remaining_draft(item: &Item<'_>, remaining: &[usize]) -> Result<Option<Draft>, ResolveError> {
  if let Some(fallback) = item
    .rules
    .iter()
    .position(|rule| matches!(rule.selection, RuleSelection::Fallback))
  {
    return Ok(columns_draft(fallback, DraftKind::Fallback, remaining.to_vec()));
  }
  let Some(view) = item.coding else {
    return match remaining.first() {
      None => Ok(None),
      Some(first) => Err(ResolveError::new(
        ResolveErrorKind::UncoveredSites,
        item.alignment.number,
        format!(
          "{}: no partition rule selects {}, the first at {}: add a rule for them, or a rule without selecting keys, \
           which takes the remaining sites",
          item.alignment.subject(),
          counted(remaining.len(), "site"),
          first + 1
        ),
      )),
    };
  };
  let (coding, noncoding): (Vec<usize>, Vec<usize>) =
    remaining.iter().partition(|&&column| view.sites()[column].is_some());
  if let Some(&first) = coding.first() {
    return Err(ResolveError::new(
      ResolveErrorKind::UncoveredSites,
      item.alignment.number,
      format!(
        "{}: no partition rule selects {}, the first at {} ({}): add a rule for them",
        item.alignment.subject(),
        counted(coding.len(), "coding site"),
        first + 1,
        view.site_description(first)
      ),
    ));
  }
  Ok(columns_draft(0, DraftKind::Automatic, noncoding))
}

fn overlap_error(item: &Item<'_>, overlap: Overlap) -> ResolveError {
  let Overlap { column, first, second } = overlap;
  let description = item
    .coding
    .map(|view| format!(" ({})", view.site_description(column)))
    .unwrap_or_default();
  ResolveError::of_rule(
    ResolveErrorKind::Overlap,
    item.alignment.number,
    second + 1,
    format!(
      "{}: partition rules {} and {} both select site {}{description}",
      item.alignment.subject(),
      rule_reference(item, first),
      rule_reference(item, second),
      column + 1
    ),
  )
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Overlap {
  column: usize,
  first: usize,
  second: usize,
}

fn check_rules_select_sites(item: &Item<'_>, drafts: &[Draft]) -> Result<(), ResolveError> {
  let selecting = drafts.iter().filter_map(|draft| draft.rule).collect::<BTreeSet<_>>();
  match (0..item.rules.len()).find(|index| !selecting.contains(index)) {
    None => Ok(()),
    Some(index) => Err(ResolveError::of_rule(
      ResolveErrorKind::EmptyRule,
      item.alignment.number,
      index + 1,
      format!(
        "{}, partition rule {}: the rule selects no site",
        item.alignment.subject(),
        rule_reference(item, index)
      ),
    )),
  }
}

fn check_unnamed_blocks(item: &Item<'_>) -> Result<(), ResolveError> {
  for (rule, number) in item.rules.iter().zip(1..) {
    let RuleSelection::Coding { cds, peptides, .. } = &rule.selection else {
      continue;
    };
    let axes = [
      Some((cds, "CDS")),
      peptides.as_ref().map(|peptides| (peptides, "peptide")),
    ];
    let found = axes.into_iter().flatten().find_map(|(axis, noun)| {
      let one_block = axis.has_one_block();
      let named_by_rule = one_block && rule.name.is_some();
      axis
        .listed()
        .iter()
        .find(|list| list.len() > MAX_UNNAMED_BLOCK && !named_by_rule)
        .map(|list| (list, noun, one_block))
    });
    if let Some((list, noun, one_block)) = found {
      let (action, fix) = if one_block {
        ("give the rule a `name`, or split the block", Some(ResolveFix::NameRule))
      } else {
        (
          "split the block, or select it in a rule of its own with a `name`, because the rule name stands for a block \
           only when the rule has one block on its axis",
          None,
        )
      };
      return Err(
        ResolveError::of_rule(
          ResolveErrorKind::UnnamedBlock,
          item.alignment.number,
          number,
          format!(
            "{}, partition rule {number}: the block [{}] has {}, but the labels of a block make the partition name \
             only up to {MAX_UNNAMED_BLOCK}: {action}",
            item.alignment.subject(),
            list.join(", "),
            counted(list.len(), noun)
          ),
        )
        .with_fix(fix),
      );
    }
  }
  Ok(())
}

fn check_rule_names(item: &Item<'_>) -> Result<(), ResolveError> {
  let named = item
    .rules
    .iter()
    .zip(1..)
    .filter_map(|(rule, number)| rule.name.as_ref().map(|name| (name, number)))
    .collect_vec();
  let repeat = named.iter().enumerate().find_map(|(position, (name, number))| {
    named[..position]
      .iter()
      .find(|(earlier, _)| earlier == name)
      .map(|(_, first)| (*first, *number, *name))
  });
  match repeat {
    None => Ok(()),
    Some((first, second, name)) => Err(ResolveError::of_rule(
      ResolveErrorKind::RepeatedRuleName,
      item.alignment.number,
      second,
      format!(
        "{}: partition rules {first} and {second} have the same name '{name}', but the rule names of an alignment \
         must differ",
        item.alignment.subject()
      ),
    )),
  }
}

fn check_partition_names(item: &Item<'_>, named: &[NamedDraft]) -> Result<(), ResolveError> {
  let repeat = named.iter().enumerate().find_map(|(position, later)| {
    let name = later.name.as_ref()?;
    named[..position]
      .iter()
      .find(|earlier| earlier.name.as_ref() == Some(name))
      .map(|earlier| (earlier, later, name))
  });
  let Some((earlier, later, name)) = repeat else {
    return Ok(());
  };
  let source = |draft: &Draft| match draft.rule {
    Some(index) => format!("partition rule {}", rule_reference(item, index)),
    None => "the non-coding sites that no rule selects".to_owned(),
  };
  Err(ResolveError::of_rule(
    ResolveErrorKind::RepeatedName,
    item.alignment.number,
    later.draft.rule.or(earlier.draft.rule).map_or(0, |index| index + 1),
    format!(
      "{}: two partitions have the name '{}', from {} and from {}: give the rules names that differ",
      item.alignment.subject(),
      partition_full_name(&item.alignment.label(), Some(name), item.n_alignments),
      source(&earlier.draft),
      source(&later.draft)
    ),
  ))
}

fn rule_reference(item: &Item<'_>, index: usize) -> String {
  match &item.rules[index].name {
    Some(name) => format!("{} ('{name}')", index + 1),
    None => (index + 1).to_string(),
  }
}

fn ordered(item: &Item<'_>, named: Vec<NamedDraft>) -> Vec<NamedDraft> {
  let rule_order = |draft: &Draft| {
    draft
      .rule
      .and_then(|index| item.rules.get(index))
      .and_then(|rule| rule.order.map(NonZeroUsize::get))
  };
  if named.iter().any(|named| rule_order(&named.draft).is_some()) {
    return named
      .into_iter()
      .sorted_by_key(|named| {
        (
          rule_order(&named.draft).unwrap_or(usize::MAX),
          named.draft.kind.is_tail(),
          named.draft.order_site,
          named
            .draft
            .codon_positions
            .as_ref()
            .map(|positions| positions.iter().copied().collect_vec()),
          named.name.clone(),
        )
      })
      .collect();
  }
  let (tail, head): (Vec<NamedDraft>, Vec<NamedDraft>) =
    named.into_iter().partition(|named| named.draft.kind.is_tail());
  head
    .into_iter()
    .sorted_by_key(|named| {
      (
        named.draft.order_site,
        named
          .draft
          .codon_positions
          .as_ref()
          .map(|positions| positions.iter().copied().collect_vec()),
        named.name.clone(),
      )
    })
    .chain(tail.into_iter().sorted_by_key(|named| named.draft.order_site))
    .collect()
}

#[derive(Clone, Debug)]
pub(crate) struct NamedDraft {
  pub(crate) draft: Draft,
  pub(crate) name: Option<String>,
}

impl NamedDraft {
  pub(crate) fn whole(length: usize) -> Self {
    Self {
      draft: Draft {
        rule: None,
        kind: DraftKind::Whole,
        order_site: 0,
        codon_positions: None,
        parts: NameParts::default(),
        columns: (0..length).collect(),
      },
      name: None,
    }
  }
}

pub(crate) fn cds_and_peptides(view: Option<&CodingView>, columns: &[usize]) -> (Vec<String>, Vec<(String, String)>) {
  let Some(view) = view else {
    return (vec![], vec![]);
  };
  let codings = columns.iter().filter_map(|&column| view.sites()[column]).collect_vec();
  let cds = codings
    .iter()
    .map(|coding| coding.cds)
    .unique()
    .filter_map(|cds| view.cds()[cds].label.clone())
    .collect();
  let peptides = codings
    .iter()
    .filter_map(|coding| coding.peptide.map(|peptide| (coding.cds, peptide)))
    .unique()
    .map(|(cds, peptide)| {
      (
        view.cds_label(cds).to_owned(),
        view.cds()[cds].peptides[peptide].clone(),
      )
    })
    .collect();
  (cds, peptides)
}
