use crate::partition::coding::CodingView;
use crate::partition::rule_select::{
  AxisKind, CodingSelections, Item, PeptideValue, Selection, SiteKey, Value, peptide_domain, peptide_index,
};
use crate::partition::rules::{Axis, CodonPosition, OTHER_CDS_NAME, PEPTIDE_REST_NAME, RuleSelection};
use crate::partition::sites::SiteRange;
use itertools::Itertools;
use std::collections::{BTreeMap, BTreeSet};

pub(crate) fn coding_drafts(
  item: &Item<'_>,
  selections: &CodingSelections,
  index: usize,
  warned: &mut BTreeSet<usize>,
) -> Vec<Draft> {
  let (
    Some(view),
    Some(selection),
    RuleSelection::Coding {
      cds,
      peptides,
      codon_positions,
      sites,
    },
  ) = (
    item.coding,
    selections.selections.get(index).and_then(Option::as_ref),
    &item.rules[index].selection,
  )
  else {
    return vec![];
  };
  warned.extend(cds_without_sites(view, cds, selection));
  let cds_blocks = cds_blocks(view, cds, selection);
  let peptide_blocks = peptides
    .as_ref()
    .filter(|peptides| !matches!(peptides, Axis::All))
    .map(|peptides| peptide_blocks(view, &selections.peptide_ids, peptides, selection));
  let codon_blocks = codon_blocks(codon_positions, selection);
  let lookup = BlockLookup::new(&cds_blocks, peptide_blocks.as_deref(), &codon_blocks);
  let narrowing = sites.as_deref().map(|ranges| site_mask(ranges, item.length));
  let mut first_sites = BTreeMap::<(usize, usize), usize>::new();
  let mut buckets = BTreeMap::<(usize, usize, usize), Vec<usize>>::new();
  for (column, key) in selections.keys.iter().enumerate() {
    let Some(key) = key
      .as_ref()
      .filter(|_| narrowing.as_ref().is_none_or(|mask| mask[column]))
    else {
      continue;
    };
    let Some(blocks) = lookup.cds_and_peptide(key) else {
      continue;
    };
    first_sites.entry(blocks).or_insert(column);
    if let Some(codon_block) = lookup.codon(key) {
      buckets
        .entry((blocks.0, blocks.1, codon_block))
        .or_default()
        .push(column);
    }
  }
  buckets
    .into_iter()
    .map(|((cds_block, peptide_block, codon_block), columns)| Draft {
      rule: Some(index),
      kind: DraftKind::Coding,
      order_site: first_sites[&(cds_block, peptide_block)],
      codon_positions: Some(codon_blocks[codon_block].clone()),
      parts: NameParts {
        cds: cds_blocks[cds_block].part.clone(),
        peptide: peptide_blocks
          .as_ref()
          .map_or(Part::None, |blocks| blocks[peptide_block].part.clone()),
        codon: codon_part(&codon_blocks[codon_block]),
      },
      columns,
    })
    .collect()
}

pub(crate) fn columns_draft(index: usize, kind: DraftKind, columns: Vec<usize>) -> Option<Draft> {
  let order_site = *columns.first()?;
  let codon_positions = match kind {
    DraftKind::Noncoding | DraftKind::Automatic => Some(CodonPosition::ALL.into_iter().collect()),
    DraftKind::Coding | DraftKind::Sites | DraftKind::Fallback | DraftKind::Whole => None,
  };
  Some(Draft {
    rule: (!matches!(kind, DraftKind::Automatic | DraftKind::Whole)).then_some(index),
    kind,
    order_site,
    codon_positions,
    parts: NameParts::default(),
    columns,
  })
}

pub(crate) fn site_mask(ranges: &[SiteRange], length: usize) -> Vec<bool> {
  ranges
    .iter()
    .flat_map(|range| range.columns())
    .fold(vec![false; length], |mut mask, column| {
      mask[column] = true;
      mask
    })
}

#[derive(Clone, Debug)]
pub(crate) struct Draft {
  pub(crate) rule: Option<usize>,
  pub(crate) kind: DraftKind,
  pub(crate) order_site: usize,
  pub(crate) codon_positions: Option<BTreeSet<CodonPosition>>,
  pub(crate) parts: NameParts,
  pub(crate) columns: Vec<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DraftKind {
  Coding,
  Noncoding,
  Sites,
  Fallback,
  Automatic,
  Whole,
}

impl DraftKind {
  pub(crate) const fn is_tail(self) -> bool {
    matches!(self, Self::Noncoding | Self::Fallback | Self::Automatic)
  }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct NameParts {
  pub(crate) cds: Part,
  pub(crate) peptide: Part,
  pub(crate) codon: Part,
}

const MAX_NAMED_BLOCK: usize = 3;

fn cds_without_sites(view: &CodingView, axis: &Axis<String>, selection: &Selection) -> Vec<usize> {
  let reached = match axis {
    Axis::All | Axis::Each | Axis::Rest | Axis::EachRest => selection.cds_set(view),
    Axis::Blocks(lists) => lists
      .iter()
      .filter(|list| list.len() >= 2)
      .flatten()
      .filter_map(|label| view.cds_index(label))
      .collect(),
  };
  reached
    .into_iter()
    .filter(|&cds| view.cds()[cds].owned_sites == 0)
    .collect()
}

fn cds_blocks(view: &CodingView, axis: &Axis<String>, selection: &Selection) -> Vec<Block> {
  let cds_set = selection.cds_set(view);
  let single = |cds: usize| {
    let part = view.cds()[cds].label.as_ref().map_or(Part::None, |label| {
      Part::Labels(vec![PartLabel {
        label: label.clone(),
        noun: "CDS",
      }])
    });
    Block::one(Value::Cds(cds), part)
  };
  match axis {
    Axis::All => vec![Block {
      members: cds_set.into_iter().map(Value::Cds).collect(),
      part: Part::None,
    }],
    Axis::Rest => vec![Block {
      members: cds_set.into_iter().map(Value::Cds).collect(),
      part: Part::Text(OTHER_CDS_NAME.to_owned()),
    }],
    Axis::Each | Axis::EachRest => cds_set.into_iter().map(single).collect(),
    Axis::Blocks(lists) => lists
      .iter()
      .map(|list| Block {
        members: list
          .iter()
          .filter_map(|label| view.cds_index(label))
          .map(Value::Cds)
          .collect(),
        part: list_part(list, "CDS"),
      })
      .collect(),
  }
}

fn peptide_blocks(view: &CodingView, peptide_ids: &[String], axis: &Axis<String>, selection: &Selection) -> Vec<Block> {
  let single = |value: Value| {
    let part = match value {
      Value::Peptide(PeptideValue::Label(id)) => Part::Labels(vec![PartLabel {
        label: peptide_ids[id].clone(),
        noun: "peptide",
      }]),
      Value::Peptide(PeptideValue::Outside) | Value::Cds(_) | Value::Codon(_) => {
        Part::Text(PEPTIDE_REST_NAME.to_owned())
      },
    };
    Block::one(value, part)
  };
  let resolved = || selection.set(AxisKind::Peptides).into_iter().flatten().copied();
  match axis {
    Axis::All => vec![Block {
      members: peptide_domain(view, peptide_ids, &selection.cds_set(view)),
      part: Part::None,
    }],
    Axis::Each => peptide_domain(view, peptide_ids, &selection.cds_set(view))
      .into_iter()
      .map(single)
      .collect(),
    Axis::Rest => vec![Block {
      members: resolved().collect(),
      part: Part::Text(PEPTIDE_REST_NAME.to_owned()),
    }],
    Axis::EachRest => resolved().map(single).collect(),
    Axis::Blocks(lists) => lists
      .iter()
      .map(|list| Block {
        members: list
          .iter()
          .filter_map(|label| peptide_index(peptide_ids, label))
          .map(|id| Value::Peptide(PeptideValue::Label(id)))
          .collect(),
        part: list_part(list, "peptide"),
      })
      .collect(),
  }
}

fn codon_blocks(axis: &Axis<CodonPosition>, selection: &Selection) -> Vec<BTreeSet<CodonPosition>> {
  let resolved = || {
    selection
      .set(AxisKind::Codon)
      .into_iter()
      .flatten()
      .filter_map(|value| match value {
        Value::Codon(position) => Some(*position),
        Value::Cds(_) | Value::Peptide(_) => None,
      })
  };
  match axis {
    Axis::All => vec![CodonPosition::ALL.into_iter().collect()],
    Axis::Each => CodonPosition::ALL
      .into_iter()
      .map(|position| BTreeSet::from([position]))
      .collect(),
    Axis::Rest => vec![resolved().collect()],
    Axis::EachRest => resolved().map(|position| BTreeSet::from([position])).collect(),
    Axis::Blocks(lists) => lists.iter().map(|list| list.iter().copied().collect()).collect(),
  }
}

fn list_part(list: &[String], noun: &'static str) -> Part {
  if list.len() > MAX_NAMED_BLOCK {
    return Part::None;
  }
  Part::Labels(
    list
      .iter()
      .map(|label| PartLabel {
        label: label.clone(),
        noun,
      })
      .collect(),
  )
}

fn codon_part(block: &BTreeSet<CodonPosition>) -> Part {
  if block.len() == CodonPosition::ALL.len() {
    Part::None
  } else {
    Part::Text(format!("cp{}", block.iter().join("")))
  }
}

struct BlockLookup {
  cds: BTreeMap<Value, usize>,
  peptides: Option<BTreeMap<Value, usize>>,
  codon: BTreeMap<Value, usize>,
}

impl BlockLookup {
  fn new(cds: &[Block], peptides: Option<&[Block]>, codon: &[BTreeSet<CodonPosition>]) -> Self {
    let index = |blocks: &[Block]| {
      blocks
        .iter()
        .enumerate()
        .flat_map(|(index, block)| block.members.iter().map(move |value| (*value, index)))
        .collect()
    };
    Self {
      cds: index(cds),
      peptides: peptides.map(index),
      codon: codon
        .iter()
        .enumerate()
        .flat_map(|(index, block)| block.iter().map(move |position| (Value::Codon(*position), index)))
        .collect(),
    }
  }

  fn cds_and_peptide(&self, key: &SiteKey) -> Option<(usize, usize)> {
    let cds = *self.cds.get(&key.on(AxisKind::Cds))?;
    let peptide = match &self.peptides {
      None => 0,
      Some(peptides) => *peptides.get(&key.on(AxisKind::Peptides))?,
    };
    Some((cds, peptide))
  }

  fn codon(&self, key: &SiteKey) -> Option<usize> {
    self.codon.get(&key.on(AxisKind::Codon)).copied()
  }
}

struct Block {
  members: Vec<Value>,
  part: Part,
}

impl Block {
  fn one(value: Value, part: Part) -> Self {
    Self {
      members: vec![value],
      part,
    }
  }
}

#[derive(Clone, Debug, Default)]
pub(crate) enum Part {
  #[default]
  None,
  Labels(Vec<PartLabel>),
  Text(String),
}

#[derive(Clone, Debug)]
pub(crate) struct PartLabel {
  pub(crate) label: String,
  pub(crate) noun: &'static str,
}
