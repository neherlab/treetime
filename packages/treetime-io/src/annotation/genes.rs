use crate::annotation::index::Index;
use crate::annotation::model::{Gene, GeneLinkKind, Note, NoteKind, Strand};
use crate::annotation::rows::{Row, RowKind, group_rows_by_id};
use crate::annotation::segments::Rejection;
use itertools::Itertools;
use std::collections::{BTreeMap, BTreeSet};
use treetime_utils::o;

const STRAND_FIX: &str = "write '+' or '-' in column 7";

pub(super) struct GeneIndex<'a> {
  groups: Vec<Vec<&'a Row>>,
  labels: Vec<Option<String>>,
  by_id: BTreeMap<String, usize>,
  by_name: BTreeMap<GeneName, BTreeSet<usize>>,
}

impl<'a> GeneIndex<'a> {
  pub(super) fn new(rows: &'a [Row]) -> Self {
    let groups = group_rows_by_id(rows.iter().filter(|row| row.kind == RowKind::Gene));
    let names = groups.iter().map(|group| group[0].attrs.name()).collect_vec();
    let name_counts = names.iter().flatten().counts();
    let labels = groups
      .iter()
      .zip(&names)
      .map(|(group, name)| match name {
        Some(name) if name_counts[name] > 1 => group[0].attrs.id().or_else(|| Some(name.clone())),
        name => name.clone(),
      })
      .collect_vec();
    let by_id = groups
      .iter()
      .enumerate()
      .filter_map(|(gene, group)| group[0].attrs.id().map(|id| (id, gene)))
      .collect();
    let by_name = groups
      .iter()
      .enumerate()
      .flat_map(|(gene, group)| {
        gene_names(group[0]).into_iter().map(move |name| {
          (
            GeneName {
              sequence: group[0].sequence.clone(),
              name,
            },
            gene,
          )
        })
      })
      .fold(
        BTreeMap::<GeneName, BTreeSet<usize>>::new(),
        |mut by_name, (name, gene)| {
          by_name.entry(name).or_default().insert(gene);
          by_name
        },
      );
    Self {
      groups,
      labels,
      by_id,
      by_name,
    }
  }

  pub(super) fn groups(&self) -> &[Vec<&'a Row>] {
    &self.groups
  }

  pub(super) fn label(&self, gene: usize) -> Option<&str> {
    self.labels[gene].as_deref()
  }

  pub(super) fn genes(&self) -> Vec<Gene> {
    self
      .groups
      .iter()
      .zip(&self.labels)
      .map(|(group, label)| {
        let first = group[0];
        let strands = group.iter().map(|row| row.strand).unique().collect_vec();
        Gene {
          label: label.clone(),
          id: first.attrs.id(),
          sequence: first.sequence.clone(),
          strand: if let [strand] = strands.as_slice() {
            *strand
          } else {
            None
          },
          start: group.iter().map(|row| row.start).min().unwrap_or(first.start),
          end: group.iter().map(|row| row.end).max().unwrap_or(first.end),
          biotype: gene_biotype(first).map(ToOwned::to_owned),
          pseudo: group.iter().any(|row| row.attrs.is_true("pseudo")),
          lines: group.iter().map(|row| row.line).collect(),
        }
      })
      .collect()
  }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct GeneName {
  sequence: String,
  name: String,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct LinkedGene {
  pub(super) gene: usize,
  pub(super) kind: GeneLinkKind,
}

pub(super) fn link_gene(rows: &[&Row], index: &Index<'_>) -> Option<LinkedGene> {
  let genes = parent_genes(rows, index);
  if let [gene] = genes.iter().copied().collect_vec().as_slice() {
    return Some(LinkedGene {
      gene: *gene,
      kind: GeneLinkKind::Parent,
    });
  }
  if !genes.is_empty() {
    return None;
  }
  let name = rows
    .iter()
    .find_map(|row| row.attrs.text("gene").or_else(|| row.attrs.text("gene_name")))?;
  let named = index.genes.by_name.get(&GeneName {
    sequence: rows.first()?.sequence.clone(),
    name: name.to_owned(),
  })?;
  let named = named.iter().copied().collect_vec();
  let [gene] = named.as_slice() else {
    return None;
  };
  Some(LinkedGene {
    gene: *gene,
    kind: GeneLinkKind::Name,
  })
}

pub(super) fn parent_genes(rows: &[&Row], index: &Index<'_>) -> BTreeSet<usize> {
  let parents = rows.iter().flat_map(|row| row.attrs.parents()).unique().collect_vec();
  let mut visited = BTreeSet::new();
  parents
    .iter()
    .flat_map(|parent| genes_of_feature(parent, index, &mut visited))
    .collect()
}

pub(super) fn parent_strand(rows: &[&Row], index: &Index<'_>) -> Result<ParentStrand, Rejection> {
  let parents = rows.iter().flat_map(|row| row.attrs.parents()).unique().collect_vec();
  match parents.as_slice() {
    [] => Err(Rejection::new("strand '.' and no parent", STRAND_FIX)),
    [parent] => {
      let mut visited = BTreeSet::new();
      feature_strand(parent, index, &mut visited).ok_or_else(|| {
        Rejection::new(
          format!("strand '.' and its parent '{parent}' has no strand '+' or '-'"),
          STRAND_FIX,
        )
      })
    },
    parents => Err(Rejection::new(
      format!(
        "strand '.' and {} parents ({}), so no single parent gives the strand",
        parents.len(),
        parents.iter().map(|parent| format!("'{parent}'")).join(", ")
      ),
      STRAND_FIX,
    )),
  }
}

#[derive(Clone, Debug)]
pub(super) struct ParentStrand {
  pub(super) strand: Strand,
  pub(super) parent: String,
}

pub(super) fn gene_check(group: &[&Row]) -> Result<(), String> {
  let first = group[0];
  if group.iter().any(|row| row.attrs.is_true("pseudo")) {
    return Err(o!("the gene has pseudo=true"));
  }
  if let Some(biotype) = gene_biotype(first).filter(|biotype| *biotype != "protein_coding") {
    return Err(format!("the gene has biotype '{biotype}', not 'protein_coding'"));
  }
  if group.len() > 1 {
    return Err(format!(
      "the gene has {} rows, and only CDS rows describe a spliced coding sequence",
      group.len()
    ));
  }
  if first.strand.is_none() {
    return Err(o!("the gene has strand '.', so its reading direction is unknown"));
  }
  if let Some(exception) = first.attrs.text("exception") {
    return Err(format!("the gene has the exception '{exception}'"));
  }
  if !first.length().is_multiple_of(3) {
    return Err(format!("the gene length {} is not divisible by 3", first.length()));
  }
  Ok(())
}

pub(super) fn genes_without_cds(
  index: &Index<'_>,
  linked: &BTreeSet<usize>,
  cds_sequences: &BTreeSet<&str>,
) -> Vec<Note> {
  index
    .genes
    .groups()
    .iter()
    .enumerate()
    .filter(|(gene, group)| !linked.contains(gene) && cds_sequences.contains(group[0].sequence.as_str()))
    .map(|(gene, group)| Note {
      kind: NoteKind::GeneWithoutCds,
      line: group[0].line,
      subject: index.genes.label(gene).map(ToOwned::to_owned),
      text: gene_biotype(group[0]).map_or_else(|| o!("no biotype"), |biotype| format!("biotype '{biotype}'")),
    })
    .collect()
}

fn gene_biotype(row: &Row) -> Option<&str> {
  row.attrs.text("gene_biotype").or_else(|| row.attrs.text("biotype"))
}

fn gene_names(row: &Row) -> BTreeSet<String> {
  [
    row.attrs.name().as_deref(),
    row.attrs.text("Name"),
    row.attrs.text("gene"),
    row.attrs.text("gene_name"),
  ]
  .into_iter()
  .flatten()
  .map(ToOwned::to_owned)
  .collect()
}

fn genes_of_feature(id: &str, index: &Index<'_>, visited: &mut BTreeSet<String>) -> BTreeSet<usize> {
  if let Some(&gene) = index.genes.by_id.get(id) {
    return BTreeSet::from([gene]);
  }
  if !visited.insert(id.to_owned()) {
    return BTreeSet::new();
  }
  index
    .feature(id)
    .iter()
    .filter(|row| row.kind == RowKind::Transcript)
    .flat_map(|row| row.attrs.parents())
    .collect_vec()
    .into_iter()
    .flat_map(|parent| genes_of_feature(&parent, index, visited))
    .collect()
}

fn feature_strand(id: &str, index: &Index<'_>, visited: &mut BTreeSet<String>) -> Option<ParentStrand> {
  if !visited.insert(id.to_owned()) {
    return None;
  }
  let rows = index.feature(id);
  let strands = rows.iter().map(|row| row.strand).unique().collect_vec();
  match strands.as_slice() {
    [Some(strand)] => Some(ParentStrand {
      strand: *strand,
      parent: id.to_owned(),
    }),
    [None] if rows.iter().all(|row| row.kind == RowKind::Transcript) => {
      let parents = rows.iter().flat_map(|row| row.attrs.parents()).unique().collect_vec();
      let [parent] = parents.as_slice() else {
        return None;
      };
      feature_strand(parent, index, visited)
    },
    _ => None,
  }
}
