use crate::annotation::cds::{assemble_cds, cds_drafts, cds_sequences};
use crate::annotation::genes::{genes_without_cds, parent_genes};
use crate::annotation::index::Index;
use crate::annotation::model::{Annotation, SequenceRegion};
use crate::annotation::peptides::attach_peptides;
use crate::annotation::rows::{Row, Rows, read_rows};
use eyre::{Report, WrapErr};
use std::io::Read;
use std::path::Path;
use treetime_utils::io::file::read_file_with;

pub fn annotation_read_file(filepath: impl AsRef<Path>) -> Result<Annotation, Report> {
  read_file_with(filepath, annotation_read)
}

pub fn annotation_read(mut reader: impl Read) -> Result<Annotation, Report> {
  let mut contents = String::new();
  reader.read_to_string(&mut contents).wrap_err("When reading GFF3")?;
  annotation_parse(&contents).wrap_err("When reading GFF3")
}

pub fn annotation_parse(contents: &str) -> Result<Annotation, Report> {
  let Rows { directives, rows } = read_rows(contents)?;
  let sequences = sequence_regions(directives, &rows);
  let (cds, rejected, genes, mut notes) = {
    let index = Index::new(&sequences, &rows);
    let (drafts, mut notes) = cds_drafts(&rows, &index);
    let assembled = assemble_cds(&drafts, &index);
    notes.extend(assembled.notes);
    let linked = drafts
      .iter()
      .flat_map(|draft| {
        let mut genes = parent_genes(&draft.rows, &index);
        genes.extend(draft.gene.map(|linked| linked.gene));
        genes
      })
      .collect();
    notes.extend(genes_without_cds(&index, &linked, &cds_sequences(&rows)));
    let (cds, peptide_notes) = attach_peptides(&rows, assembled.cds, &assembled.rejected, &index);
    notes.extend(peptide_notes);
    (cds, assembled.rejected, index.genes.genes(), notes)
  };
  notes.sort_by_key(|note| (note.line, note.kind));
  Ok(Annotation {
    sequences,
    cds,
    rejected,
    genes,
    notes,
  })
}

fn sequence_regions(directives: Vec<SequenceRegion>, rows: &[Row]) -> Vec<SequenceRegion> {
  let mut sequences = directives
    .into_iter()
    .fold(vec![], |mut sequences: Vec<SequenceRegion>, region| {
      if !sequences.iter().any(|known| known.id == region.id) {
        sequences.push(region);
      }
      sequences
    });
  for row in rows.iter().filter(|row| row.is_circular_region()) {
    if let Some(known) = sequences.iter_mut().find(|known| known.id == row.sequence) {
      known.circular = true;
    }
  }
  sequences
}
