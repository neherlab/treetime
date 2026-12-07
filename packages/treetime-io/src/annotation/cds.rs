use crate::annotation::genes::{LinkedGene, gene_check, link_gene, parent_strand};
use crate::annotation::index::Index;
use crate::annotation::model::{
  Cds, CdsOrigin, Exception, ExceptionKind, GeneLink, GeneLinkKind, Note, NoteKind, PartialEnds, Phase, PhaseSource,
  RejectedCds, Segment, Strand, StrandSource,
};
use crate::annotation::rows::{Row, RowKind, group_rows_by_id};
use crate::annotation::segments::{Piece, Rejection, RowSpan, order_pieces};
use itertools::Itertools;
use std::collections::BTreeSet;
use treetime_utils::o;

pub(super) fn cds_drafts<'a>(rows: &'a [Row], index: &Index<'a>) -> (Vec<Draft<'a>>, Vec<Note>) {
  let cds_sequences = cds_sequences(rows);
  let mut notes = vec![];
  let mut drafts = group_rows_by_id(rows.iter().filter(|row| row.kind == RowKind::Cds))
    .into_iter()
    .map(|rows| Draft {
      gene: link_gene(&rows, index),
      rows,
      origin: CdsOrigin::CdsRows,
    })
    .collect_vec();

  for (gene, group) in index.genes.groups().iter().enumerate() {
    let first = group[0];
    if cds_sequences.contains(first.sequence.as_str()) {
      continue;
    }
    match gene_check(group) {
      Ok(()) => drafts.push(Draft {
        rows: group.clone(),
        origin: CdsOrigin::GeneRow,
        gene: Some(LinkedGene {
          gene,
          kind: GeneLinkKind::GeneRow,
        }),
      }),
      Err(reason) => notes.push(Note {
        kind: NoteKind::GeneNotConverted,
        line: first.line,
        subject: index.genes.label(gene).map(ToOwned::to_owned),
        text: reason,
      }),
    }
  }

  drafts.sort_by_key(|draft| draft.rows[0].line);
  (drafts, notes)
}

pub(super) fn cds_sequences(rows: &[Row]) -> BTreeSet<&str> {
  rows
    .iter()
    .filter(|row| row.kind == RowKind::Cds)
    .map(|row| row.sequence.as_str())
    .collect()
}

#[derive(Clone, Debug)]
pub(super) struct Draft<'a> {
  pub(super) rows: Vec<&'a Row>,
  pub(super) origin: CdsOrigin,
  pub(super) gene: Option<LinkedGene>,
}

impl Draft<'_> {
  fn name(&self) -> Option<String> {
    self.rows[0].attrs.name()
  }

  fn lines(&self) -> Vec<usize> {
    self.rows.iter().map(|row| row.line).collect()
  }
}

pub(super) fn assemble_cds(drafts: &[Draft<'_>], index: &Index<'_>) -> Assembled {
  let mut assembled = Assembled::default();
  for (draft, label) in drafts.iter().zip(draft_labels(drafts)) {
    let (label, built) = match label {
      Ok(label) => {
        let built = build_cds(draft, &label, index);
        (Some(label), built)
      },
      Err(rejection) => (draft.name(), Err(rejection)),
    };
    match built {
      Ok((cds, notes)) => {
        assembled.cds.push(cds);
        assembled.notes.extend(notes);
      },
      Err(rejection) => {
        assembled.notes.push(Note {
          kind: NoteKind::CdsRejected,
          line: draft.rows[0].line,
          subject: label.clone(),
          text: rejection.text(),
        });
        assembled.rejected.push(RejectedCds {
          label,
          id: draft.rows[0].attrs.id(),
          sequence: draft.rows[0].sequence.clone(),
          origin: draft.origin,
          lines: draft.lines(),
          reason: rejection.reason,
          fix: rejection.fix,
        });
      },
    }
  }
  assembled
}

#[derive(Clone, Debug, Default)]
pub(super) struct Assembled {
  pub(super) cds: Vec<Cds>,
  pub(super) rejected: Vec<RejectedCds>,
  pub(super) notes: Vec<Note>,
}

fn draft_labels(drafts: &[Draft<'_>]) -> Vec<Result<String, Rejection>> {
  let names = drafts.iter().map(Draft::name).collect_vec();
  let name_counts = names.iter().flatten().counts();
  let labels = drafts
    .iter()
    .zip(&names)
    .map(|(draft, name)| match name {
      None => Err(Rejection::new(
        "the CDS has no name attribute and no ID",
        "add a Name or an ID attribute",
      )),
      Some(name) if name_counts[name] == 1 => Ok(name.clone()),
      Some(name) => draft.rows[0].attrs.id().ok_or_else(|| {
        Rejection::new(
          format!(
            "the name '{name}' names {} CDSs, and this CDS has no ID",
            name_counts[name]
          ),
          "add an ID attribute that tells the CDSs apart",
        )
      }),
    })
    .collect_vec();
  let label_counts = labels.iter().flatten().counts();
  labels
    .iter()
    .map(|label| match label {
      Ok(label) if label_counts[label] > 1 => Err(Rejection::new(
        format!("the label '{label}' names {} CDSs", label_counts[label]),
        "give the CDSs distinct names or IDs",
      )),
      label => label.clone(),
    })
    .collect()
}

fn build_cds(draft: &Draft<'_>, label: &str, index: &Index<'_>) -> Result<(Cds, Vec<Note>), Rejection> {
  let rows = &draft.rows;
  let sequence = one_sequence(rows)?;
  let mut notes = vec![];
  let (strand, strand_source) = cds_strand(rows, index)?;
  if let Some(parent) = &strand_source {
    notes.push(Note {
      kind: NoteKind::StrandFromParent,
      line: rows[0].line,
      subject: Some(label.to_owned()),
      text: format!("strand '{}' from the parent '{parent}'", strand.symbol()),
    });
  }
  if draft.origin == CdsOrigin::GeneRow {
    notes.push(Note {
      kind: NoteKind::CdsFromGene,
      line: rows[0].line,
      subject: Some(label.to_owned()),
      text: format!("strand '{}' and phase 0 from the gene row", strand.symbol()),
    });
  }

  let spans = rows
    .iter()
    .map(|row| RowSpan {
      start: row.start,
      end: row.end,
      line: row.line,
    })
    .collect_vec();
  if index.is_circular_without_region(&sequence) {
    return Err(Rejection::new(
      format!(
        "sequence '{sequence}' is marked circular (Is_circular=true) and has no ##sequence-region line, so the \
         length that places its origin is unknown"
      ),
      format!("add the line '##sequence-region {sequence} 1 <length>'"),
    ));
  }
  let pieces = order_pieces(&spans, strand, index.region(&sequence))?;
  let partial = partial_ends(rows, &pieces, strand);
  let segments = cds_segments(draft, &pieces, partial, label, &mut notes)?;
  check_coding_length(&segments, partial)?;

  let cds = Cds {
    id: rows[0].attrs.id(),
    sequence,
    strand,
    strand_source: if strand_source.is_some() {
      StrandSource::Parent
    } else {
      StrandSource::File
    },
    segments,
    partial,
    exceptions: cds_exceptions(rows),
    gene: draft.gene.and_then(|linked| {
      index.genes.label(linked.gene).map(|gene| GeneLink {
        gene: gene.to_owned(),
        kind: linked.kind,
      })
    }),
    peptides: vec![],
    origin: draft.origin,
    lines: draft.lines(),
    label: label.to_owned(),
  };
  Ok((cds, notes))
}

fn one_sequence(rows: &[&Row]) -> Result<String, Rejection> {
  let sequences = rows.iter().map(|row| row.sequence.as_str()).unique().collect_vec();
  match sequences.as_slice() {
    [sequence] => Ok((*sequence).to_owned()),
    sequences => Err(Rejection::new(
      format!(
        "its rows lie on {} sequences ({})",
        sequences.len(),
        sequences.iter().map(|sequence| format!("'{sequence}'")).join(", ")
      ),
      "give every row of the CDS the ID of its sequence in column 1",
    )),
  }
}

fn cds_strand(rows: &[&Row], index: &Index<'_>) -> Result<(Strand, Option<String>), Rejection> {
  let strands = rows.iter().map(|row| row.strand).unique().sorted().collect_vec();
  match strands.as_slice() {
    [Some(strand)] => Ok((*strand, None)),
    [None] => parent_strand(rows, index).map(|parent| (parent.strand, Some(parent.parent))),
    strands => Err(Rejection::new(
      format!(
        "its rows mix the strands {}",
        strands
          .iter()
          .map(|strand| format!("'{}'", strand.map_or(".", Strand::symbol)))
          .join(" and ")
      ),
      "write one strand '+' or '-' on every row of the CDS",
    )),
  }
}

fn partial_ends(rows: &[&Row], pieces: &[Piece], strand: Strand) -> PartialEnds {
  let partial = rows.iter().any(|row| row.attrs.is_true("partial"));
  let (five_prime_range, three_prime_range) = match strand {
    Strand::Forward => ("start_range", "end_range"),
    Strand::Reverse => ("end_range", "start_range"),
  };
  PartialEnds {
    five_prime: partial
      && pieces
        .first()
        .is_some_and(|piece| rows[piece.row].attrs.has(five_prime_range)),
    three_prime: partial
      && pieces
        .last()
        .is_some_and(|piece| rows[piece.row].attrs.has(three_prime_range)),
  }
}

fn cds_segments(
  draft: &Draft<'_>,
  pieces: &[Piece],
  partial: PartialEnds,
  label: &str,
  notes: &mut Vec<Note>,
) -> Result<Vec<Segment>, Rejection> {
  let rows = &draft.rows;
  let Some((first, rest)) = pieces.split_first() else {
    return Err(Rejection::new("the CDS has no rows", "add CDS rows"));
  };
  let (first_phase, first_source) = match rows[first.row].phase {
    Some(phase) => (phase, PhaseSource::File),
    None if partial.five_prime => {
      return Err(Rejection::new(
        "phase '.' on the first segment of a CDS that is partial at its 5' end, so the file leaves its reading frame open",
        "write the phase of the first segment in column 8",
      ));
    },
    None => {
      if draft.origin == CdsOrigin::CdsRows {
        notes.push(Note {
          kind: NoteKind::PhaseAssumed0,
          line: first.line,
          subject: Some(label.to_owned()),
          text: o!("phase 0, because a CDS that is complete at its 5' end starts with its start codon"),
        });
      }
      (Phase::Zero, PhaseSource::Assumed)
    },
  };

  let mut segments = vec![segment(first, first_phase, first_source)];
  let mut length_before = piece_length(first);
  for piece in rest {
    let derived = Phase::from_offset(3 - (length_before + 3 - first_phase.offset()) % 3);
    let (phase, source) = match rows[piece.row].phase {
      _ if !piece.first_of_row => (derived, PhaseSource::Derived),
      Some(given) if given == derived => (given, PhaseSource::File),
      Some(given) => {
        return Err(Rejection::new(
          format!(
            "phase {} on line {} contradicts phase {} from the lengths of the segments before it",
            given.offset(),
            piece.line,
            derived.offset()
          ),
          "correct the phase or the coordinates",
        ));
      },
      None => {
        notes.push(Note {
          kind: NoteKind::PhaseDerived,
          line: piece.line,
          subject: Some(label.to_owned()),
          text: format!("phase {} from the lengths of the segments before it", derived.offset()),
        });
        (derived, PhaseSource::Derived)
      },
    };
    segments.push(segment(piece, phase, source));
    length_before += piece_length(piece);
  }
  Ok(segments)
}

fn segment(piece: &Piece, phase: Phase, phase_source: PhaseSource) -> Segment {
  Segment {
    start: piece.start,
    end: piece.end,
    phase,
    phase_source,
    line: piece.line,
  }
}

const fn piece_length(piece: &Piece) -> usize {
  piece.end - piece.start + 1
}

fn check_coding_length(segments: &[Segment], partial: PartialEnds) -> Result<(), Rejection> {
  if partial.three_prime {
    return Ok(());
  }
  let total = segments.iter().map(Segment::length).sum::<usize>();
  let first_phase = segments.first().map_or(0, |segment| segment.phase.offset());
  let coding = total.checked_sub(first_phase).filter(|coding| coding.is_multiple_of(3));
  if coding.is_some() {
    return Ok(());
  }
  let after_phase = if first_phase == 0 {
    String::new()
  } else {
    format!(" after the first phase {first_phase}")
  };
  Err(Rejection::new(
    format!("the coding length {total}{after_phase} is not divisible by 3"),
    "correct the coordinates, or mark a CDS that ends inside a codon as partial at its 3' end (partial=true, and \
     end_range on its 3' row, start_range on the minus strand)",
  ))
}

fn cds_exceptions(rows: &[&Row]) -> Vec<Exception> {
  rows
    .iter()
    .flat_map(|row| {
      [
        (ExceptionKind::Exception, "exception"),
        (ExceptionKind::TranslExcept, "transl_except"),
      ]
      .into_iter()
      .flat_map(|(kind, tag)| {
        row.attrs.texts(tag).iter().map(move |value| Exception {
          kind,
          value: value.clone(),
        })
      })
    })
    .unique()
    .collect()
}
