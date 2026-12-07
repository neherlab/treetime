use crate::annotation::model::{Note, NoteKind};
use std::collections::BTreeMap;

pub fn note_lines(file: &str, notes: &[Note]) -> Vec<NoteLine> {
  notes
    .iter()
    .fold(BTreeMap::<NoteKind, Vec<&Note>>::new(), |mut by_kind, note| {
      by_kind.entry(note.kind).or_default().push(note);
      by_kind
    })
    .into_iter()
    .filter_map(|(kind, notes)| {
      let first = notes.first()?;
      let count = notes.len();
      let phrase = kind_phrase(kind);
      let noun = if count == 1 { phrase.one } else { phrase.many };
      let predicate = phrase.predicate;
      let subject = first.subject.as_ref().map_or_else(
        || format!("line {}", first.line),
        |subject| format!("'{subject}' (line {})", first.line),
      );
      Some(NoteLine {
        kind,
        count,
        text: format!("{file}: {count} {noun} {predicate}, first {subject}: {}", first.text),
      })
    })
    .collect()
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NoteLine {
  pub kind: NoteKind,
  pub count: usize,
  pub text: String,
}

const fn kind_phrase(kind: NoteKind) -> Phrase {
  match kind {
    NoteKind::CdsFromGene => Phrase {
      one: "CDS",
      many: "CDSs",
      predicate: "made from gene rows (the sequence has no CDS rows)",
    },
    NoteKind::GeneNotConverted => Phrase {
      one: "gene",
      many: "genes",
      predicate: "not made into CDSs (the sequence has no CDS rows)",
    },
    NoteKind::GeneWithoutCds => Phrase {
      one: "gene",
      many: "genes",
      predicate: "without CDS, read as non-coding",
    },
    NoteKind::PhaseDerived => Phrase {
      one: "CDS segment",
      many: "CDS segments",
      predicate: "with phase '.' read with the phase from the lengths",
    },
    NoteKind::PhaseAssumed0 => Phrase {
      one: "CDS",
      many: "CDSs",
      predicate: "with phase '.' on the first segment read with phase 0",
    },
    NoteKind::StrandFromParent => Phrase {
      one: "CDS",
      many: "CDSs",
      predicate: "with strand '.' read with the strand of the parent",
    },
    NoteKind::CdsRejected => Phrase {
      one: "CDS",
      many: "CDSs",
      predicate: "left out",
    },
    NoteKind::PeptideAttached => Phrase {
      one: "peptide",
      many: "peptides",
      predicate: "without Parent attached by containment",
    },
    NoteKind::PeptideRejected => Phrase {
      one: "peptide",
      many: "peptides",
      predicate: "left out",
    },
  }
}

struct Phrase {
  one: &'static str,
  many: &'static str,
  predicate: &'static str,
}
