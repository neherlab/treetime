use crate::annotation::index::Index;
use crate::annotation::model::{Cds, Note, NoteKind, Peptide, PeptideLink, RejectedCds, Span, Strand};
use crate::annotation::rows::{Row, RowKind, group_rows_by_id};
use crate::annotation::segments::{RowSpan, order_pieces};
use itertools::Itertools;
use treetime_utils::o;

pub(super) fn attach_peptides(
  rows: &[Row],
  mut cds: Vec<Cds>,
  rejected: &[RejectedCds],
  index: &Index<'_>,
) -> (Vec<Cds>, Vec<Note>) {
  let groups = group_rows_by_id(rows.iter().filter(|row| row.kind == RowKind::Peptide));
  let attachments = groups
    .iter()
    .map(|group| attach(group, &cds, rejected, index))
    .collect_vec();
  let labelled = label_attachments(&groups, attachments, &cds);

  let mut notes = vec![];
  for (group, labelled) in groups.iter().zip(labelled) {
    let first = group[0];
    match labelled {
      Ok((attachment, label)) => {
        if attachment.link == PeptideLink::Containment {
          notes.push(Note {
            kind: NoteKind::PeptideAttached,
            line: first.line,
            subject: Some(label.clone()),
            text: format!(
              "attached to CDS '{}', the only CDS that contains it in frame",
              cds[attachment.cds].label
            ),
          });
        }
        cds[attachment.cds].peptides.push(Peptide {
          label,
          id: first.attrs.id(),
          segments: attachment.spans,
          link: attachment.link,
          lines: group.iter().map(|row| row.line).collect(),
        });
      },
      Err(reason) => notes.push(Note {
        kind: NoteKind::PeptideRejected,
        line: first.line,
        subject: first.attrs.name(),
        text: reason,
      }),
    }
  }
  (cds, notes)
}

fn attach(group: &[&Row], cds: &[Cds], rejected: &[RejectedCds], index: &Index<'_>) -> Result<Attachment, String> {
  let parents = group.iter().flat_map(|row| row.attrs.parents()).unique().collect_vec();
  match parents.as_slice() {
    [] => attach_by_containment(group, cds, index),
    [parent] => {
      let Some(parent_cds) = cds.iter().position(|cds| cds.id.as_deref() == Some(parent.as_str())) else {
        let left_out = rejected.iter().find(|cds| cds.id.as_deref() == Some(parent.as_str()));
        return Err(left_out.map_or_else(
          || format!("its parent '{parent}' is not a CDS of the file"),
          |cds| {
            format!(
              "its parent CDS '{}' is left out",
              cds.label.as_deref().unwrap_or(parent)
            )
          },
        ));
      };
      fit(group, &cds[parent_cds], index).map(|spans| Attachment {
        cds: parent_cds,
        spans,
        link: PeptideLink::Parent,
      })
    },
    parents => Err(format!(
      "it has {} parents ({}), and a peptide belongs to one CDS",
      parents.len(),
      parents.iter().map(|parent| format!("'{parent}'")).join(", ")
    )),
  }
}

fn attach_by_containment(group: &[&Row], cds: &[Cds], index: &Index<'_>) -> Result<Attachment, String> {
  if let Some(row) = group.iter().find(|row| row.strand.is_none()) {
    return Err(format!(
      "it has no Parent and strand '.' on line {}, so the file gives no strand to match a CDS; write '+' or '-' in \
       column 7, or add a Parent that names its CDS",
      row.line
    ));
  }
  #[cfg_attr(
    dylint_lib = "custom",
    expect(
      result_defaulted,
      reason = "a failed fit excludes one candidate; the attachment diagnostic depends on the number of matches"
    )
  )]
  let candidates = cds
    .iter()
    .enumerate()
    .filter_map(|(position, candidate)| fit(group, candidate, index).ok().map(|spans| (position, spans)))
    .collect_vec();
  match candidates.as_slice() {
    [(position, spans)] => Ok(Attachment {
      cds: *position,
      spans: spans.clone(),
      link: PeptideLink::Containment,
    }),
    [] => Err(o!("it has no Parent, and no CDS contains it in frame")),
    candidates => Err(format!(
      "it has no Parent, and {} CDSs contain it in frame ({}), so the file does not tell its parent",
      candidates.len(),
      candidates
        .iter()
        .map(|(position, _)| format!("'{}'", cds[*position].label))
        .join(", ")
    )),
  }
}

fn fit(group: &[&Row], cds: &Cds, index: &Index<'_>) -> Result<Vec<Span>, String> {
  let label = &cds.label;
  if let Some(row) = group.iter().find(|row| row.sequence != cds.sequence) {
    return Err(format!(
      "it lies on sequence '{}', and CDS '{label}' on sequence '{}'",
      row.sequence, cds.sequence
    ));
  }
  if let Some(strand) = group
    .iter()
    .find_map(|row| row.strand.filter(|strand| *strand != cds.strand))
  {
    return Err(format!(
      "its strand '{}' differs from the strand '{}' of CDS '{label}'",
      strand.symbol(),
      cds.strand.symbol()
    ));
  }

  let spans = group
    .iter()
    .map(|row| RowSpan {
      start: row.start,
      end: row.end,
      line: row.line,
    })
    .collect_vec();
  let pieces = order_pieces(&spans, cds.strand, index.region(&cds.sequence)).map_err(|rejection| rejection.reason)?;
  let spans = pieces
    .iter()
    .map(|piece| Span {
      start: piece.start,
      end: piece.end,
      line: piece.line,
    })
    .collect_vec();

  if let Some(span) = spans.iter().find(|span| !inside_coding_sites(cds, span)) {
    return Err(format!(
      "its row on line {} ({}..{}) lies outside the coding sites of CDS '{label}'",
      span.line, span.start, span.end
    ));
  }
  let first_site = spans.first().map(|span| match cds.strand {
    Strand::Forward => span.start,
    Strand::Reverse => span.end,
  });
  if let Some(site) = first_site.filter(|site| !is_codon_start(cds, *site)) {
    return Err(format!(
      "its first base {site} is not the first base of a codon of CDS '{label}'"
    ));
  }
  Ok(spans)
}

fn inside_coding_sites(cds: &Cds, span: &Span) -> bool {
  cds
    .segments
    .iter()
    .map(|segment| (segment.start, segment.end))
    .sorted()
    .coalesce(|before, after| {
      if after.0 <= before.1 + 1 {
        Ok((before.0, before.1.max(after.1)))
      } else {
        Err((before, after))
      }
    })
    .any(|(start, end)| start <= span.start && span.end <= end)
}

fn is_codon_start(cds: &Cds, site: usize) -> bool {
  let first_phase = cds.segments.first().map_or(0, |segment| segment.phase.offset());
  cds
    .segments
    .iter()
    .scan(0, |length_before, segment| {
      let offset_of_start = *length_before;
      *length_before += segment.length();
      Some((offset_of_start, segment))
    })
    .filter(|(_, segment)| segment.start <= site && site <= segment.end)
    .any(|(offset_of_start, segment)| {
      let offset = offset_of_start
        + match cds.strand {
          Strand::Forward => site - segment.start,
          Strand::Reverse => segment.end - site,
        };
      offset >= first_phase && (offset - first_phase).is_multiple_of(3)
    })
}

fn label_attachments(
  groups: &[Vec<&Row>],
  attachments: Vec<Result<Attachment, String>>,
  cds: &[Cds],
) -> Vec<Result<(Attachment, String), String>> {
  let named = attachments
    .into_iter()
    .zip(groups)
    .map(|(attachment, group)| -> Result<_, String> {
      let attachment = attachment?;
      let name = group[0].attrs.name().ok_or_else(|| {
        format!(
          "it has no name attribute and no ID; add a Name or an ID attribute to the peptide of CDS '{}'",
          cds[attachment.cds].label
        )
      })?;
      Ok((attachment, name, group[0].attrs.id()))
    })
    .collect_vec();
  let name_counts = named
    .iter()
    .flatten()
    .map(|(attachment, name, _)| (attachment.cds, name.clone()))
    .counts();

  let labelled = named
    .into_iter()
    .map(|entry| -> Result<_, String> {
      let (attachment, name, id) = entry?;
      let count = name_counts[&(attachment.cds, name.clone())];
      if count == 1 {
        return Ok((attachment, name));
      }
      let id = id.ok_or_else(|| {
        format!(
          "the name '{name}' names {count} peptides of CDS '{}', and this peptide has no ID; add an ID attribute that \
           tells the peptides apart",
          cds[attachment.cds].label
        )
      })?;
      Ok((attachment, id))
    })
    .collect_vec();
  let label_counts = labelled
    .iter()
    .flatten()
    .map(|(attachment, label)| (attachment.cds, label.clone()))
    .counts();

  labelled
    .into_iter()
    .map(|entry| {
      let (attachment, label) = entry?;
      let count = label_counts[&(attachment.cds, label.clone())];
      if count > 1 {
        return Err(format!(
          "the label '{label}' names {count} peptides of CDS '{}'; give the peptides distinct names or IDs",
          cds[attachment.cds].label
        ));
      }
      Ok((attachment, label))
    })
    .collect()
}

#[derive(Clone, Debug)]
struct Attachment {
  cds: usize,
  spans: Vec<Span>,
  link: PeptideLink,
}
