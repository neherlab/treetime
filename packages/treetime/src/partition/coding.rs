use crate::partition::resolve::AlignmentLabel;
use crate::partition::resolve_error::{ResolveError, ResolveErrorKind};
use crate::partition::rules::CodonPosition;
use itertools::Itertools;
use std::cmp::Reverse;
use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use treetime_io::annotation::model::{Annotation, Cds, Peptide, Segment, SequenceRegion, Strand};
use treetime_utils::fmt::string::counted;

pub fn coding_view(
  annotation: &Annotation,
  file: &str,
  length: usize,
  alignment: &AlignmentLabel,
) -> Result<CodingView, ResolveError> {
  check_annotation(annotation, file, length, alignment)?;
  let mut sites: Vec<Option<SiteCoding>> = vec![None; length];
  for cds in ranked_cds(&annotation.cds) {
    let Ranked { index, item } = cds;
    for segment in &item.segments {
      for site in segment.start..=segment.end {
        let slot = &mut sites[site - 1];
        if slot.is_none() {
          *slot = Some(SiteCoding {
            cds: index,
            peptide: None,
            codon_position: codon_position(item.strand, segment, site),
          });
        }
      }
    }
  }
  for (cds, item) in annotation.cds.iter().enumerate() {
    for Ranked { index, item: peptide } in ranked_peptides(&item.peptides) {
      for span in &peptide.segments {
        for site in span.start..=span.end {
          if let Some(coding) = sites[site - 1]
            .as_mut()
            .filter(|coding| coding.cds == cds && coding.peptide.is_none())
          {
            coding.peptide = Some(index);
          }
        }
      }
    }
  }
  Ok(CodingView {
    cds: annotation
      .cds
      .iter()
      .enumerate()
      .map(|(index, cds)| coding_cds(index, cds, &sites))
      .collect(),
    rejected: annotation
      .rejected
      .iter()
      .filter_map(|rejected| {
        rejected.label.as_ref().map(|label| RejectedLabel {
          label: label.clone(),
          reason: rejected.reason.clone(),
          fix: rejected.fix.clone(),
        })
      })
      .collect(),
    sites,
    file: Some(file.to_owned()),
  })
}

pub fn reading_frame_view(first_codon_site: NonZeroUsize, length: usize) -> CodingView {
  let first = first_codon_site.get();
  CodingView {
    cds: vec![CodingCds {
      label: None,
      gene: None,
      peptides: vec![],
      coding_length: length.saturating_sub(first - 1),
      owned_sites: length.saturating_sub(first - 1),
      owned_by: vec![],
    }],
    rejected: vec![],
    sites: (1..=length)
      .map(|site| {
        (site >= first).then(|| SiteCoding {
          cds: 0,
          peptide: None,
          codon_position: CodonPosition::from_offset(site - first),
        })
      })
      .collect(),
    file: None,
  }
}

pub const fn codon_position(strand: Strand, segment: &Segment, site: usize) -> CodonPosition {
  let from_five_prime = match strand {
    Strand::Forward => site - segment.start,
    Strand::Reverse => segment.end - site,
  };
  CodonPosition::from_offset(from_five_prime + 3 - segment.phase.offset())
}

pub fn annotation_columns(
  annotation: &Annotation,
  file: &str,
  alignment: &AlignmentLabel,
) -> Result<usize, ResolveError> {
  let (sequence, region) = annotation_region(annotation, file, alignment, None)?;
  if region.start != 1 {
    return Err(ResolveError::new(
      ResolveErrorKind::Annotation,
      alignment.number,
      format!(
        "{}: {file} gives the sequence '{sequence}' the region {}-{}, but annotation positions are alignment columns \
         only for an alignment on that reference, without insertion columns, so the region must start at 1",
        alignment.subject(),
        region.start,
        region.end
      ),
    ));
  }
  Ok(region.end)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CodingView {
  cds: Vec<CodingCds>,
  rejected: Vec<RejectedLabel>,
  sites: Vec<Option<SiteCoding>>,
  file: Option<String>,
}

impl CodingView {
  pub fn cds(&self) -> &[CodingCds] {
    &self.cds
  }

  pub fn sites(&self) -> &[Option<SiteCoding>] {
    &self.sites
  }

  pub fn rejected(&self) -> &[RejectedLabel] {
    &self.rejected
  }

  pub fn file(&self) -> Option<&str> {
    self.file.as_deref()
  }

  pub fn is_reading_frame(&self) -> bool {
    self.file.is_none()
  }

  pub fn cds_index(&self, label: &str) -> Option<usize> {
    self.cds.iter().position(|cds| cds.label.as_deref() == Some(label))
  }

  pub fn cds_label(&self, cds: usize) -> &str {
    self.cds[cds].label.as_deref().unwrap_or_default()
  }

  pub fn peptide_label(&self, coding: &SiteCoding) -> Option<&str> {
    coding
      .peptide
      .map(|peptide| self.cds[coding.cds].peptides[peptide].as_str())
  }

  pub fn site_description(&self, column: usize) -> String {
    match &self.sites[column] {
      None => "non-coding".to_owned(),
      Some(coding) => match &self.cds[coding.cds].label {
        Some(label) => format!("CDS '{label}', codon position {}", coding.codon_position),
        None => format!("codon position {}", coding.codon_position),
      },
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CodingCds {
  pub label: Option<String>,
  pub gene: Option<String>,
  pub peptides: Vec<String>,
  pub coding_length: usize,
  pub owned_sites: usize,
  pub owned_by: Vec<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SiteCoding {
  pub cds: usize,
  pub peptide: Option<usize>,
  pub codon_position: CodonPosition,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RejectedLabel {
  pub label: String,
  pub reason: String,
  pub fix: String,
}

fn coding_cds(index: usize, cds: &Cds, sites: &[Option<SiteCoding>]) -> CodingCds {
  let owners = cds
    .segments
    .iter()
    .flat_map(|segment| segment.start..=segment.end)
    .filter_map(|site| sites[site - 1].map(|coding| coding.cds))
    .counts();
  CodingCds {
    label: Some(cds.label.clone()),
    gene: cds.gene.as_ref().map(|link| link.gene.clone()),
    peptides: cds.peptides.iter().map(|peptide| peptide.label.clone()).collect(),
    coding_length: cds.coding_length(),
    owned_sites: owners.get(&index).copied().unwrap_or_default(),
    owned_by: owners.into_keys().filter(|&owner| owner != index).sorted().collect(),
  }
}

fn ranked_cds(cds: &[Cds]) -> Vec<Ranked<'_, Cds>> {
  cds
    .iter()
    .enumerate()
    .map(|(index, item)| Ranked { index, item })
    .sorted_by_key(|Ranked { item, .. }| {
      let first = item.segments.iter().map(|segment| segment.start).min();
      (Reverse(item.coding_length()), first, item.label.clone())
    })
    .collect()
}

fn ranked_peptides(peptides: &[Peptide]) -> Vec<Ranked<'_, Peptide>> {
  peptides
    .iter()
    .enumerate()
    .map(|(index, item)| Ranked { index, item })
    .sorted_by_key(|Ranked { item, .. }| {
      let length: usize = item.segments.iter().map(|span| span.end - span.start + 1).sum();
      let first = item.segments.iter().map(|span| span.start).min();
      (length, first, item.label.clone())
    })
    .collect()
}

struct Ranked<'a, T> {
  index: usize,
  item: &'a T,
}

fn check_annotation(
  annotation: &Annotation,
  file: &str,
  length: usize,
  alignment: &AlignmentLabel,
) -> Result<(), ResolveError> {
  let subject = alignment.subject();
  let error = |message: String| ResolveError::new(ResolveErrorKind::Annotation, alignment.number, message);
  let (sequence, region) = annotation_region(annotation, file, alignment, Some(length))?;
  if region.start != 1 || region.end != length {
    return Err(error(format!(
      "{subject}: {file} gives the sequence '{sequence}' the region {}-{}, but the alignment has {}: annotation \
       positions are alignment columns only for an alignment on that reference, without insertion columns, so the \
       region must run from 1 to {length}",
      region.start,
      region.end,
      counted(length, "column")
    )));
  }
  if let Some((cds, segment)) = annotation
    .cds
    .iter()
    .flat_map(|cds| cds.segments.iter().map(move |segment| (cds, segment)))
    .find(|(_, segment)| segment.start == 0 || segment.end > length)
  {
    return Err(error(format!(
      "{subject}: {file} has CDS '{}' with the segment {}..{}, outside the columns 1 to {length} of the alignment",
      cds.label, segment.start, segment.end
    )));
  }
  Ok(())
}

fn annotation_region<'a>(
  annotation: &'a Annotation,
  file: &str,
  alignment: &AlignmentLabel,
  length: Option<usize>,
) -> Result<(&'a str, &'a SequenceRegion), ResolveError> {
  let subject = alignment.subject();
  let error = |message: String| ResolveError::new(ResolveErrorKind::Annotation, alignment.number, message);
  let columns = length.map_or_else(
    || "the columns of the alignment".to_owned(),
    |length| format!("the {length} columns of the alignment"),
  );
  let cds_sequences = annotation
    .cds
    .iter()
    .map(|cds| cds.sequence.as_str())
    .collect::<BTreeSet<&str>>();
  let sequences = if cds_sequences.is_empty() {
    annotation.sequences.iter().map(|region| region.id.as_str()).collect()
  } else {
    cds_sequences
  };
  let sequence = match sequences.iter().collect_vec().as_slice() {
    [sequence] => **sequence,
    [] => {
      return Err(error(format!(
        "{subject}: {file} has no CDS and no ##sequence-region line, so TreeTime cannot check that its positions are \
         {columns}"
      )));
    },
    several => {
      return Err(error(format!(
        "{subject}: the CDSs of {file} lie on the sequences {}, but an annotation describes the columns of one \
         alignment, so all its CDSs need the same sequence ID",
        several.iter().map(|sequence| format!("'{sequence}'")).join(", ")
      )));
    },
  };
  let Some(region) = annotation.sequences.iter().find(|region| region.id == sequence) else {
    let end = length.map_or_else(
      || "<number of alignment columns>".to_owned(),
      |length| length.to_string(),
    );
    return Err(error(format!(
      "{subject}: {file} has no ##sequence-region line for the sequence '{sequence}': TreeTime needs \
       '##sequence-region {sequence} 1 {end}' to check that the annotation positions are {columns}"
    )));
  };
  Ok((sequence, region))
}
