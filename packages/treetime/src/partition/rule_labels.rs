use crate::partition::coding::CodingView;
use crate::partition::resolve_error::{LabelAxis, ResolveError, ResolveErrorKind, ResolveFix};
use crate::partition::rule_select::Item;
use crate::partition::rules::{RuleSelection, RuleSpec};
use itertools::Itertools;
use strsim::levenshtein;
use treetime_utils::fmt::string::{counted, name_list};

pub(crate) fn cds_index(item: &Item<'_>, view: &CodingView, number: usize, label: &str) -> Result<usize, ResolveError> {
  if let Some(index) = view.cds_index(label) {
    return Ok(index);
  }
  let subject = format!("{}, partition rule {number}", item.alignment.subject());
  let file = view.file().unwrap_or_default();
  if let Some(rejected) = view.rejected().iter().find(|rejected| rejected.label == label) {
    return Err(ResolveError::of_rule(
      ResolveErrorKind::RejectedCds,
      item.alignment.number,
      number,
      format!(
        "{subject}: CDS '{label}' of {file} has no sites, because the annotation reader left it out: {}; {}",
        rejected.reason, rejected.fix
      ),
    ));
  }
  let labels = view
    .cds()
    .iter()
    .filter_map(|cds| cds.label.clone())
    .sorted()
    .collect_vec();
  let gene_cds = view
    .cds()
    .iter()
    .filter(|cds| cds.gene.as_deref() == Some(label))
    .filter_map(|cds| cds.label.clone())
    .sorted()
    .collect_vec();
  let suggestion = match gene_cds.as_slice() {
    [only] => Some(only.clone()),
    [] => nearest_label(label, &labels),
    _ => None,
  };
  let hint = match (gene_cds.as_slice(), &suggestion) {
    ([], Some(suggestion)) => format!("; did you mean '{suggestion}'?"),
    ([], None) => String::new(),
    ([only], _) => format!("; '{label}' is a gene, and its CDS is '{only}'."),
    (several, _) => format!(
      "; '{label}' is a gene, and its CDSs are {}.",
      several.iter().map(|cds| format!("'{cds}'")).join(", ")
    ),
  };
  let separator = if hint.ends_with('.') || hint.ends_with('?') {
    ""
  } else {
    "."
  };
  Err(
    ResolveError::of_rule(
      ResolveErrorKind::UnknownLabel,
      item.alignment.number,
      number,
      format!(
        "{subject}: CDS '{label}' is not in {file}{hint}{separator} The file has {}: {}",
        counted(labels.len(), "CDS"),
        name_list(&labels)
      ),
    )
    .with_fix(suggestion.map(|suggestion| ResolveFix::ReplaceLabel {
      axis: LabelAxis::Cds,
      label: label.to_owned(),
      suggestion,
    })),
  )
}

pub(crate) fn check_peptide_labels(
  item: &Item<'_>,
  view: &CodingView,
  number: usize,
  rule: &RuleSpec,
  cds_set: &[usize],
) -> Result<(), ResolveError> {
  let RuleSelection::Coding {
    peptides: Some(peptides),
    ..
  } = &rule.selection
  else {
    return Ok(());
  };
  for &cds in cds_set.iter().filter(|&&cds| view.cds()[cds].owned_sites > 0) {
    let own = &view.cds()[cds].peptides;
    let Some(label) = peptides.listed().iter().flatten().find(|label| !own.contains(label)) else {
      continue;
    };
    let cds_label = view.cds_label(cds);
    let suggestion = nearest_label(label, own);
    let hint = suggestion
      .as_ref()
      .map(|suggestion| format!("; did you mean '{suggestion}'?"))
      .unwrap_or_default();
    let peptide_list = if own.is_empty() {
      format!("CDS '{cds_label}' has no peptides")
    } else {
      format!(
        "CDS '{cds_label}' has {}: {}",
        counted(own.len(), "peptide"),
        name_list(&own.iter().sorted().cloned().collect_vec())
      )
    };
    let separator = if suggestion.is_some() { "" } else { "." };
    return Err(
      ResolveError::of_rule(
        ResolveErrorKind::UnknownLabel,
        item.alignment.number,
        number,
        format!(
          "{}, partition rule {number}: CDS '{cds_label}' has no peptide '{label}'{hint}{separator} {peptide_list}",
          item.alignment.subject()
        ),
      )
      .with_fix(suggestion.map(|suggestion| ResolveFix::ReplaceLabel {
        axis: LabelAxis::Peptides,
        label: label.clone(),
        suggestion,
      })),
    );
  }
  Ok(())
}

pub(crate) fn cds_without_sites_error(item: &Item<'_>, view: &CodingView, number: usize, cds: usize) -> ResolveError {
  let info = &view.cds()[cds];
  let owners = info
    .owned_by
    .iter()
    .map(|&owner| format!("'{}'", view.cds_label(owner)))
    .collect_vec();
  let longer = info
    .owned_by
    .iter()
    .all(|&owner| view.cds()[owner].coding_length > info.coding_length);
  let subject = match (owners.len(), longer) {
    (1, true) => "the longer CDS",
    (1, false) => "CDS",
    (_, true) => "the longer CDSs",
    (_, false) => "the CDSs",
  };
  let verb = if owners.len() == 1 { "owns" } else { "own" };
  ResolveError::of_rule(
    ResolveErrorKind::CdsWithoutSites,
    item.alignment.number,
    number,
    format!(
      "{}, partition rule {number}: CDS '{}' owns no site, because {subject} {} {verb} all of them",
      item.alignment.subject(),
      view.cds_label(cds),
      owners.join(" and ")
    ),
  )
}

#[expect(
  clippy::integer_division,
  reason = "the allowed distance is a floor of a third of the label length"
)]
pub fn nearest_label(label: &str, candidates: &[impl AsRef<str>]) -> Option<String> {
  let candidates = candidates.iter().map(AsRef::as_ref).collect_vec();
  if let Some(same) = candidates
    .iter()
    .find(|candidate| candidate.to_lowercase() == label.to_lowercase())
  {
    return Some((*same).to_owned());
  }
  let threshold = (label.chars().count() / 3).max(1) + 1;
  candidates
    .into_iter()
    .map(|candidate| (levenshtein(label, candidate), candidate))
    .filter(|(distance, _)| *distance <= threshold)
    .min_by_key(|&(distance, candidate)| (distance, candidate.len(), candidate))
    .map(|(_, candidate)| candidate.to_owned())
}
