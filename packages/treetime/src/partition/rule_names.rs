use crate::partition::resolve::partition_full_name;
use crate::partition::resolve_error::{ResolveError, ResolveErrorKind, ResolveFix};
use crate::partition::rule_blocks::{Draft, DraftKind, Part, PartLabel};
use crate::partition::rule_select::Item;
use crate::partition::rules::{CODING_NAME, NONCODING_NAME, RuleSelection, bare_name_problem};
use itertools::Itertools;

pub(crate) fn bare_name(item: &Item<'_>, draft: &Draft) -> Result<Option<String>, ResolveError> {
  let rule = draft.rule.map(|index| &item.rules[index]);
  let rule_name = rule
    .and_then(|rule| rule.name.as_ref())
    .map(|name| name.as_str().to_owned());
  match draft.kind {
    DraftKind::Automatic => Ok(Some(NONCODING_NAME.to_owned())),
    DraftKind::Noncoding => Ok(Some(rule_name.unwrap_or_else(|| NONCODING_NAME.to_owned()))),
    DraftKind::Sites | DraftKind::Fallback | DraftKind::Whole => Ok(rule_name),
    DraftKind::Coding => {
      let one_cds_block = rule.is_some_and(|rule| match &rule.selection {
        RuleSelection::Coding { cds, .. } => cds.has_one_block(),
        RuleSelection::Noncoding { .. } | RuleSelection::Sites(_) | RuleSelection::Fallback => true,
      });
      let cds_replaced = one_cds_block && rule_name.is_some();
      let cds_part = match (&rule_name, one_cds_block) {
        (Some(name), true) => Some(name.clone()),
        (Some(name), false) => Some(
          [Some(name.clone()), part_text(&draft.parts.cds)]
            .into_iter()
            .flatten()
            .join("."),
        ),
        (None, _) => part_text(&draft.parts.cds),
      };
      let name = [cds_part, part_text(&draft.parts.peptide), part_text(&draft.parts.codon)]
        .into_iter()
        .flatten()
        .join(".");
      let name = if name.is_empty() {
        rule_name.unwrap_or_else(|| CODING_NAME.to_owned())
      } else {
        name
      };
      check_labels(item, draft, &name, cds_replaced, one_cds_block)?;
      Ok(Some(name))
    },
  }
}

fn part_text(part: &Part) -> Option<String> {
  match part {
    Part::None => None,
    Part::Text(text) => Some(text.clone()),
    Part::Labels(labels) => Some(labels.iter().map(|label| label.label.as_str()).join("+")),
  }
}

fn check_labels(
  item: &Item<'_>,
  draft: &Draft,
  name: &str,
  cds_replaced: bool,
  one_cds_block: bool,
) -> Result<(), ResolveError> {
  let cds_part = (!cds_replaced).then_some(&draft.parts.cds);
  let Some((PartLabel { label, noun }, reason)) = cds_part
    .into_iter()
    .chain([&draft.parts.peptide])
    .flat_map(|part| match part {
      Part::Labels(labels) => labels.as_slice(),
      Part::None | Part::Text(_) => &[],
    })
    .find_map(|label| bare_name_problem(&label.label).map(|reason| (label, reason)))
  else {
    return Ok(());
  };
  let number = draft.rule.map_or(0, |index| index + 1);
  let fixed_by_name = one_cds_block && *noun == "CDS";
  let action = match (*noun, fixed_by_name) {
    ("CDS", true) => "give the rule a `name`, which replaces the CDS label in the partition name",
    ("CDS", false) => "select the CDS in a rule with a `name` and one CDS block, whose name replaces the CDS label",
    _ => {
      "select the peptide in a block that adds no part to the name: `peptides: all`, or a list of more than 3 \
       peptides in a rule with a `name`"
    },
  };
  Err(
    ResolveError::of_rule(
      ResolveErrorKind::InvalidName,
      item.alignment.number,
      number,
      format!(
        "{}, partition rule {number}: the {noun} label '{label}' makes the partition name '{}', which is not valid, \
         because {reason}: {action}",
        item.alignment.subject(),
        partition_full_name(&item.alignment.label(), Some(name), item.n_alignments)
      ),
    )
    .with_fix(fixed_by_name.then_some(ResolveFix::NameRule)),
  )
}
