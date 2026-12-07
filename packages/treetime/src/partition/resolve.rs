use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::gtr::get_gtr::{AlphabetRequirement, GtrModel};
use crate::partition::coding::CodingView;
use crate::partition::resolve_error::{ResolveError, ResolveErrorKind};
use crate::partition::rule_item::{
  ItemPartitions, NamedDraft, cds_and_peptides, check_length_free_rules, item_partitions,
};
use crate::partition::rule_select::Item;
use crate::partition::rules::{CodonPosition, RuleSpec};
use crate::progress::{RunWarning, RunWarningKind};
use eyre::Report;
use itertools::{Itertools, izip};
use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use treetime_utils::fmt::string::{counted, name_list};

pub fn resolve_rules(items: &[AlignmentRules<'_>], run: &RunDefaults) -> Result<RuleResolution, Report> {
  if items.is_empty() {
    check_run_model(run)?;
  }
  let n_alignments = items.len();
  let mut warnings = vec![];
  let mut drafts = vec![];
  for item in items {
    let alignment = &item.alignment;
    if item.length == 0 {
      return Err(Report::new(ResolveError::new(
        ResolveErrorKind::EmptyAlignment,
        alignment.number,
        format!("{} has no sites", alignment.subject()),
      )));
    }
    let Some(rules) = item.rules else {
      drafts.push((item, None, NamedDraft::whole(item.length)));
      continue;
    };
    let ItemPartitions {
      drafts: item_drafts,
      cds_without_sites,
    } = item_partitions(&Item {
      alignment,
      n_alignments,
      length: item.length,
      coding: item.coding,
      rules,
    })?;
    warnings.extend(cds_warning(alignment, &cds_without_sites, n_alignments));
    drafts.extend(item_drafts.into_iter().map(|named| (item, Some(rules), named)));
  }
  check_partition_count(items, drafts.len())?;
  let partitions = izip!(1.., drafts)
    .map(|(number, (item, rules, named))| resolved_partition(number, item, rules, named, run, n_alignments))
    .collect_vec();
  check_partition_models(&partitions, items, run)?;
  Ok(RuleResolution { partitions, warnings })
}

pub fn check_rules_without_length(
  alignment: &AlignmentLabel,
  n_alignments: usize,
  coding: Option<&CodingView>,
  rules: &[RuleSpec],
) -> Result<(), ResolveError> {
  check_length_free_rules(&Item {
    alignment,
    n_alignments,
    length: 0,
    coding,
    rules,
  })
}

pub fn partition_full_name(alignment_label: &str, name: Option<&str>, n_alignments: usize) -> String {
  match name {
    None => alignment_label.to_owned(),
    Some(name) if n_alignments > 1 => format!("{alignment_label}/{name}"),
    Some(name) => name.to_owned(),
  }
}

#[derive(Clone, Debug)]
pub struct AlignmentRules<'a> {
  pub alignment: AlignmentLabel,
  pub length: usize,
  pub coding: Option<&'a CodingView>,
  pub rules: Option<&'a [RuleSpec]>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RunDefaults {
  pub model: GtrModel,
  pub gamma_categories: NonZeroUsize,
  pub alphabet: Option<AlphabetName>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RuleResolution {
  pub partitions: Vec<PartitionPlan>,
  pub warnings: Vec<RunWarning>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlignmentLabel {
  pub number: usize,
  pub name: Option<String>,
}

impl AlignmentLabel {
  pub fn label(&self) -> String {
    self.name.clone().unwrap_or_else(|| self.number.to_string())
  }

  pub fn subject(&self) -> String {
    match &self.name {
      Some(name) => format!("alignment {} ('{name}')", self.number),
      None => format!("alignment {}", self.number),
    }
  }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PartitionOrigin {
  pub alignment_name: Option<String>,
  pub bare_name: Option<String>,
  pub rule: Option<RuleRef>,
  pub codon_positions: Option<BTreeSet<CodonPosition>>,
  pub cds: Vec<String>,
  pub peptides: Vec<PeptideRef>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RuleRef {
  pub number: usize,
  pub name: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PeptideRef {
  pub cds: String,
  pub peptide: String,
}

fn resolved_partition(
  number: usize,
  item: &AlignmentRules<'_>,
  rules: Option<&[RuleSpec]>,
  named: NamedDraft,
  run: &RunDefaults,
  n_alignments: usize,
) -> PartitionPlan {
  let NamedDraft { draft, name } = named;
  let rule = draft.rule.and_then(|index| rules.map(|rules| (index, &rules[index])));
  let (cds, peptides) = cds_and_peptides(item.coding, &draft.columns);
  let alignment_label = item.alignment.label();
  let full_name = match (rules, &name) {
    (None, _) if n_alignments > 1 => Some(alignment_label),
    (None, _) => item.alignment.name.clone(),
    (Some(_), Some(name)) => Some(partition_full_name(&alignment_label, Some(name), n_alignments)),
    (Some(_), None) => None,
  };
  PartitionPlan {
    layout: PartitionLayout {
      number,
      name: full_name,
      alignment: item.alignment.number,
      columns: draft.columns,
      origin: PartitionOrigin {
        alignment_name: item.alignment.name.clone(),
        bare_name: name,
        rule: rule.map(|(index, rule)| RuleRef {
          number: index + 1,
          name: rule.name.as_ref().map(|name| name.as_str().to_owned()),
        }),
        codon_positions: draft.codon_positions,
        cds,
        peptides: peptides
          .into_iter()
          .map(|(cds, peptide)| PeptideRef { cds, peptide })
          .collect(),
      },
    },
    model: rule
      .and_then(|(_, rule)| rule.model.clone())
      .unwrap_or_else(|| run.model.clone()),
    gamma_categories: rule
      .and_then(|(_, rule)| rule.gamma_categories)
      .unwrap_or(run.gamma_categories),
  }
}

fn cds_warning(alignment: &AlignmentLabel, labels: &[String], n_alignments: usize) -> Option<RunWarning> {
  if labels.is_empty() {
    return None;
  }
  let names = labels
    .iter()
    .map(|label| partition_full_name(&alignment.label(), Some(label), n_alignments))
    .sorted()
    .collect_vec();
  Some(RunWarning {
    kind: RunWarningKind::CdsWithoutPartitionSites,
    message: format!(
      "{}: the partition rules make no partition for CDS {}: each of their sites is also covered by a longer CDS, \
       and the longest CDS that covers a site owns it.",
      alignment.subject(),
      name_list(&names)
    ),
    names,
  })
}

fn check_partition_count(items: &[AlignmentRules<'_>], count: usize) -> Result<(), ResolveError> {
  let Some(item) = items.iter().find(|item| item.rules.is_some()).filter(|_| count < 2) else {
    return Ok(());
  };
  Err(ResolveError::new(
    ResolveErrorKind::TooFewPartitions,
    item.alignment.number,
    format!(
      "{}: the run has only {}, but an alignment with partition rules needs a run with at least 2 partitions; for \
       one partition, leave out `partitions`",
      item.alignment.subject(),
      counted(count, "partition")
    ),
  ))
}

fn check_run_model(run: &RunDefaults) -> Result<(), Report> {
  let alphabet = model_alphabet(&run.model, run.alphabet);
  let n_states = Alphabet::new(alphabet)?.n_canonical();
  match model_alphabet_problem(&run.model, alphabet, n_states) {
    Some(problem) => Err(Report::new(ResolveError::new(
      ResolveErrorKind::RunModelAlphabet,
      0,
      problem.message(None, &run.model, alphabet),
    ))),
    None => Ok(()),
  }
}

fn check_partition_models(
  partitions: &[PartitionPlan],
  items: &[AlignmentRules<'_>],
  run: &RunDefaults,
) -> Result<(), Report> {
  let alphabet = run.alphabet.unwrap_or_default();
  let n_states = Alphabet::new(alphabet)?.n_canonical();
  for partition in partitions {
    let layout = &partition.layout;
    let Some(problem) = model_alphabet_problem(&partition.model, alphabet, n_states) else {
      continue;
    };
    let rule = layout.origin.rule.as_ref().filter(|rule| {
      items
        .iter()
        .find(|item| item.alignment.number == layout.alignment)
        .and_then(|item| item.rules)
        .is_some_and(|rules| rules[rule.number - 1].model.is_some())
    });
    let message = problem.message(Some(&layout.label()), &partition.model, alphabet);
    let error = match rule {
      Some(rule) => ResolveError::of_rule(
        ResolveErrorKind::RuleModelAlphabet,
        layout.alignment,
        rule.number,
        format!(
          "{}, partition rule {}: {message}",
          layout.alignment_label().subject(),
          rule.number
        ),
      ),
      None => ResolveError::new(ResolveErrorKind::RunModelAlphabet, layout.alignment, message),
    };
    return Err(Report::new(error));
  }
  Ok(())
}

pub fn model_alphabet(model: &GtrModel, alphabet: Option<AlphabetName>) -> AlphabetName {
  alphabet.or_else(|| model.alphabet()).unwrap_or_default()
}

#[derive(Clone, Debug, PartialEq)]
pub struct PartitionPlan {
  pub layout: PartitionLayout,
  pub model: GtrModel,
  pub gamma_categories: NonZeroUsize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PartitionLayout {
  pub number: usize,
  pub name: Option<String>,
  pub alignment: usize,
  pub columns: Vec<usize>,
  pub origin: PartitionOrigin,
}

impl PartitionLayout {
  pub fn whole(number: usize, length: usize) -> Self {
    Self {
      number,
      name: None,
      alignment: number,
      columns: (0..length).collect(),
      origin: PartitionOrigin::default(),
    }
  }

  pub fn alignment_label(&self) -> AlignmentLabel {
    AlignmentLabel {
      number: self.alignment,
      name: self.origin.alignment_name.clone(),
    }
  }

  pub fn covers(&self, length: usize) -> bool {
    self.columns.len() == length
  }

  pub fn label(&self) -> String {
    partition_label(self.number, self.name.as_deref())
  }
}

pub fn partition_label(number: usize, name: Option<&str>) -> String {
  match name {
    Some(name) => format!("partition {number} '{name}'"),
    None => format!("partition {number}"),
  }
}

fn model_alphabet_problem(model: &GtrModel, alphabet: AlphabetName, n_states: usize) -> Option<ModelAlphabetProblem> {
  if let Some(requirement) = model
    .name()
    .alphabet_requirement()
    .filter(|requirement| requirement.alphabet() != alphabet)
  {
    return Some(ModelAlphabetProblem::Alphabet(requirement));
  }
  model
    .frequencies()
    .filter(|pi| pi.len() != n_states)
    .map(|pi| ModelAlphabetProblem::Frequencies {
      given: pi.len(),
      n_states,
    })
}

#[expect(
  variant_size_differences,
  reason = "a problem lives only until its message is written, so the size of the larger variant costs nothing"
)]
enum ModelAlphabetProblem {
  Alphabet(AlphabetRequirement),
  Frequencies { given: usize, n_states: usize },
}

impl ModelAlphabetProblem {
  fn message(&self, partition: Option<&str>, model: &GtrModel, alphabet: AlphabetName) -> String {
    let model_name = model.name().to_string().to_lowercase();
    match self {
      Self::Alphabet(requirement) => {
        let subject = partition.map_or_else(
          || format!("the model {model_name} needs"),
          |label| format!("{label} has the model {model_name}, which needs"),
        );
        format!(
          "{subject} the alphabet {} because {}, but the alphabet is {alphabet}",
          requirement.alphabet(),
          requirement.reason()
        )
      },
      Self::Frequencies { given, n_states } => {
        let values = counted(*given, "value");
        let subject = partition.map_or_else(
          || format!("the model {model_name} has {values} in pi"),
          |label| format!("{label} has the model {model_name} with {values} in pi"),
        );
        format!(
          "{subject}, but the alphabet {alphabet} has {}, so pi needs {n_states}",
          counted(*n_states, "state")
        )
      },
    }
  }
}
