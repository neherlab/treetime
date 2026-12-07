use crate::gtr::get_gtr::ShareGroupOutput;
use crate::gtr::infer_gtr::common::{GtrSharing, InferGtrOptions, InferGtrResult, MutationCounts, infer_gtr_group};
use crate::gtr::shared_params::SharedParams;
use crate::make_error;
use crate::partition::resolve::{AlignmentLabel, PartitionLayout, PartitionPlan, partition_full_name};
use crate::partition::rules::CodonPosition;
use crate::progress::LogSink;
use derive_more::{Display, Error};
use eyre::Report;
use itertools::{Itertools, izip};
use std::collections::{BTreeMap, BTreeSet};
use treetime_utils::fmt::string::{counted, name_list};
use treetime_utils::o;

const MIN_MEMBERS: usize = 2;

pub fn share_groups(spec: &ShareSpec, partitions: &[PartitionPlan]) -> Result<Vec<ShareGroup>, ShareError> {
  match spec {
    ShareSpec::Default => Ok(default_share_groups(partitions)),
    ShareSpec::None => Ok(vec![]),
    ShareSpec::Groups(groups) => given_share_groups(groups, partitions),
  }
}

pub fn default_share_groups(partitions: &[PartitionPlan]) -> Vec<ShareGroup> {
  partitions
    .iter()
    .enumerate()
    .filter(|(_, partition)| partition.model.is_infer())
    .filter_map(|(index, partition)| {
      let codon_positions = partition.layout.origin.codon_positions.clone()?;
      Some(((partition.layout.alignment, codon_positions), index))
    })
    .into_group_map()
    .into_iter()
    .filter(|(_, members)| members.len() >= MIN_MEMBERS)
    .map(|((_, codon_positions), members)| {
      let gamma_shape = members.iter().all(|&member| has_rate_variation(&partitions[member]));
      ShareGroup {
        params: SharedParams {
          exchange_rates: true,
          frequencies: true,
          gamma_shape,
        },
        reason: ShareReason::Default {
          alignment: partitions[members[0]].layout.alignment_label(),
          codon_positions,
        },
        members,
      }
    })
    .sorted_by_key(|group| group.members[0])
    .collect()
}

pub fn document_share_groups(groups: &[ShareGroupOutput], n_partitions: usize) -> Result<Vec<ShareGroup>, Report> {
  let groups = izip!(1.., groups)
    .map(|(number, ShareGroupOutput { partitions, params })| {
      let subject = format!("Group {number} of the `shared_params` of the model document");
      if let Some(partition) = partitions
        .iter()
        .find(|&&partition| partition == 0 || partition > n_partitions)
      {
        return make_error!(
          "{subject} names partition {partition}, but the document has {}",
          counted(n_partitions, "partition")
        );
      }
      let members = partitions
        .iter()
        .map(|partition| partition - 1)
        .sorted()
        .dedup()
        .collect_vec();
      if members.len() < MIN_MEMBERS {
        return make_error!(
          "{subject} has {}, but a share group needs {MIN_MEMBERS} or more",
          counted(members.len(), "distinct partition")
        );
      }
      if params.is_empty() {
        return make_error!("{subject} has an empty `params` list: a share group shares one or more parameters");
      }
      Ok(ShareGroup {
        members,
        params: SharedParams::from_params(params.iter().copied()),
        reason: ShareReason::Document { group: number },
      })
    })
    .collect::<Result<Vec<_>, Report>>()?;
  match overlap(&groups) {
    Some(Overlap { member, first, second }) => make_error!(
      "Partition {} is in groups {first} and {second} of the `shared_params` of the model document, but a partition \
       belongs to one share group at most",
      member + 1
    ),
    None => Ok(groups),
  }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum ShareSpec {
  #[default]
  Default,
  None,
  Groups(Vec<ShareGroupSpec>),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ShareGroupSpec {
  pub partitions: Option<Vec<String>>,
  pub params: SharedParams,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ShareGroup {
  pub members: Vec<usize>,
  pub params: SharedParams,
  pub reason: ShareReason,
}

impl ShareGroup {
  pub fn contains(&self, index: usize) -> bool {
    self.members.contains(&index)
  }

  pub fn description(&self, partitions: &[PartitionPlan]) -> String {
    let members = self
      .members
      .iter()
      .filter_map(|&member| partitions.get(member))
      .map(|partition| {
        partition
          .layout
          .name
          .as_ref()
          .map_or_else(|| partition.layout.number.to_string(), |name| format!("'{name}'"))
      })
      .collect_vec();
    let params = self.params.params().iter().map(ToString::to_string).collect_vec();
    format!(
      "Partitions {} share {} ({})",
      and_list(&members),
      and_list(&params),
      self.reason.text()
    )
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ShareReason {
  Default {
    alignment: AlignmentLabel,
    codon_positions: BTreeSet<CodonPosition>,
  },
  Given {
    group: usize,
  },
  Document {
    group: usize,
  },
}

impl ShareReason {
  pub fn text(&self) -> String {
    match self {
      Self::Default {
        alignment,
        codon_positions,
      } => {
        let positions = codon_positions.iter().map(ToString::to_string).collect_vec();
        let noun = if positions.len() == 1 {
          "codon position"
        } else {
          "codon positions"
        };
        let alignment = alignment
          .name
          .as_ref()
          .map_or_else(|| alignment.number.to_string(), |name| format!("'{name}'"));
        format!("default: {noun} {} of alignment {alignment}", and_list(&positions))
      },
      Self::Given { group } => format!("--shared-params group {group}"),
      Self::Document { group } => format!("group {group} of the model document"),
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct ShareError {
  pub kind: ShareErrorKind,
  pub group: usize,
  #[error(not(source))]
  pub message: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShareErrorKind {
  NoParams,
  InferredGroupNotAlone,
  UnknownReference,
  AmbiguousReference,
  TooFewMembers,
  NotInferred,
  NoRateVariation,
  Overlap,
}

pub(crate) fn infer_gtr_in_groups(
  counts: &[(usize, &MutationCounts)],
  groups: &[ShareGroup],
  options: &InferGtrOptions,
  log: &dyn LogSink,
) -> Result<Vec<(usize, InferGtrResult)>, Report> {
  let by_index: BTreeMap<usize, &MutationCounts> = counts.iter().copied().collect();
  let inferred = by_index.keys().copied().collect_vec();
  let fits = rate_matrix_fits(groups, &inferred)
    .into_iter()
    .map(|RateMatrixFit { members, sharing }| {
      let unit_counts = members.iter().map(|member| by_index[member]).collect_vec();
      let results = infer_gtr_group(&unit_counts, sharing, options, log)?;
      Ok(izip!(members, results).collect_vec())
    })
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(fits.into_iter().flatten().sorted_by_key(|(index, _)| *index).collect())
}

pub(crate) fn shape_group_of(groups: &[ShareGroup], index: usize) -> Option<usize> {
  groups
    .iter()
    .position(|group| group.params.gamma_shape && group.contains(index))
}

fn given_share_groups(specs: &[ShareGroupSpec], partitions: &[PartitionPlan]) -> Result<Vec<ShareGroup>, ShareError> {
  if specs.len() > 1
    && let Some(number) = specs
      .iter()
      .position(|spec| spec.partitions.is_none())
      .map(|index| index + 1)
  {
    return Err(ShareError {
      kind: ShareErrorKind::InferredGroupNotAlone,
      group: number,
      message: format!(
        "--shared-params group {number} leaves out `partitions`, so it holds every partition whose model is infer, \
         but --shared-params has {}: a group without `partitions` must be the only one",
        counted(specs.len(), "group")
      ),
    });
  }
  let groups: Vec<ShareGroup> = izip!(1.., specs)
    .map(|(number, spec)| given_group(number, spec, partitions))
    .try_collect()?;
  match overlap(&groups) {
    Some(Overlap { member, first, second }) => Err(ShareError {
      kind: ShareErrorKind::Overlap,
      group: second,
      message: format!(
        "{} is in --shared-params groups {first} and {second}, but a partition belongs to one share group at most",
        capitalized(&member_name(&partitions[member].layout))
      ),
    }),
    None => Ok(groups),
  }
}

fn given_group(number: usize, spec: &ShareGroupSpec, partitions: &[PartitionPlan]) -> Result<ShareGroup, ShareError> {
  let error = |kind: ShareErrorKind, message: String| ShareError {
    kind,
    group: number,
    message: format!("--shared-params group {number} {message}"),
  };
  if spec.params.is_empty() {
    return Err(error(
      ShareErrorKind::NoParams,
      o!("has an empty `params` list: list exchange-rates, frequencies or gamma-shape"),
    ));
  }
  let members = match &spec.partitions {
    None => partitions
      .iter()
      .positions(|partition| partition.model.is_infer())
      .collect_vec(),
    Some(references) => references
      .iter()
      .map(|reference| reference_members(reference, partitions).map_err(|(kind, message)| error(kind, message)))
      .flatten_ok()
      .collect::<Result<BTreeSet<_>, _>>()?
      .into_iter()
      .collect(),
  };
  if members.len() < MIN_MEMBERS {
    let holds = match spec.partitions {
      None => format!(
        "holds every partition whose model is infer, and the run has {}",
        counted(members.len(), "such partition")
      ),
      Some(_) => format!("holds {}", counted(members.len(), "partition")),
    };
    return Err(error(
      ShareErrorKind::TooFewMembers,
      format!("{holds}, but a share group needs {MIN_MEMBERS} or more"),
    ));
  }
  if spec.params.shares_rate_matrix()
    && let Some(member) = members.iter().find(|&&member| !partitions[member].model.is_infer())
  {
    let partition = &partitions[*member];
    return Err(error(
      ShareErrorKind::NotInferred,
      format!(
        "shares exchange-rates or frequencies, which only partitions whose model is infer fit, but {} has the model {}",
        member_name(&partition.layout),
        partition.model.name().to_string().to_lowercase()
      ),
    ));
  }
  if spec.params.gamma_shape
    && let Some(member) = members.iter().find(|&&member| !has_rate_variation(&partitions[member]))
  {
    let partition = &partitions[*member];
    return Err(error(
      ShareErrorKind::NoRateVariation,
      format!(
        "shares gamma-shape, which needs 2 or more gamma rate categories on every member, but {} has {}",
        member_name(&partition.layout),
        counted(partition.gamma_categories.get(), "category")
      ),
    ));
  }
  Ok(ShareGroup {
    members,
    params: spec.params,
    reason: ShareReason::Given { group: number },
  })
}

fn reference_members(reference: &str, partitions: &[PartitionPlan]) -> Result<Vec<usize>, (ShareErrorKind, String)> {
  let n_alignments = partitions
    .iter()
    .map(|partition| partition.layout.alignment)
    .max()
    .unwrap_or(0);
  let matches = [ReferenceKind::Partition, ReferenceKind::Alignment, ReferenceKind::Rule]
    .into_iter()
    .map(|kind| {
      let members = partitions
        .iter()
        .positions(|partition| kind.reference(&partition.layout, n_alignments).as_deref() == Some(reference))
        .collect_vec();
      (kind, members)
    })
    .filter(|(_, members)| !members.is_empty())
    .collect_vec();
  let distinct = matches.iter().map(|(_, members)| members).unique().count();
  match (matches.as_slice(), distinct) {
    ([], _) => Err((
      ShareErrorKind::UnknownReference,
      format!(
        "names '{reference}', which is no partition name, alignment label or partition rule name of the run; the \
         partitions are {}",
        name_list(
          &partitions
            .iter()
            .map(|partition| member_name(&partition.layout))
            .collect_vec()
        )
      ),
    )),
    ([(_, members), ..], 1) => Ok(members.clone()),
    (matches, _) => {
      let meanings = matches
        .iter()
        .map(|(kind, members)| {
          let names = members
            .iter()
            .map(|&member| member_name(&partitions[member].layout))
            .collect_vec();
          format!("{} '{reference}' ({})", kind.noun(), name_list(&names))
        })
        .collect_vec();
      Err((
        ShareErrorKind::AmbiguousReference,
        format!(
          "names '{reference}', which is {}, with different partitions: rename the partition rule or the alignment",
          and_list(&meanings)
        ),
      ))
    },
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ReferenceKind {
  Partition,
  Alignment,
  Rule,
}

impl ReferenceKind {
  fn reference(self, layout: &PartitionLayout, n_alignments: usize) -> Option<String> {
    match self {
      Self::Partition => layout.name.clone(),
      Self::Alignment => Some(layout.alignment_label().label()),
      Self::Rule => {
        let rule = layout.origin.rule.as_ref()?.name.as_deref()?;
        Some(partition_full_name(
          &layout.alignment_label().label(),
          Some(rule),
          n_alignments,
        ))
      },
    }
  }

  const fn noun(self) -> &'static str {
    match self {
      Self::Partition => "the partition",
      Self::Alignment => "the alignment",
      Self::Rule => "the partition rule",
    }
  }
}

fn overlap(groups: &[ShareGroup]) -> Option<Overlap> {
  izip!(1.., groups)
    .tuple_combinations()
    .find_map(|((first, a), (second, b))| {
      a.members
        .iter()
        .find(|member| b.contains(**member))
        .map(|&member| Overlap { member, first, second })
    })
}

struct Overlap {
  member: usize,
  first: usize,
  second: usize,
}

fn rate_matrix_fits(groups: &[ShareGroup], inferred: &[usize]) -> Vec<RateMatrixFit> {
  let shared = groups
    .iter()
    .filter(|group| group.params.shares_rate_matrix())
    .map(|group| RateMatrixFit {
      members: group
        .members
        .iter()
        .copied()
        .filter(|member| inferred.contains(member))
        .collect(),
      sharing: GtrSharing {
        exchange_rates: group.params.exchange_rates,
        frequencies: group.params.frequencies,
      },
    })
    .filter(|fit| fit.members.len() >= MIN_MEMBERS)
    .collect_vec();
  let in_shared = shared
    .iter()
    .flat_map(|fit| fit.members.iter().copied())
    .collect::<BTreeSet<_>>();
  let alone = inferred
    .iter()
    .filter(|index| !in_shared.contains(index))
    .map(|&index| RateMatrixFit {
      members: vec![index],
      sharing: GtrSharing::default(),
    });
  shared
    .into_iter()
    .chain(alone)
    .sorted_by_key(|fit| fit.members[0])
    .collect()
}

struct RateMatrixFit {
  members: Vec<usize>,
  sharing: GtrSharing,
}

fn has_rate_variation(partition: &PartitionPlan) -> bool {
  partition.gamma_categories.get() >= 2
}

fn member_name(layout: &PartitionLayout) -> String {
  layout
    .name
    .as_ref()
    .map_or_else(|| format!("partition {}", layout.number), |name| format!("'{name}'"))
}

fn capitalized(text: &str) -> String {
  let mut chars = text.chars();
  chars
    .next()
    .map_or_else(String::new, |first| first.to_uppercase().chain(chars).collect())
}

fn and_list(items: &[String]) -> String {
  match items.split_last() {
    Some((last, init)) if !init.is_empty() => format!("{} and {last}", init.join(", ")),
    Some((last, _)) => last.clone(),
    None => String::new(),
  }
}
