use crate::gtr::shared_params::SharedParam;
use crate::make_internal_report;
use crate::partition::resolve::{PartitionLayout, PartitionPlan};
use crate::partition::share::ShareGroup;
use crate::partition::sites::{SiteRange, site_ranges_from_columns};
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

/// Layout-only TreeTime configuration carrying finalized alignment site partitions and share groups without fixing
/// substitution model parameters.
///
/// The serialized shape matches TreeTime's standard config file (`alignment` and optional `shared_params`), so a
/// written file can be passed directly to `--config` in a later run to replay the exact frozen column ownership and
/// parameter-sharing groups while refitting models and without re-running empirical discovery.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[deser(deny_unknown_fields)]
pub struct PartitionLayoutExport {
  pub alignment: Vec<AlignmentLayoutEntry>,
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub shared_params: Option<Vec<ShareGroupLayout>>,
}

/// One alignment item in an exported layout configuration.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[deser(deny_unknown_fields)]
pub struct AlignmentLayoutEntry {
  pub path: PathBuf,
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub name: Option<String>,
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub partitions: Option<Vec<SitePartitionRule>>,
}

/// One site-range partition rule in an exported layout configuration.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[deser(deny_unknown_fields)]
pub struct SitePartitionRule {
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub name: Option<String>,
  pub sites: Vec<SiteRange>,
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub order: Option<NonZeroUsize>,
}

/// One share group in an exported layout configuration.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[deser(deny_unknown_fields)]
pub struct ShareGroupLayout {
  #[deser(default, skip_serializing_if = Option::is_none)]
  pub partitions: Option<Vec<String>>,
  pub params: Vec<SharedParam>,
}

/// Build a layout-only configuration from finalized partition plans and active share groups.
pub fn export_partition_layout(
  alignments: &[&Path],
  plans: &[PartitionPlan],
  share_groups: &[ShareGroup],
) -> Result<PartitionLayoutExport, Report> {
  if alignments.is_empty() {
    return Err(make_internal_report!(
      "Cannot export a partition layout without at least one alignment"
    ));
  }
  let n_alignments = alignments.len();
  let mut entries = Vec::with_capacity(n_alignments);
  for (index, &path) in alignments.iter().enumerate() {
    let number = index + 1;
    let alignment_plans: Vec<&PartitionPlan> = plans
      .iter()
      .filter(|plan| plan.layout.alignment == number)
      .collect();
    if alignment_plans.is_empty() {
      return Err(make_internal_report!(
        "Alignment {number} ('{}') has no partition plan to export",
        path.display()
      ));
    }
    let alignment_name = alignment_plans[0].layout.origin.alignment_name.clone();
    let partitions = if alignment_plans.len() == 1 {
      None
    } else {
      let needs_explicit_order = !alignment_plans
        .iter()
        .tuple_windows()
        .all(|(a, b)| a.layout.columns.first() < b.layout.columns.first());
      let rules = alignment_plans
        .iter()
        .enumerate()
        .map(|(idx, plan)| {
          let order = needs_explicit_order.then(|| NonZeroUsize::new(idx + 1)).flatten();
          site_partition_rule(&plan.layout, n_alignments, order)
        })
        .collect_vec();
      Some(rules)
    };
    entries.push(AlignmentLayoutEntry {
      path: path.to_path_buf(),
      name: alignment_name,
      partitions,
    });
  }

  let shared_params = export_share_groups(plans, share_groups)?;
  Ok(PartitionLayoutExport {
    alignment: entries,
    shared_params,
  })
}

fn site_partition_rule(
  layout: &PartitionLayout,
  n_alignments: usize,
  order: Option<NonZeroUsize>,
) -> SitePartitionRule {
  let columns: BTreeSet<usize> = layout.columns.iter().copied().collect();
  let name = exported_rule_name(layout, n_alignments);
  SitePartitionRule {
    name,
    sites: site_ranges_from_columns(&columns),
    order,
  }
}

fn exported_rule_name(layout: &PartitionLayout, n_alignments: usize) -> Option<String> {
  if let Some(bare) = &layout.origin.bare_name {
    return Some(bare.clone());
  }
  let full = layout.name.as_deref()?;
  if n_alignments > 1 {
    let prefix = format!("{}/", layout.alignment_label().label());
    full.strip_prefix(&prefix).map(ToOwned::to_owned)
  } else {
    Some(full.to_owned())
  }
}

fn export_share_groups(
  plans: &[PartitionPlan],
  share_groups: &[ShareGroup],
) -> Result<Option<Vec<ShareGroupLayout>>, Report> {
  if share_groups.is_empty() {
    return Ok(None);
  }
  let inferred_members: Vec<usize> = plans
    .iter()
    .enumerate()
    .filter_map(|(index, plan)| plan.model.is_infer().then_some(index))
    .collect();
  let exported = share_groups
    .iter()
    .map(|group| {
      let names: Option<Vec<String>> = group
        .members
        .iter()
        .map(|&member| plans.get(member).and_then(|plan| plan.layout.name.clone()))
        .collect();
      let partitions = match names {
        Some(names) => Some(names),
        None if share_groups.len() == 1 && group.members == inferred_members => None,
        None => {
          return Err(make_internal_report!(
            "Cannot export a partial share group containing an unnamed partition"
          ));
        },
      };
      Ok(ShareGroupLayout {
        partitions,
        params: group.params.params(),
      })
    })
    .try_collect()?;
  Ok(Some(exported))
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::gtr::shared_params::SharedParams;
  use crate::partition::hypervariable::{HypervariableParams, refine_plans_with_hypervariable};
  use crate::partition::resolve::{AlignmentLabel, AlignmentRules, RunDefaults, resolve_rules};
  use crate::partition::rules::{RuleName, RuleSelection, RuleSpec};
  use crate::partition::share::{ShareGroupSpec, ShareSpec, share_groups};
  use pretty_assertions::assert_eq;

  fn replay_rules(export: &PartitionLayoutExport, lengths: &[usize], model: GtrModel) -> Result<Vec<PartitionPlan>, Report> {
    let rule_specs: Vec<Option<Vec<RuleSpec>>> = export
      .alignment
      .iter()
      .map(|entry| {
        entry
          .partitions
          .as_ref()
          .map(|rules| {
            rules
              .iter()
              .map(|rule| {
                Ok(RuleSpec {
                  name: rule
                    .name
                    .as_deref()
                    .map(|name| RuleName::try_from(name.to_owned()))
                    .transpose()?,
                  selection: RuleSelection::Sites(rule.sites.clone()),
                  model: None,
                  order: rule.order,
                })
              })
              .collect::<Result<Vec<_>, Report>>()
          })
          .transpose()
      })
      .try_collect()?;
    let items: Vec<AlignmentRules<'_>> = export
      .alignment
      .iter()
      .zip(lengths)
      .zip(&rule_specs)
      .enumerate()
      .map(|(idx, ((entry, &length), specs))| AlignmentRules {
        alignment: AlignmentLabel {
          number: idx + 1,
          name: entry.name.clone(),
        },
        length,
        coding: None,
        rules: specs.as_deref(),
      })
      .collect();
    let resolution = resolve_rules(
      &items,
      &RunDefaults {
        model,
        alphabet: None,
      },
    )?;
    Ok(resolution.partitions)
  }

  #[test]
  fn test_export_and_replay_hypervariable_layout_preserves_columns_names_and_allows_refit() -> Result<(), Report> {
    let base = vec![PartitionPlan {
      layout: PartitionLayout::whole(1, 120),
      model: GtrModel::Infer,
    }];
    let mut hits = vec![1_usize; 120];
    hits[7] = 18;
    hits[42] = 22;
    let discovery =
      refine_plans_with_hypervariable(&base, 1, hits.len(), &hits, None, &HypervariableParams::default())?;
    assert_eq!(discovery.plans.len(), 2);

    let export = export_partition_layout(&[Path::new("aln.fasta")], &discovery.plans, &[])?;
    assert!(export.shared_params.is_none());
    let replayed = replay_rules(&export, &[120], GtrModel::JC69(JC69Params::default()))?;

    assert_eq!(replayed.len(), discovery.plans.len());
    for (orig, rep) in discovery.plans.iter().zip(&replayed) {
      assert_eq!(rep.layout.name, orig.layout.name);
      assert_eq!(rep.layout.columns, orig.layout.columns);
      assert_eq!(rep.layout.number, orig.layout.number);
      assert!(matches!(rep.model, GtrModel::JC69(_)));
    }
    Ok(())
  }

  #[test]
  fn test_export_and_replay_rejects_alignment_length_mismatch() -> Result<(), Report> {
    let base = vec![PartitionPlan {
      layout: PartitionLayout::whole(1, 120),
      model: GtrModel::Infer,
    }];
    let mut hits = vec![1_usize; 120];
    hits[10] = 20;
    let discovery =
      refine_plans_with_hypervariable(&base, 1, hits.len(), &hits, None, &HypervariableParams::default())?;
    let export = export_partition_layout(&[Path::new("aln.fasta")], &discovery.plans, &[])?;

    drop(replay_rules(&export, &[119], GtrModel::Infer).unwrap_err());
    drop(replay_rules(&export, &[121], GtrModel::Infer).unwrap_err());
    Ok(())
  }

  #[test]
  fn test_export_omits_partitions_for_single_whole_alignment_without_outliers() -> Result<(), Report> {
    let base = vec![PartitionPlan {
      layout: PartitionLayout::whole(1, 100),
      model: GtrModel::Infer,
    }];
    let hits = vec![1_usize; 100];
    let discovery =
      refine_plans_with_hypervariable(&base, 1, hits.len(), &hits, None, &HypervariableParams::default())?;
    assert_eq!(discovery.plans.len(), 1);

    let export = export_partition_layout(&[Path::new("aln.fasta")], &discovery.plans, &[])?;
    assert_eq!(export.alignment[0].partitions, None);
    let replayed = replay_rules(&export, &[100], GtrModel::Infer)?;
    assert_eq!(replayed.len(), 1);
    assert_eq!(replayed[0].layout.columns, (0..100).collect_vec());
    Ok(())
  }

  #[test]
  fn test_export_preserves_share_groups_on_replay() -> Result<(), Report> {
    let specs = vec![
      RuleSpec {
        name: Some(RuleName::try_from("part_a".to_owned())?),
        selection: RuleSelection::Sites(vec!["1-50".parse()?]),
        model: None,
        order: None,
      },
      RuleSpec {
        name: Some(RuleName::try_from("part_b".to_owned())?),
        selection: RuleSelection::Sites(vec!["51-100".parse()?]),
        model: None,
        order: None,
      },
    ];
    let resolution = resolve_rules(
      &[AlignmentRules {
        alignment: AlignmentLabel {
          number: 1,
          name: Some("genome".to_owned()),
        },
        length: 100,
        coding: None,
        rules: Some(&specs),
      }],
      &RunDefaults {
        model: GtrModel::Infer,
        alphabet: None,
      },
    )?;
    let groups = share_groups(
      &ShareSpec::Groups(vec![ShareGroupSpec {
        partitions: Some(vec!["part_a".to_owned(), "part_b".to_owned()]),
        params: SharedParams {
          exchange_rates: true,
          frequencies: false,
        },
      }]),
      &resolution.partitions,
    )?;

    let export = export_partition_layout(&[Path::new("genome.fasta")], &resolution.partitions, &groups)?;
    let exported_groups = export.shared_params.as_ref().expect("share groups should be exported");
    assert_eq!(exported_groups.len(), 1);
    assert_eq!(
      exported_groups[0].partitions.as_deref(),
      Some(&["part_a".to_owned(), "part_b".to_owned()][..])
    );
    assert_eq!(exported_groups[0].params, vec![SharedParam::ExchangeRates]);
    Ok(())
  }
}
