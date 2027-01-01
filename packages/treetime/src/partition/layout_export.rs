use crate::gtr::get_gtr::GtrModel;
use crate::gtr::shared_params::{SharedParam, SharedParams};
use crate::make_internal_report;
use crate::partition::resolve::{AlignmentLabel, AlignmentRules, PartitionLayout, PartitionPlan, RunDefaults, resolve_rules};
use crate::partition::rules::{RuleName, RuleSelection, RuleSpec};
use crate::partition::share::{ShareGroup, ShareGroupSpec, ShareSpec, share_groups};
use crate::partition::sites::{SiteRange, site_ranges_from_columns};
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use std::collections::{BTreeMap, BTreeSet};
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

/// Build a layout-only configuration from finalized partition plans and active share groups, verifying that replaying
/// the exported layout recovers identical partition identities, column ownership, ordering, and sharing memberships.
pub fn export_partition_layout(
  alignments: &[&Path],
  plans: &[PartitionPlan],
  active_share_groups: &[ShareGroup],
) -> Result<PartitionLayoutExport, Report> {
  if alignments.is_empty() {
    return Err(make_internal_report!(
      "Cannot export a partition layout without at least one alignment"
    ));
  }
  let n_alignments = alignments.len();
  let mut entries = Vec::with_capacity(n_alignments);
  let mut lengths = Vec::with_capacity(n_alignments);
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
    let length: usize = alignment_plans.iter().map(|plan| plan.layout.columns.len()).sum();
    lengths.push(length);
    let alignment_name = alignment_plans[0].layout.origin.alignment_name.clone();
    let omit_partitions = alignment_plans.len() == 1
      && (plans.len() == 1
        || (alignment_plans[0].layout.origin.bare_name.is_none()
          && alignment_plans[0].layout.name.as_deref()
            == Some(alignment_plans[0].layout.alignment_label().label().as_str())));
    let partitions = if omit_partitions {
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

  let shared_params = export_share_groups(plans, active_share_groups)?;
  let export = PartitionLayoutExport {
    alignment: entries,
    shared_params,
  };
  verify_round_trip(&export, &lengths, plans, active_share_groups)?;
  Ok(export)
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
  active_share_groups: &[ShareGroup],
) -> Result<Option<Vec<ShareGroupLayout>>, Report> {
  if active_share_groups.is_empty() {
    return Ok(None);
  }
  let all_members: Vec<usize> = (0..plans.len()).collect();
  let by_alignment: BTreeMap<usize, Vec<usize>> = plans
    .iter()
    .enumerate()
    .map(|(index, plan)| (plan.layout.alignment, index))
    .into_group_map()
    .into_iter()
    .collect();

  let exported = active_share_groups
    .iter()
    .enumerate()
    .map(|(group_idx, group)| {
      // Omit `partitions` only when a single share group covers every partition in the exported layout.
      // Layout-only replay refits every partition as `infer`, so omitting `partitions` on a subset of
      // partitions (e.g. when another partition originally used a fixed model) would silently expand the group.
      if active_share_groups.len() == 1 && group.members == all_members {
        return Ok(ShareGroupLayout {
          partitions: None,
          params: group.params.params(),
        });
      }
      let member_set: BTreeSet<usize> = group.members.iter().copied().collect();
      let mut covered_by_alignment = BTreeSet::new();
      let mut references = Vec::new();

      // If an entire alignment is contained in the share group and any of its partitions is unnamed or shares
      // its name with the alignment label, referencing the alignment label represents that subset unambiguously.
      for members in by_alignment.values() {
        if members.iter().all(|member| member_set.contains(member)) {
          let alignment_label = plans[members[0]].layout.alignment_label().label();
          let needs_alignment_ref = members.iter().any(|&member| {
            plans[member].layout.name.is_none()
              || (members.len() > 1 && plans[member].layout.name.as_deref() == Some(alignment_label.as_str()))
          });
          if needs_alignment_ref {
            references.push(alignment_label);
            covered_by_alignment.extend(members.iter().copied());
          }
        }
      }

      for &member in &group.members {
        if covered_by_alignment.contains(&member) {
          continue;
        }
        let Some(name) = plans.get(member).and_then(|plan| plan.layout.name.clone()) else {
          return Err(make_internal_report!(
            "Cannot export layout-only share group {}: partition {} is unnamed and cannot be referenced \
             unambiguously in a partial share group",
            group_idx + 1,
            member + 1
          ));
        };
        references.push(name);
      }

      Ok(ShareGroupLayout {
        partitions: Some(references),
        params: group.params.params(),
      })
    })
    .try_collect()?;
  Ok(Some(exported))
}

fn verify_round_trip(
  export: &PartitionLayoutExport,
  lengths: &[usize],
  expected_plans: &[PartitionPlan],
  expected_share_groups: &[ShareGroup],
) -> Result<(), Report> {
  let replayed_plans = replay_export_plans(export, lengths, GtrModel::Infer)
    .wrap_err("Exported partition layout failed round-trip rule resolution")?;
  if replayed_plans.len() != expected_plans.len() {
    return Err(make_internal_report!(
      "Exported partition layout resolved to {} partitions, expected {}",
      replayed_plans.len(),
      expected_plans.len()
    ));
  }
  for (orig, rep) in izip!(expected_plans, &replayed_plans) {
    if rep.layout.alignment != orig.layout.alignment
      || rep.layout.number != orig.layout.number
      || rep.layout.name != orig.layout.name
      || rep.layout.columns != orig.layout.columns
    {
      return Err(make_internal_report!(
        "Exported partition layout changed {} on replay (got {})",
        orig.layout.label(),
        rep.layout.label()
      ));
    }
  }

  let share_spec = match &export.shared_params {
    None => ShareSpec::Default,
    Some(groups) => ShareSpec::Groups(
      groups
        .iter()
        .map(|group| ShareGroupSpec {
          partitions: group.partitions.clone(),
          params: SharedParams::from_params(group.params.iter().copied()),
        })
        .collect(),
    ),
  };
  let replayed_groups = share_groups(&share_spec, &replayed_plans)
    .map_err(|err| make_internal_report!("Exported partition layout cannot be replayed faithfully: {err}"))?;
  let expected_sig: Vec<(&[usize], SharedParams)> = expected_share_groups
    .iter()
    .map(|group| (group.members.as_slice(), group.params))
    .collect();
  let replayed_sig: Vec<(&[usize], SharedParams)> = replayed_groups
    .iter()
    .map(|group| (group.members.as_slice(), group.params))
    .collect();
  if replayed_sig != expected_sig {
    return Err(make_internal_report!(
      "Exported partition layout changed share-group membership on replay (expected {expected_sig:?}, got {replayed_sig:?})"
    ));
  }
  Ok(())
}

fn replay_export_plans(
  export: &PartitionLayoutExport,
  lengths: &[usize],
  model: GtrModel,
) -> Result<Vec<PartitionPlan>, Report> {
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
  let items: Vec<AlignmentRules<'_>> = izip!(&export.alignment, lengths, &rule_specs)
    .enumerate()
    .map(|(idx, (entry, &length, specs))| AlignmentRules {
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

#[cfg(test)]
mod tests {
  use super::*;
  use crate::gtr::get_gtr::JC69Params;
  use crate::partition::hypervariable::{HypervariableParams, refine_plans_with_hypervariable};
  use crate::partition::resolve::PartitionOrigin;
  use pretty_assertions::assert_eq;
  use proptest::prelude::*;

  fn replay_export_and_groups(
    export: &PartitionLayoutExport,
    lengths: &[usize],
    model: GtrModel,
  ) -> Result<(Vec<PartitionPlan>, Vec<ShareGroup>), Report> {
    let plans = replay_export_plans(export, lengths, model)?;
    let spec = match &export.shared_params {
      None => ShareSpec::Default,
      Some(groups) => ShareSpec::Groups(
        groups
          .iter()
          .map(|group| ShareGroupSpec {
            partitions: group.partitions.clone(),
            params: SharedParams::from_params(group.params.iter().copied()),
          })
          .collect(),
      ),
    };
    let groups = share_groups(&spec, &plans)?;
    Ok((plans, groups))
  }

  fn assert_round_trip_matches(
    export: &PartitionLayoutExport,
    lengths: &[usize],
    expected_plans: &[PartitionPlan],
    expected_groups: &[ShareGroup],
  ) -> Result<(), Report> {
    let (replayed_plans, replayed_groups) = replay_export_and_groups(export, lengths, GtrModel::Infer)?;
    assert_eq!(replayed_plans.len(), expected_plans.len());
    for (orig, rep) in izip!(expected_plans, &replayed_plans) {
      assert_eq!(rep.layout.alignment, orig.layout.alignment);
      assert_eq!(rep.layout.number, orig.layout.number);
      assert_eq!(rep.layout.name, orig.layout.name);
      assert_eq!(rep.layout.columns, orig.layout.columns);
    }
    let expected_sig: Vec<(&[usize], SharedParams)> = expected_groups
      .iter()
      .map(|g| (g.members.as_slice(), g.params))
      .collect();
    let replayed_sig: Vec<(&[usize], SharedParams)> = replayed_groups
      .iter()
      .map(|g| (g.members.as_slice(), g.params))
      .collect();
    assert_eq!(expected_sig, replayed_sig);
    Ok(())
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
    let replayed = replay_export_plans(&export, &[120], GtrModel::JC69(JC69Params::default()))?;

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

    drop(replay_export_plans(&export, &[119], GtrModel::Infer).unwrap_err());
    drop(replay_export_plans(&export, &[121], GtrModel::Infer).unwrap_err());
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
    let replayed = replay_export_plans(&export, &[100], GtrModel::Infer)?;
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
    // Covers every exported partition, so membership list is omitted for unambiguous replay.
    assert_eq!(exported_groups[0].partitions, None);
    assert_eq!(exported_groups[0].params, vec![SharedParam::ExchangeRates]);
    assert_round_trip_matches(&export, &[100], &resolution.partitions, &groups)?;
    Ok(())
  }

  #[test]
  fn test_export_rejects_partial_share_group_with_unnamed_partition_instead_of_expanding_membership()
  -> Result<(), Report> {
    let specs = vec![
      RuleSpec {
        name: None,
        selection: RuleSelection::Sites(vec!["1-40".parse()?]),
        model: Some(GtrModel::Infer),
        order: None,
      },
      RuleSpec {
        name: Some(RuleName::try_from("second".to_owned())?),
        selection: RuleSelection::Sites(vec!["41-80".parse()?]),
        model: Some(GtrModel::Infer),
        order: None,
      },
      RuleSpec {
        name: Some(RuleName::try_from("fixed".to_owned())?),
        selection: RuleSelection::Sites(vec!["81-120".parse()?]),
        model: Some(GtrModel::JC69(JC69Params::default())),
        order: None,
      },
    ];
    let resolution = resolve_rules(
      &[AlignmentRules {
        alignment: AlignmentLabel { number: 1, name: None },
        length: 120,
        coding: None,
        rules: Some(&specs),
      }],
      &RunDefaults {
        model: GtrModel::Infer,
        alphabet: None,
      },
    )?;
    // `partitions: None` originally selects only inferred partitions [0, 1], excluding JC69 partition [2].
    let groups = share_groups(
      &ShareSpec::Groups(vec![ShareGroupSpec {
        partitions: None,
        params: SharedParams {
          exchange_rates: true,
          frequencies: false,
        },
      }]),
      &resolution.partitions,
    )?;
    assert_eq!(groups[0].members, vec![0, 1]);

    // Exporting layout-only strips fixed models; omitting `partitions` would silently change [0, 1] -> [0, 1, 2],
    // and partition 0 is unnamed, so export must reject rather than corrupt sharing membership.
    let err = export_partition_layout(&[Path::new("aln.fasta")], &resolution.partitions, &groups).unwrap_err();
    assert!(
      err.to_string().contains("unnamed"),
      "unexpected error: {err:#}"
    );
    Ok(())
  }

  #[test]
  fn test_export_named_alignment_with_hypervariable_and_sharing_replays_without_ambiguity() -> Result<(), Report> {
    let base = vec![PartitionPlan {
      layout: PartitionLayout {
        number: 1,
        name: Some("seg1".to_owned()),
        alignment: 1,
        columns: (0..120).collect(),
        origin: PartitionOrigin {
          alignment_name: Some("seg1".to_owned()),
          ..PartitionOrigin::default()
        },
      },
      model: GtrModel::Infer,
    }];
    let mut hits = vec![1_usize; 120];
    hits[15] = 20;
    hits[75] = 24;
    let discovery =
      refine_plans_with_hypervariable(&base, 1, hits.len(), &hits, None, &HypervariableParams::default())?;
    assert_eq!(discovery.plans.len(), 2);
    let groups = share_groups(
      &ShareSpec::Groups(vec![ShareGroupSpec {
        partitions: None,
        params: SharedParams {
          exchange_rates: true,
          frequencies: false,
        },
      }]),
      &discovery.plans,
    )?;

    let export = export_partition_layout(&[Path::new("seg1.fasta")], &discovery.plans, &groups)?;
    assert_eq!(
      export.shared_params.as_ref().expect("share group")[0].partitions,
      None
    );
    assert_round_trip_matches(&export, &[120], &discovery.plans, &groups)?;
    Ok(())
  }

  #[test]
  fn test_export_multi_alignment_preserves_single_explicit_named_partition_identity() -> Result<(), Report> {
    let seg1_rules = vec![RuleSpec {
      name: Some(RuleName::try_from("gene".to_owned())?),
      selection: RuleSelection::Sites(vec!["1-60".parse()?]),
      model: None,
      order: None,
    }];
    let resolution = resolve_rules(
      &[
        AlignmentRules {
          alignment: AlignmentLabel {
            number: 1,
            name: Some("seg1".to_owned()),
          },
          length: 60,
          coding: None,
          rules: Some(&seg1_rules),
        },
        AlignmentRules {
          alignment: AlignmentLabel {
            number: 2,
            name: Some("seg2".to_owned()),
          },
          length: 60,
          coding: None,
          rules: None,
        },
        AlignmentRules {
          alignment: AlignmentLabel {
            number: 3,
            name: Some("seg3".to_owned()),
          },
          length: 60,
          coding: None,
          rules: None,
        },
      ],
      &RunDefaults {
        model: GtrModel::Infer,
        alphabet: None,
      },
    )?;
    let groups = share_groups(
      &ShareSpec::Groups(vec![ShareGroupSpec {
        partitions: Some(vec!["seg1/gene".to_owned(), "seg2".to_owned()]),
        params: SharedParams {
          exchange_rates: true,
          frequencies: true,
        },
      }]),
      &resolution.partitions,
    )?;

    let export = export_partition_layout(
      &[Path::new("seg1.fasta"), Path::new("seg2.fasta"), Path::new("seg3.fasta")],
      &resolution.partitions,
      &groups,
    )?;
    assert!(
      export.alignment[0].partitions.is_some(),
      "explicit single-partition rule seg1/gene must be preserved"
    );
    assert!(
      export.alignment[1].partitions.is_none(),
      "implicit whole-alignment seg2 keeps omitted partitions"
    );
    assert_round_trip_matches(&export, &[60, 60, 60], &resolution.partitions, &groups)?;
    Ok(())
  }

  #[derive(Clone, Debug)]
  struct LayoutCase {
    alignments: Vec<AlignmentCase>,
    run_hyper_on_first: bool,
    share_mode: ShareModeCase,
  }

  #[derive(Clone, Debug)]
  struct AlignmentCase {
    name: Option<String>,
    rules: Option<Vec<(Option<String>, bool)>>, // (rule_name, is_jc69)
  }

  #[derive(Clone, Debug)]
  enum ShareModeCase {
    None,
    AllInferred,
    FirstTwo,
  }

  fn gen_layout_case() -> impl Strategy<Value = LayoutCase> {
    let aln_name = |idx: usize| {
      prop_oneof![
        Just(None),
        Just(Some(format!("seg{idx}"))),
      ]
    };
    let rule_name = |tag: usize| {
      prop_oneof![
        Just(None),
        Just(Some(format!("r{tag}"))),
        Just(Some("seg1".to_owned())),
      ]
    };
    let aln = |idx: usize| {
      (
        aln_name(idx),
        prop_oneof![
          Just(None),
          (rule_name(idx * 10 + 1), any::<bool>()).prop_map(|r| Some(vec![r])),
          (
            (rule_name(idx * 10 + 1), any::<bool>()),
            (rule_name(idx * 10 + 2), any::<bool>()),
          )
            .prop_map(|(a, b)| Some(vec![a, b])),
        ],
      )
        .prop_map(|(name, rules)| AlignmentCase { name, rules })
    };
    let alignments = prop_oneof![
      aln(1).prop_map(|a| vec![a]),
      (aln(1), aln(2)).prop_map(|(a, b)| vec![a, b]),
    ];
    let share_mode = prop_oneof![
      Just(ShareModeCase::None),
      Just(ShareModeCase::AllInferred),
      Just(ShareModeCase::FirstTwo),
    ];
    (alignments, any::<bool>(), share_mode).prop_map(|(alignments, run_hyper_on_first, share_mode)| LayoutCase {
      alignments,
      run_hyper_on_first,
      share_mode,
    })
  }

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(120))]

    #[test]
    fn test_prop_export_layout_round_trip_invariant(case in gen_layout_case()) {
      const LEN: usize = 90;
      let mut all_specs: Vec<Option<Vec<RuleSpec>>> = Vec::new();
      for aln in &case.alignments {
        let specs = aln.rules.as_ref().map(|rules| {
          if rules.len() == 1 {
            let (name, is_jc69) = &rules[0];
            vec![RuleSpec {
              name: name.as_ref().map(|n| RuleName::try_from(n.clone()).unwrap()),
              selection: RuleSelection::Sites(vec!["1-90".parse().unwrap()]),
              model: is_jc69.then(|| GtrModel::JC69(JC69Params::default())),
              order: None,
            }]
          } else {
            let (n0, j0) = &rules[0];
            let (n1, j1) = &rules[1];
            vec![
              RuleSpec {
                name: n0.as_ref().map(|n| RuleName::try_from(n.clone()).unwrap()),
                selection: RuleSelection::Sites(vec!["1-45".parse().unwrap()]),
                model: j0.then(|| GtrModel::JC69(JC69Params::default())),
                order: None,
              },
              RuleSpec {
                name: n1.as_ref().map(|n| RuleName::try_from(n.clone()).unwrap()),
                selection: RuleSelection::Sites(vec!["46-90".parse().unwrap()]),
                model: j1.then(|| GtrModel::JC69(JC69Params::default())),
                order: None,
              },
            ]
          }
        });
        all_specs.push(specs);
      }

      let items: Vec<AlignmentRules<'_>> = izip!(&case.alignments, &all_specs)
        .enumerate()
        .map(|(idx, (aln, specs))| AlignmentRules {
          alignment: AlignmentLabel {
            number: idx + 1,
            name: aln.name.clone(),
          },
          length: LEN,
          coding: None,
          rules: specs.as_deref(),
        })
        .collect();
      let Ok(resolution) = resolve_rules(
        &items,
        &RunDefaults {
          model: GtrModel::Infer,
          alphabet: None,
        },
      ) else {
        return Ok(());
      };

      let mut plans = resolution.partitions;
      if case.run_hyper_on_first && case.alignments.len() == 1 {
        let mut hits = vec![1_usize; LEN];
        hits[10] = 22;
        hits[60] = 25;
        if let Ok(discovery) =
          refine_plans_with_hypervariable(&plans, 1, LEN, &hits, None, &HypervariableParams::default())
        {
          plans = discovery.plans;
        }
      }

      let share_spec = match case.share_mode {
        ShareModeCase::None => ShareSpec::None,
        ShareModeCase::AllInferred => ShareSpec::Groups(vec![ShareGroupSpec {
          partitions: None,
          params: SharedParams {
            exchange_rates: true,
            frequencies: false,
          },
        }]),
        ShareModeCase::FirstTwo => {
          let names: Option<Vec<String>> = plans.iter().take(2).map(|p| p.layout.name.clone()).collect();
          match names {
            Some(names) if names.len() == 2 => ShareSpec::Groups(vec![ShareGroupSpec {
              partitions: Some(names),
              params: SharedParams {
                exchange_rates: true,
                frequencies: true,
              },
            }]),
            _ => ShareSpec::None,
          }
        },
      };
      let Ok(groups) = share_groups(&share_spec, &plans) else {
        return Ok(());
      };

      let paths: Vec<PathBuf> = (1..=case.alignments.len())
        .map(|n| PathBuf::from(format!("aln{n}.fasta")))
        .collect();
      let path_refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
      let lengths = vec![LEN; case.alignments.len()];

      // Invariant: whenever export succeeds, replay MUST succeed and match identities, columns, order, and sharing.
      if let Ok(export) = export_partition_layout(&path_refs, &plans, &groups) {
        assert_round_trip_matches(&export, &lengths, &plans, &groups).unwrap();
      }
    }
  }
}
