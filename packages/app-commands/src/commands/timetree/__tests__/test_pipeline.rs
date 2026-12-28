#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::project_root;
  use crate::commands::shared::alignment::AlignmentArgs;
  use crate::commands::shared::metadata::MetadataArgs;
  use crate::commands::shared::output_args::TimetreeOutputSelectionArgs;
  use crate::commands::shared::output_args::{OutputCoreArgs, TimetreeOutputSelection};
  use crate::commands::shared::seed::SeedArgs;
  use crate::commands::shared::topology_order_args::{TopologyOrderArg, TopologyOrderArgs};
  use crate::commands::shared::tree_input::TreeArgs;
  use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
  use crate::commands::timetree::coalescent::{CoalescentArg, parse_coalescent};
  use crate::commands::timetree::run::run_timetree_estimation;
  use app_output::table_output::table_read_file;
  use eyre::{Report, WrapErr};
  use helpers::{coalescent_node_dates, count_leaves, run_timetree_with_coalescent};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use std::collections::BTreeMap;
  use std::fs::read_to_string;
  use tempfile::{TempDir, tempdir};
  use treetime::cancel::NoopCancel;
  use treetime::progress::NoopProgress;
  use treetime::timetree::coalescent::CoalescentSegmentRow;
  use treetime_io::auspice_types::{AuspiceTree, AuspiceTreeNode};
  use treetime_io::nwk::nwk_read_file;
  use treetime_utils::io::json::{json_read_file, json_value_read_file};
  use treetime_utils::{make_report, pretty_assert_map_ulps_eq, pretty_assert_ulps_eq};

  #[test]
  fn test_pipeline_timetree_convergence() -> Result<(), Report> {
    let root = project_root();
    let output = tempdir().wrap_err("When creating a temporary directory")?;
    let tracelog_path = output.path().join("tracelog.csv");

    let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw {
      alignment: AlignmentArgs {
        alignment: vec![root.join("data/flu/h3n2/20/aln.fasta.xz").into()],
      },
      tree: TreeArgs {
        tree: Some(root.join("data/flu/h3n2/20/tree.nwk")),
      },
      metadata: MetadataArgs {
        metadata: Some(root.join("data/flu/h3n2/20/metadata.tsv")),
      },
      max_iter: 3,
      output: OutputCoreArgs {
        output_all: Some(output.path().to_path_buf()),
        ..OutputCoreArgs::default()
      },
      output_tracelog: Some(tracelog_path.clone()),
      seed_args: SeedArgs { seed: Some(7) },
      ..TreetimeTimetreeArgsRaw::default()
    })?;

    run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let csv_content = read_to_string(&tracelog_path).wrap_err("When reading the trace log")?;
    let lines: Vec<&str> = csv_content.lines().collect();
    assert!(lines.len() >= 2, "Tracelog must have header + at least 1 data row");

    let header = lines[0];
    let expected_header =
      "n_diff,n_resolved,max_time_change,rms_time_change,n_date_presence_changes,log_lh_seq,log_lh_time,log_lh_coal";
    assert_eq!(expected_header, header);

    let fields: Vec<&str> = lines[1].split(',').collect();
    let columns: Vec<&str> = header.split(',').collect();
    assert_eq!(columns.len(), fields.len());

    let col = |name: &str| {
      columns
        .iter()
        .position(|c| *c == name)
        .unwrap_or_else(|| panic!("Column '{name}' not found in header"))
    };
    let log_lh_seq: f64 = fields[col("log_lh_seq")]
      .parse()
      .expect("log_lh_seq must be a valid number");
    let log_lh_time: f64 = fields[col("log_lh_time")]
      .parse()
      .expect("log_lh_time must be a valid number");
    assert!(
      log_lh_seq < 0.0,
      "Sequence log-likelihood must be negative, got {log_lh_seq}"
    );
    assert!(
      log_lh_time.is_finite(),
      "Node-time log-likelihood must be finite, got {log_lh_time}"
    );

    let input_tree = nwk_read_file(root.join("data/flu/h3n2/20/tree.nwk"))?;
    let time_tree = nwk_read_file(output.path().join("timetree.nwk"))?;
    assert_eq!(
      input_tree.graph.get_leaves().count(),
      time_tree.graph.get_leaves().count(),
      "the time tree keeps every sample of the input tree"
    );
    assert!(
      output.path().join("timetree.nexus").exists(),
      "Output nexus file must exist"
    );
    let divergence_tree = nwk_read_file(output.path().join("timetree.divergence.nwk"))?;
    assert_eq!(
      time_tree.graph.get_leaves().count(),
      divergence_tree.graph.get_leaves().count(),
      "the divergence tree is a default output with every sample of the time tree"
    );
    assert!(
      output.path().join("timetree.divergence.nexus").exists(),
      "the divergence Nexus tree is a default output"
    );

    Ok(())
  }

  #[test]
  fn test_pipeline_timetree_topology_order_applies_to_auspice() -> Result<(), Report> {
    let root = project_root();
    let output = tempdir().wrap_err("When creating a temporary directory")?;
    let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw {
      alignment: AlignmentArgs {
        alignment: vec![root.join("data/flu/h3n2/20/aln.fasta.xz").into()],
      },
      tree: TreeArgs {
        tree: Some(root.join("data/flu/h3n2/20/tree.nwk")),
      },
      metadata: MetadataArgs {
        metadata: Some(root.join("data/flu/h3n2/20/metadata.tsv")),
      },
      max_iter: 0,
      output: OutputCoreArgs {
        output_all: Some(output.path().to_path_buf()),
        ..OutputCoreArgs::default()
      },
      output_selection: TimetreeOutputSelectionArgs {
        output_selection: vec![TimetreeOutputSelection::Auspice],
      },
      topology_order: TopologyOrderArgs {
        topology_order: Some(TopologyOrderArg::DescendantCountReverse),
        ..TopologyOrderArgs::default()
      },
      seed_args: SeedArgs { seed: Some(7) },
      ..TreetimeTimetreeArgsRaw::default()
    })?;

    run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let tree: AuspiceTree = json_read_file(output.path().join("timetree.auspice.json"))?;
    let actual = tree.tree.children.iter().map(count_leaves).collect::<Vec<_>>();
    let mut expected = actual.clone();
    expected.sort_unstable_by(|left, right| right.cmp(left));
    assert_eq!(expected, actual);

    Ok(())
  }

  #[test]
  fn test_pipeline_timetree_writes_coalescent_outputs() -> Result<(), Report> {
    let root = project_root();
    let output = tempdir().wrap_err("When creating a temporary directory")?;
    let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw {
      alignment: AlignmentArgs {
        alignment: vec![root.join("data/flu/h3n2/20/aln.fasta.xz").into()],
      },
      tree: TreeArgs {
        tree: Some(root.join("data/flu/h3n2/20/tree.nwk")),
      },
      metadata: MetadataArgs {
        metadata: Some(root.join("data/flu/h3n2/20/metadata.tsv")),
      },
      max_iter: 3,
      coalescent: Some(CoalescentArg::Skyline),
      output: OutputCoreArgs {
        output_all: Some(output.path().to_path_buf()),
        ..OutputCoreArgs::default()
      },
      output_coalescent_json: Some(output.path().join("timetree.coalescent.json")),
      seed_args: SeedArgs { seed: Some(7) },
      ..TreetimeTimetreeArgsRaw::default()
    })?;

    run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let tsv_path = output.path().join("timetree.coalescent.tsv");
    assert!(tsv_path.exists(), "default --output-all must write the coalescent TSV");

    let doc = json_value_read_file(output.path().join("timetree.coalescent.json"))?;
    assert_eq!("skyline", doc["inputs"]["mode"]);
    assert!(
      doc["outputs"]["segments"]
        .as_array()
        .is_some_and(|segments| !segments.is_empty()),
      "a skyline run must report at least one coalescent segment"
    );

    Ok(())
  }

  #[test]
  fn test_pipeline_timetree_coalescent_in_substitutions_per_site_equals_its_time_at_a_fixed_clock_rate()
  -> Result<(), Report> {
    let clock_rate = 0.004;
    let substitutions = 0.01;

    let in_substitutions = coalescent_node_dates(&substitutions.to_string(), Some(clock_rate))?;
    let in_years = coalescent_node_dates(&format!("{}y", substitutions / clock_rate), Some(clock_rate))?;

    pretty_assert_map_ulps_eq!(in_years, in_substitutions, max_ulps = 1);
    Ok(())
  }

  #[test]
  fn test_pipeline_timetree_coalescent_in_years_keeps_its_time_scale_while_the_clock_rate_is_inferred()
  -> Result<(), Report> {
    let years = 2.56;
    let output = run_timetree_with_coalescent(&format!("{years}y"), None)?;

    let rows: Vec<CoalescentSegmentRow> = table_read_file(&output.path().join("timetree.coalescent.tsv"))?;
    let actual = rows.iter().map(|row| row.tc_value).collect_vec();

    let expected = [years];
    pretty_assert_ulps_eq!(expected.as_slice(), actual.as_slice(), max_ulps = 1);
    Ok(())
  }

  mod helpers {
    use super::*;

    pub(super) fn count_leaves(node: &AuspiceTreeNode) -> usize {
      if node.children.is_empty() {
        1
      } else {
        node.children.iter().map(count_leaves).sum()
      }
    }

    pub(super) fn coalescent_node_dates(
      coalescent: &str,
      clock_rate: Option<f64>,
    ) -> Result<BTreeMap<String, f64>, Report> {
      let output = run_timetree_with_coalescent(coalescent, clock_rate)?;
      let node_data = json_value_read_file(output.path().join("timetree.node-data.json"))?;
      let nodes = node_data["nodes"]
        .as_object()
        .ok_or_else(|| make_report!("The augur node data has no nodes"))?;
      nodes
        .iter()
        .map(|(name, node)| {
          let date = node["numdate"]
            .as_f64()
            .ok_or_else(|| make_report!("Node {name} has no numdate"))?;
          Ok((name.clone(), date))
        })
        .collect()
    }

    pub(super) fn run_timetree_with_coalescent(coalescent: &str, clock_rate: Option<f64>) -> Result<TempDir, Report> {
      let root = project_root();
      let output = tempdir().wrap_err("When creating a temporary directory")?;
      let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw {
        alignment: AlignmentArgs {
          alignment: vec![root.join("data/flu/h3n2/20/aln.fasta.xz").into()],
        },
        tree: TreeArgs {
          tree: Some(root.join("data/flu/h3n2/20/tree.nwk")),
        },
        metadata: MetadataArgs {
          metadata: Some(root.join("data/flu/h3n2/20/metadata.tsv")),
        },
        max_iter: 2,
        clock_rate,
        coalescent: Some(parse_coalescent(coalescent)?),
        output: OutputCoreArgs {
          output_all: Some(output.path().to_path_buf()),
          ..OutputCoreArgs::default()
        },
        seed_args: SeedArgs { seed: Some(7) },
        ..TreetimeTimetreeArgsRaw::default()
      })?;

      run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
      Ok(output)
    }
  }
}
