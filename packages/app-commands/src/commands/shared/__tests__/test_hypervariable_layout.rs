#[cfg(test)]
mod tests {
  use crate::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw};
  use crate::commands::ancestral::run::run_ancestral_reconstruction;
  use crate::commands::build::args::{TreetimeBuildArgs, TreetimeBuildArgsRaw};
  use crate::commands::build::run::run_build;
  use crate::commands::homoplasy::args::{TreetimeHomoplasyArgs, TreetimeHomoplasyArgsRaw};
  use crate::commands::homoplasy::run::run_homoplasy;
  use crate::commands::optimize::args::{TreetimeOptimizeArgs, TreetimeOptimizeArgsRaw};
  use crate::commands::optimize::run::run_optimize;
  use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
  use crate::commands::timetree::run::run_timetree_estimation;
  use crate::config::load::{check_command_config, load_config_document, merge_value, read_settings};
  use crate::config::schema::command_schema;
  use crate::config::source::ConfigSource;
  use deser::Serialize;
  use deser::de::DeserializeOwned;
  use eyre::{Report, WrapErr};
  use pretty_assertions::assert_eq;
  use schemars::JsonSchema;
  use serde_json::{Value, json};
  use std::fmt::Write as _;
  use std::path::Path;
  use tempfile::tempdir;
  use treetime::cancel::NoopCancel;
  use treetime::progress::NoopProgress;
  use treetime_utils::io::fs::read_file_to_string;
  use treetime_utils::io::json::json_value_read_str;

  const SEED: u64 = 7;
  const SEQ_LEN: usize = 120;
  const N_TAXA: usize = 20;

  /// Deterministic 20-taxon, 120-site nucleotide alignment with two 60-bp CDSs (`geneA`: 1..=60, `geneB`: 61..=120),
  /// sparse phylogenetic substitutions, two strongly hypervariable sites (1-based 15 and 75), a 4-bp deletion
  /// crossing regular and hypervariable columns (1-based 13..=16) in two sister taxa, and a missing-data stretch.
  fn make_alignment(with_outliers: bool) -> Vec<(String, String)> {
    let base: Vec<u8> = (0..SEQ_LEN)
      .map(|col| match col % 4 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
      })
      .collect();
    let alt = |c: u8, shift: usize| -> u8 {
      const BASES: [u8; 4] = *b"ACGT";
      let idx = BASES.iter().position(|&b| b == c).unwrap_or(0);
      BASES[(idx + shift) % 4]
    };

    let mut records = Vec::with_capacity(N_TAXA);
    for taxon in 0..N_TAXA {
      let mut seq = base.clone();
      // 4 deep clades (5 taxa each) with 2 synapomorphies per clade, split across geneA and geneB
      let clade = taxon.div_euclid(5);
      let sub = taxon % 5;
      let clade_sites = [clade * 6 + 2, 60 + clade * 6 + 3];
      for site in clade_sites {
        seq[site] = alt(seq[site], 1);
      }
      // Subclade mutations (taxa 2..5 in each clade share a site; taxa 3..5 share another)
      if sub >= 2 {
        let site = 26 + clade * 4;
        seq[site] = alt(seq[site], 2);
      }
      if sub >= 3 {
        let site = 86 + clade * 4;
        seq[site] = alt(seq[site], 3);
      }
      // One unique tip mutation per taxon on distinct sites (never colliding with hypervariable sites 14 / 74)
      let tip_site = if taxon < 10 { 42 + taxon } else { 102 + (taxon - 10) };
      seq[tip_site] = alt(seq[tip_site], 1 + (taxon % 3));

      if with_outliers {
        // Hypervariable sites: 0-based 14 (1-based 15, inside geneA) and 74 (1-based 75, inside geneB)
        // Cycle states across non-adjacent taxa so parsimony puts >= 10 independent hits on each site
        seq[14] = alt(base[14], (taxon * 3 + 1) % 4);
        seq[74] = alt(base[74], (taxon * 2 + 1) % 4);
      }

      // Deletion crossing regular (12, 13, 15) and hypervariable (14) columns on two sister tips (taxa 3 & 4)
      if taxon == 3 || taxon == 4 {
        for slot in &mut seq[12..16] {
          *slot = b'-';
        }
      }
      // Missing-data block on one tip
      if taxon == 8 {
        for slot in &mut seq[32..38] {
          *slot = b'N';
        }
      }

      records.push((
        format!("t{taxon:02}"),
        String::from_utf8(seq).expect("valid ASCII bases"),
      ));
    }
    records
  }

  fn write_fasta(path: &Path, records: &[(String, String)]) -> Result<(), Report> {
    let mut text = String::new();
    for (name, seq) in records {
      text.push('>');
      text.push_str(name);
      text.push('\n');
      text.push_str(seq);
      text.push('\n');
    }
    std::fs::write(path, text).wrap_err("When writing FASTA fixture")
  }

  fn write_gff3(path: &Path) -> Result<(), Report> {
    let gff = "\
##gff-version 3
##sequence-region seq 1 120
seq\ttest\tCDS\t1\t60\t.\t+\t0\tID=geneA;Name=geneA
seq\ttest\tCDS\t61\t120\t.\t+\t0\tID=geneB;Name=geneB
";
    std::fs::write(path, gff).wrap_err("When writing GFF3 fixture")
  }

  fn write_dates(path: &Path) -> Result<(), Report> {
    let mut text = String::from("name\tdate\n");
    for taxon in 0..N_TAXA {
      let clade = taxon.div_euclid(5);
      let sub = taxon % 5;
      let year = 2020.0 + f64::from(u32::try_from(clade).expect("small")) * 0.2 + f64::from(u32::try_from(sub).expect("small")) * 0.05;
      writeln!(text, "t{taxon:02}\t{year:.2}").expect("writing to String");
    }
    std::fs::write(path, text).wrap_err("When writing dates TSV fixture")
  }

  fn load_raw_with_config<T>(config_path: &Path, overlay: &Value) -> Result<T, Report>
  where
    T: Serialize + DeserializeOwned + Default + JsonSchema,
  {
    let text = read_file_to_string(config_path)?;
    let source = ConfigSource::new(config_path.display().to_string(), text.clone());
    let mut merged = load_config_document::<T>(&source, &text, config_path.parent())?;
    let schema = command_schema::<T>();
    check_command_config(&source, &merged, &schema)?;
    merge_value(&mut merged, overlay);
    check_command_config(&source, &merged, &schema)?;
    read_settings(&merged)
  }

  fn raw_from_json<T>(value: &Value) -> Result<T, Report>
  where
    T: Serialize + DeserializeOwned + Default + JsonSchema,
  {
    let text = serde_json::to_string(value)?;
    let source = ConfigSource::new("inline.json", text.clone());
    let merged = load_config_document::<T>(&source, &text, None)?;
    check_command_config(&source, &merged, &command_schema::<T>())?;
    read_settings(&merged)
  }

  fn without_provenance(text: String) -> Result<Value, Report> {
    let mut value = json_value_read_str(text)?;
    if let Some(fields) = value.as_object_mut() {
      fields.remove("tree_build");
      fields.remove("alignment");
      fields.remove("input_tree");
    }
    Ok(value)
  }

  fn normalize_model_paths(text: String) -> Result<Value, Report> {
    let mut value = json_value_read_str(text)?;
    if let Some(alignments) = value.get_mut("alignments").and_then(Value::as_array_mut) {
      for entry in alignments {
        if let Some(obj) = entry.as_object_mut() {
          obj.remove("path");
        }
      }
    }
    Ok(value)
  }

  fn cds_alignment_item(fasta: &Path, gff: &Path) -> Value {
    json!({
      "path": fasta.display().to_string(),
      "annotation": gff.display().to_string(),
      "partitions": "cds",
    })
  }

  fn profiled_hyper_builder() -> Value {
    json!({
      "native-parsimony": {
        "scoring": "profiled-directed",
        "hypervariable_partition": true,
      }
    })
  }

  #[test]
  fn test_build_optimize_ancestral_homoplasy_timetree_integrated_vs_frozen_layout_replay() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let fasta = dir.path().join("aln.fasta");
    let gff = dir.path().join("ann.gff3");
    let dates = dir.path().join("dates.tsv");
    write_fasta(&fasta, &make_alignment(true))?;
    write_gff3(&gff)?;
    write_dates(&dates)?;

    // 1. Standalone `build` exports tree + YAML layout + JSON layout
    let built_nwk = dir.path().join("built.nwk");
    let layout_yaml = dir.path().join("layout.yaml");
    let layout_json = dir.path().join("layout.json");
    let build_raw: TreetimeBuildArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_tree_nwk": built_nwk.display().to_string(),
      "output_partitions": layout_yaml.display().to_string(),
    }))?;
    run_build(&TreetimeBuildArgs::try_from(build_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    // Also test JSON export format
    let build_json_raw: TreetimeBuildArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_tree_nwk": dir.path().join("built_j.nwk").display().to_string(),
      "output_partitions": layout_json.display().to_string(),
    }))?;
    run_build(&TreetimeBuildArgs::try_from(build_json_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    let layout_doc = json_value_read_str(read_file_to_string(&layout_json)?)?;
    let exported_rules = layout_doc["alignment"][0]["partitions"]
      .as_array()
      .expect("exported partitions array");
    assert_eq!(exported_rules.len(), 3, "geneA, geneB, and hypervariable");
    assert_eq!(exported_rules[2]["name"], json!("hypervariable"));
    let exported_shared = layout_doc["shared_params"]
      .as_array()
      .expect("default CDS sharing preserved");
    assert_eq!(exported_shared.len(), 1);
    assert_eq!(exported_shared[0]["partitions"], json!(["geneA", "geneB"]));

    // 1b. Standalone `build` can replay a layout containing `shared_params` and preserve it on re-export
    let re_exported_json = dir.path().join("re_exported.json");
    let replay_build_raw: TreetimeBuildArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree_builder": "native-parsimony",
        "seed": SEED,
        "output_tree_nwk": dir.path().join("rebuilt.nwk").display().to_string(),
        "output_partitions": re_exported_json.display().to_string(),
      }),
    )?;
    run_build(
      &TreetimeBuildArgs::try_from(replay_build_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;
    assert_eq!(
      layout_doc,
      json_value_read_str(read_file_to_string(&re_exported_json)?)?,
      "standalone build preserves exported partitions, order, and shared_params on replay"
    );

    // 2. Optimize: integrated --build-tree vs supplied-tree replay with layout.yaml
    let opt_int_model = dir.path().join("opt_int.model.json");
    let opt_int_nwk = dir.path().join("opt_int.nwk");
    let opt_int_trace = dir.path().join("opt_int.trace.tsv");
    let opt_int_node = dir.path().join("opt_int.node.json");
    let opt_int_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_model": opt_int_model.display().to_string(),
      "output_tree_nwk": opt_int_nwk.display().to_string(),
      "output_tracelog": opt_int_trace.display().to_string(),
      "output_node_data": opt_int_node.display().to_string(),
    }))?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let opt_rep_model = dir.path().join("opt_rep.model.json");
    let opt_rep_nwk = dir.path().join("opt_rep.nwk");
    let opt_rep_trace = dir.path().join("opt_rep.trace.tsv");
    let opt_rep_node = dir.path().join("opt_rep.node.json");
    let opt_rep_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": opt_rep_model.display().to_string(),
        "output_tree_nwk": opt_rep_nwk.display().to_string(),
        "output_tracelog": opt_rep_trace.display().to_string(),
        "output_node_data": opt_rep_node.display().to_string(),
      }),
    )?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    assert_eq!(
      normalize_model_paths(read_file_to_string(&opt_int_model)?)?,
      normalize_model_paths(read_file_to_string(&opt_rep_model)?)?,
      "optimize model, site owners, and share groups match"
    );
    assert_eq!(
      read_file_to_string(&opt_int_trace)?,
      read_file_to_string(&opt_rep_trace)?,
      "optimize per-iteration log-likelihoods match"
    );
    assert_eq!(read_file_to_string(&opt_int_nwk)?, read_file_to_string(&opt_rep_nwk)?);
    assert_eq!(
      without_provenance(read_file_to_string(&opt_int_node)?)?,
      without_provenance(read_file_to_string(&opt_rep_node)?)?,
    );

    // 3. Ancestral: integrated --build-tree vs supplied-tree replay (also exercises deletion crossing regular + hypervariable)
    let anc_int_model = dir.path().join("anc_int.model.json");
    let anc_int_node = dir.path().join("anc_int.node.json");
    let anc_int_seq = dir.path().join("anc_int.fasta");
    let anc_int_raw: TreetimeAncestralArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_model": anc_int_model.display().to_string(),
      "output_node_data": anc_int_node.display().to_string(),
      "output_sequences": anc_int_seq.display().to_string(),
    }))?;
    run_ancestral_reconstruction(&TreetimeAncestralArgs::try_from(anc_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let anc_rep_model = dir.path().join("anc_rep.model.json");
    let anc_rep_node = dir.path().join("anc_rep.node.json");
    let anc_rep_seq = dir.path().join("anc_rep.fasta");
    let anc_rep_raw: TreetimeAncestralArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": anc_rep_model.display().to_string(),
        "output_node_data": anc_rep_node.display().to_string(),
        "output_sequences": anc_rep_seq.display().to_string(),
      }),
    )?;
    run_ancestral_reconstruction(&TreetimeAncestralArgs::try_from(anc_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    assert_eq!(
      normalize_model_paths(read_file_to_string(&anc_int_model)?)?,
      normalize_model_paths(read_file_to_string(&anc_rep_model)?)?,
    );
    assert_eq!(
      without_provenance(read_file_to_string(&anc_int_node)?)?,
      without_provenance(read_file_to_string(&anc_rep_node)?)?,
    );
    assert_eq!(read_file_to_string(&anc_int_seq)?, read_file_to_string(&anc_rep_seq)?);

    // 4. Homoplasy: integrated --build-tree vs supplied-tree replay
    let hom_int_stats = dir.path().join("hom_int.stats.json");
    let hom_int_nwk = dir.path().join("hom_int.nwk");
    let hom_int_raw: TreetimeHomoplasyArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_homoplasy_stats": hom_int_stats.display().to_string(),
      "output_tree_nwk": hom_int_nwk.display().to_string(),
    }))?;
    run_homoplasy(&TreetimeHomoplasyArgs::try_from(hom_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let hom_rep_stats = dir.path().join("hom_rep.stats.json");
    let hom_rep_nwk = dir.path().join("hom_rep.nwk");
    let hom_rep_raw: TreetimeHomoplasyArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_homoplasy_stats": hom_rep_stats.display().to_string(),
        "output_tree_nwk": hom_rep_nwk.display().to_string(),
      }),
    )?;
    run_homoplasy(&TreetimeHomoplasyArgs::try_from(hom_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    assert_eq!(
      json_value_read_str(read_file_to_string(&hom_int_stats)?)?,
      json_value_read_str(read_file_to_string(&hom_rep_stats)?)?,
      "homoplasy statistics match between integrated build and frozen-layout replay"
    );
    assert_eq!(read_file_to_string(&hom_int_nwk)?, read_file_to_string(&hom_rep_nwk)?);

    // 5. Timetree: integrated --build-tree vs supplied-tree replay
    let tt_int_model = dir.path().join("tt_int.model.json");
    let tt_int_dates = dir.path().join("tt_int.dates.tsv");
    let tt_int_nwk = dir.path().join("tt_int.nwk");
    let tt_int_raw: TreetimeTimetreeArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "metadata": dates.display().to_string(),
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "branch_length_mode": "marginal",
      "representation": "sparse",
      "keep_root": true,
      "keep_polytomies": true,
      "seed": SEED,
      "output_model": tt_int_model.display().to_string(),
      "output_dates": tt_int_dates.display().to_string(),
      "output_tree_nwk": tt_int_nwk.display().to_string(),
    }))?;
    run_timetree_estimation(&TreetimeTimetreeArgs::try_from(tt_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let tt_rep_model = dir.path().join("tt_rep.model.json");
    let tt_rep_dates = dir.path().join("tt_rep.dates.tsv");
    let tt_rep_nwk = dir.path().join("tt_rep.nwk");
    let tt_rep_raw: TreetimeTimetreeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "metadata": dates.display().to_string(),
        "branch_length_mode": "marginal",
        "representation": "sparse",
        "keep_root": true,
        "keep_polytomies": true,
        "seed": SEED,
        "output_model": tt_rep_model.display().to_string(),
        "output_dates": tt_rep_dates.display().to_string(),
        "output_tree_nwk": tt_rep_nwk.display().to_string(),
      }),
    )?;
    run_timetree_estimation(&TreetimeTimetreeArgs::try_from(tt_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    assert_eq!(
      normalize_model_paths(read_file_to_string(&tt_int_model)?)?,
      normalize_model_paths(read_file_to_string(&tt_rep_model)?)?,
    );
    assert_eq!(read_file_to_string(&tt_int_dates)?, read_file_to_string(&tt_rep_dates)?);
    assert_eq!(read_file_to_string(&tt_int_nwk)?, read_file_to_string(&tt_rep_nwk)?);

    // 6. Independent model_document (--model-file) path reproduces ancestral reconstruction independently
    let doc_node = dir.path().join("doc_anc.node.json");
    let doc_seq = dir.path().join("doc_anc.fasta");
    let doc_raw: TreetimeAncestralArgsRaw = raw_from_json(&json!({
      "alignment": [fasta.display().to_string()],
      "tree": built_nwk.display().to_string(),
      "model_file": anc_int_model.display().to_string(),
      "representation": "sparse",
      "seed": SEED,
      "output_node_data": doc_node.display().to_string(),
      "output_sequences": doc_seq.display().to_string(),
    }))?;
    run_ancestral_reconstruction(&TreetimeAncestralArgs::try_from(doc_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    assert_eq!(
      without_provenance(read_file_to_string(&anc_int_node)?)?,
      without_provenance(read_file_to_string(&doc_node)?)?,
      "model-file path reproduces hypervariable-partitioned reconstruction independently"
    );
    assert_eq!(read_file_to_string(&anc_int_seq)?, read_file_to_string(&doc_seq)?);
    Ok(())
  }

  #[test]
  fn test_frozen_layout_replay_reordered_leaves_and_length_mismatch() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let records = make_alignment(true);
    let fasta = dir.path().join("aln.fasta");
    write_fasta(&fasta, &records)?;

    let built_nwk = dir.path().join("built.nwk");
    let layout_yaml = dir.path().join("layout.yaml");
    let opt_int_model = dir.path().join("opt_int.model.json");
    let opt_int_trace = dir.path().join("opt_int.trace.tsv");
    let opt_int_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [fasta.display().to_string()],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_inferred_tree_nwk": built_nwk.display().to_string(),
      "output_partitions": layout_yaml.display().to_string(),
      "output_model": opt_int_model.display().to_string(),
      "output_tracelog": opt_int_trace.display().to_string(),
    }))?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    // Reordered leaves in FASTA: overwrite alignment path in a copy of layout
    let reordered: Vec<(String, String)> = records.iter().rev().cloned().collect();
    let reordered_fasta = dir.path().join("reordered.fasta");
    write_fasta(&reordered_fasta, &reordered)?;
    let reordered_layout = dir.path().join("reordered_layout.yaml");
    let layout_text = read_file_to_string(&layout_yaml)?
      .replace(&fasta.display().to_string(), &reordered_fasta.display().to_string());
    std::fs::write(&reordered_layout, &layout_text)?;

    let opt_reord_model = dir.path().join("opt_reord.model.json");
    let opt_reord_trace = dir.path().join("opt_reord.trace.tsv");
    let opt_reord_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &reordered_layout,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": opt_reord_model.display().to_string(),
        "output_tracelog": opt_reord_trace.display().to_string(),
      }),
    )?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_reord_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    assert_eq!(
      normalize_model_paths(read_file_to_string(&opt_int_model)?)?,
      normalize_model_paths(read_file_to_string(&opt_reord_model)?)?,
    );
    assert_eq!(
      read_file_to_string(&opt_int_trace)?,
      read_file_to_string(&opt_reord_trace)?,
    );

    // Alignment length mismatch (truncated & extended) must fail cleanly on replay
    for (label, delta) in [("short", -1_isize), ("long", 1_isize)] {
      let mismatched: Vec<(String, String)> = records
        .iter()
        .map(|(name, seq)| {
          let edited = if delta < 0 {
            seq.chars().take(seq.len() - 1).collect()
          } else {
            format!("{seq}A")
          };
          (name.clone(), edited)
        })
        .collect();
      let bad_fasta = dir.path().join(format!("{label}.fasta"));
      write_fasta(&bad_fasta, &mismatched)?;
      let bad_layout = dir.path().join(format!("{label}_layout.yaml"));
      let bad_text = read_file_to_string(&layout_yaml)?
        .replace(&fasta.display().to_string(), &bad_fasta.display().to_string());
      std::fs::write(&bad_layout, bad_text)?;
      let bad_raw: TreetimeAncestralArgsRaw = load_raw_with_config(
        &bad_layout,
        &json!({
          "tree": built_nwk.display().to_string(),
          "output_tree_nwk": dir.path().join(format!("{label}.nwk")).display().to_string(),
        }),
      )?;
      let err = run_ancestral_reconstruction(
        &TreetimeAncestralArgs::try_from(bad_raw)?,
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )
      .unwrap_err();
      assert!(
        !err.to_string().is_empty(),
        "mismatched alignment length ({label}) should be rejected"
      );
    }
    Ok(())
  }

  #[test]
  fn test_hypervariable_name_collision_explicit_sharing_and_model_refitting() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let fasta = dir.path().join("aln.fasta");
    write_fasta(&fasta, &make_alignment(true))?;

    // User already defines a partition named "Hypervariable" (case-insensitive collision!) plus explicit sharing
    let built_nwk = dir.path().join("built.nwk");
    let layout_yaml = dir.path().join("layout.yaml");
    let opt_int_model = dir.path().join("opt_int.model.json");
    let opt_int_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [{
        "path": fasta.display().to_string(),
        "partitions": [
          { "name": "Hypervariable", "sites": ["1-60"] },
          { "name": "other", "sites": ["61-120"] }
        ]
      }],
      "shared_params": ["exchange-rates"],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_inferred_tree_nwk": built_nwk.display().to_string(),
      "output_partitions": layout_yaml.display().to_string(),
      "output_model": opt_int_model.display().to_string(),
    }))?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_int_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let int_model = normalize_model_paths(read_file_to_string(&opt_int_model)?)?;
    let names: Vec<&str> = int_model["models"]
      .as_array()
      .expect("models array")
      .iter()
      .filter_map(|m| m["name"].as_str())
      .collect();
    assert_eq!(names, vec!["Hypervariable", "other", "hypervariable_2"]);
    // All 3 partitions share exchange-rates (including the discovered hypervariable_2!)
    assert_eq!(int_model["shared_params"][0]["partitions"], json!([1, 2, 3]));

    // Replay with inferred model matches integrated run identically
    let opt_rep_model = dir.path().join("opt_rep.model.json");
    let opt_rep_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": opt_rep_model.display().to_string(),
      }),
    )?;
    run_optimize(&TreetimeOptimizeArgs::try_from(opt_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    assert_eq!(int_model, normalize_model_paths(read_file_to_string(&opt_rep_model)?)?);

    // Layout-only replay permits refitting with a different model (e.g. jc69 with shared_params: [none])
    let jc_model = dir.path().join("jc_rep.model.json");
    let jc_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "model": "jc69",
        "shared_params": ["none"],
        "representation": "sparse",
        "seed": SEED,
        "output_model": jc_model.display().to_string(),
      }),
    )?;
    run_optimize(&TreetimeOptimizeArgs::try_from(jc_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    let jc_doc = json_value_read_str(read_file_to_string(&jc_model)?)?;
    assert_eq!(jc_doc["models"].as_array().expect("models").len(), 3);
    assert_eq!(jc_doc["models"][2]["name"], json!("hypervariable_2"));
    assert_eq!(jc_doc["models"][2]["model_name"], json!("jc69"));

    // Replay never triggers discovery: exporting a 2-partition layout without hypervariable and replaying stays 2 partitions
    let plain_layout = dir.path().join("plain_layout.yaml");
    let plain_build_raw: TreetimeBuildArgsRaw = raw_from_json(&json!({
      "alignment": [{
        "path": fasta.display().to_string(),
        "partitions": [
          { "name": "left", "sites": ["1-60"] },
          { "name": "right", "sites": ["61-120"] }
        ]
      }],
      "tree_builder": "native-parsimony",
      "seed": SEED,
      "output_tree_nwk": dir.path().join("plain.nwk").display().to_string(),
      "output_partitions": plain_layout.display().to_string(),
    }))?;
    run_build(&TreetimeBuildArgs::try_from(plain_build_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;

    let plain_rep_model = dir.path().join("plain_rep.model.json");
    let plain_rep_raw: TreetimeAncestralArgsRaw = load_raw_with_config(
      &plain_layout,
      &json!({
        "tree": built_nwk.display().to_string(),
        "output_model": plain_rep_model.display().to_string(),
      }),
    )?;
    run_ancestral_reconstruction(
      &TreetimeAncestralArgs::try_from(plain_rep_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;
    let plain_doc = json_value_read_str(read_file_to_string(&plain_rep_model)?)?;
    assert_eq!(plain_doc["models"].as_array().expect("models").len(), 2);
    Ok(())
  }

  #[test]
  fn test_hypervariable_rejects_incompatible_fixed_models_and_no_outliers_revalidates_rates() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let outlier_fasta = dir.path().join("outliers.fasta");
    let clean_fasta = dir.path().join("clean.fasta");
    write_fasta(&outlier_fasta, &make_alignment(true))?;
    write_fasta(&clean_fasta, &make_alignment(false))?;

    // 1. Incompatible fixed model (--model jc69) with hypervariable_partition: true fails cleanly
    let fixed_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [outlier_fasta.display().to_string()],
      "model": "jc69",
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_tree_nwk": dir.path().join("fixed.nwk").display().to_string(),
    }))?;
    let err = run_optimize(
      &TreetimeOptimizeArgs::try_from(fixed_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )
    .unwrap_err();
    assert!(
      format!("{err:#}").contains("inferred nucleotide models"),
      "unexpected error: {err:#}"
    );

    // 2. Clean alignment with no outliers: 1 partition, layout omits `partitions:`, replay succeeds
    let clean_nwk = dir.path().join("clean.nwk");
    let clean_layout = dir.path().join("clean_layout.json");
    let clean_model = dir.path().join("clean.model.json");
    let clean_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [clean_fasta.display().to_string()],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_inferred_tree_nwk": clean_nwk.display().to_string(),
      "output_partitions": clean_layout.display().to_string(),
      "output_model": clean_model.display().to_string(),
    }))?;
    run_optimize(&TreetimeOptimizeArgs::try_from(clean_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    let clean_model_doc = json_value_read_str(read_file_to_string(&clean_model)?)?;
    assert_eq!(clean_model_doc["models"].as_array().expect("models").len(), 1);
    let clean_layout_doc = json_value_read_str(read_file_to_string(&clean_layout)?)?;
    assert!(
      clean_layout_doc["alignment"][0].get("partitions").is_none(),
      "single-partition layout omits `partitions`"
    );

    // Replay of single-partition layout works cleanly
    let clean_rep_model = dir.path().join("clean_rep.model.json");
    let clean_rep_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &clean_layout,
      &json!({
        "tree": clean_nwk.display().to_string(),
        "seed": SEED,
        "output_model": clean_rep_model.display().to_string(),
      }),
    )?;
    run_optimize(&TreetimeOptimizeArgs::try_from(clean_rep_raw)?, &NoopCancel, &NoopProgress, &NoopProgress)?;
    assert_eq!(
      normalize_model_paths(read_file_to_string(&clean_model)?)?,
      normalize_model_paths(read_file_to_string(&clean_rep_model)?)?,
    );

    // 3. Explicit --partition-rates equal on no-outlier single alignment is rejected on final membership (1 partition)
    let rates_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [clean_fasta.display().to_string()],
      "partition_rates": "equal",
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_tree_nwk": dir.path().join("rates.nwk").display().to_string(),
    }))?;
    let rates_err = run_optimize(
      &TreetimeOptimizeArgs::try_from(rates_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )
    .unwrap_err();
    assert!(
      format!("{rates_err:#}").contains("two or more partitions"),
      "unexpected error: {rates_err:#}"
    );

    // 4. --model-file + hypervariable_partition: true fails cleanly (model documents have fixed models)
    let mf_raw: TreetimeAncestralArgsRaw = raw_from_json(&json!({
      "alignment": [clean_fasta.display().to_string()],
      "model_file": clean_model.display().to_string(),
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "seed": SEED,
      "output_tree_nwk": dir.path().join("mf.nwk").display().to_string(),
    }))?;
    let mf_err = run_ancestral_reconstruction(
      &TreetimeAncestralArgs::try_from(mf_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )
    .unwrap_err();
    assert!(
      format!("{mf_err:#}").contains("inferred nucleotide models"),
      "unexpected error: {mf_err:#}"
    );

    Ok(())
  }

  #[test]
  fn test_multi_alignment_hypervariable_discovery_is_rejected() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let a = dir.path().join("a.fasta");
    let b = dir.path().join("b.fasta");
    write_fasta(&a, &make_alignment(true))?;
    write_fasta(&b, &make_alignment(false))?;

    // Standalone build rejects hypervariable_partition with multiple alignments
    let build_raw: TreetimeBuildArgsRaw = raw_from_json(&json!({
      "alignment": [a.display().to_string(), b.display().to_string()],
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "output_tree_nwk": dir.path().join("multi_build.nwk").display().to_string(),
    }))?;
    let build_err = TreetimeBuildArgs::try_from(build_raw).unwrap_err();
    assert!(
      format!("{build_err:#}").contains("single --alignment"),
      "unexpected error: {build_err:#}"
    );

    // Integrated --build-tree (optimize) also rejects hypervariable_partition with multiple alignments
    let opt_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [a.display().to_string(), b.display().to_string()],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "output_tree_nwk": dir.path().join("multi_opt.nwk").display().to_string(),
    }))?;
    let opt_err = TreetimeOptimizeArgs::try_from(opt_raw).unwrap_err();
    assert!(
      format!("{opt_err:#}").contains("single --alignment"),
      "unexpected error: {opt_err:#}"
    );
    Ok(())
  }

  #[test]
  fn test_standalone_build_with_native_nj_preserves_partitions_and_sharing_on_export() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let fasta = dir.path().join("aln.fasta");
    let gff = dir.path().join("ann.gff3");
    write_fasta(&fasta, &make_alignment(false))?;
    write_gff3(&gff)?;

    let layout_json = dir.path().join("nj_layout.json");
    let build_raw: TreetimeBuildArgsRaw = raw_from_json(&json!({
      "alignment": [cds_alignment_item(&fasta, &gff)],
      "tree_builder": "native-nj",
      "seed": SEED,
      "output_tree_nwk": dir.path().join("nj.nwk").display().to_string(),
      "output_partitions": layout_json.display().to_string(),
    }))?;
    run_build(
      &TreetimeBuildArgs::try_from(build_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    let doc = json_value_read_str(read_file_to_string(&layout_json)?)?;
    let rules = doc["alignment"][0]["partitions"]
      .as_array()
      .expect("native-nj export preserves requested partitions");
    let names: Vec<&str> = rules.iter().filter_map(|r| r["name"].as_str()).collect();
    assert_eq!(names, vec!["geneA", "geneB"]);
    // Single share group covering every exported partition omits `partitions` for unambiguous replay.
    assert_eq!(doc["shared_params"][0].get("partitions"), None);
    assert_eq!(
      doc["shared_params"][0]["params"],
      json!(["exchange-rates", "frequencies"])
    );
    Ok(())
  }

  #[test]
  fn test_leading_noncoding_layout_without_outliers_preserves_exact_order_on_replay() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let fasta = dir.path().join("clean.fasta");
    let gff = dir.path().join("utr.gff3");
    write_fasta(&fasta, &make_alignment(false))?;
    // Leading 5' UTR non-coding region (sites 1..=18), followed by coding CDS (19..=120)
    std::fs::write(
      &gff,
      "##gff-version 3\n##sequence-region seq 1 120\nseq\ttest\tCDS\t19\t120\t.\t+\t0\tID=orf1;Name=orf1\n",
    )?;

    let built_nwk = dir.path().join("built.nwk");
    let layout_yaml = dir.path().join("layout.yaml");
    let int_model = dir.path().join("int.model.json");
    let int_trace = dir.path().join("int.trace.tsv");
    let int_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [{
        "path": fasta.display().to_string(),
        "annotation": gff.display().to_string(),
        "partitions": "codon-positions",
      }],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_inferred_tree_nwk": built_nwk.display().to_string(),
      "output_partitions": layout_yaml.display().to_string(),
      "output_model": int_model.display().to_string(),
      "output_tracelog": int_trace.display().to_string(),
    }))?;
    run_optimize(
      &TreetimeOptimizeArgs::try_from(int_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    let int_doc = normalize_model_paths(read_file_to_string(&int_model)?)?;
    let int_names: Vec<&str> = int_doc["models"]
      .as_array()
      .expect("models")
      .iter()
      .filter_map(|m| m["name"].as_str())
      .collect();
    assert_eq!(int_names, vec!["cp1", "cp2", "cp3", "noncoding"]);

    let rep_model = dir.path().join("rep.model.json");
    let rep_trace = dir.path().join("rep.trace.tsv");
    let rep_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": rep_model.display().to_string(),
        "output_tracelog": rep_trace.display().to_string(),
      }),
    )?;
    run_optimize(
      &TreetimeOptimizeArgs::try_from(rep_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    assert_eq!(
      int_doc,
      normalize_model_paths(read_file_to_string(&rep_model)?)?,
      "leading noncoding layout without outliers preserves exact partition order and fitted models on replay"
    );
    assert_eq!(
      read_file_to_string(&int_trace)?,
      read_file_to_string(&rep_trace)?,
      "leading noncoding layout preserves bit-for-bit log-likelihood trace on replay"
    );
    Ok(())
  }

  #[test]
  fn test_named_alignment_hypervariable_with_sharing_replays_cleanly_end_to_end() -> Result<(), Report> {
    let dir = tempdir().wrap_err("When creating tempdir")?;
    let fasta = dir.path().join("seg1.fasta");
    write_fasta(&fasta, &make_alignment(true))?;

    let built_nwk = dir.path().join("built.nwk");
    let layout_yaml = dir.path().join("layout.yaml");
    let int_model = dir.path().join("int.model.json");
    let int_raw: TreetimeOptimizeArgsRaw = raw_from_json(&json!({
      "alignment": [{
        "path": fasta.display().to_string(),
        "name": "seg1",
      }],
      "shared_params": ["exchange-rates"],
      "build_tree": true,
      "tree_builder": "native-parsimony",
      "tree_builder_params": profiled_hyper_builder(),
      "representation": "sparse",
      "seed": SEED,
      "output_inferred_tree_nwk": built_nwk.display().to_string(),
      "output_partitions": layout_yaml.display().to_string(),
      "output_model": int_model.display().to_string(),
    }))?;
    run_optimize(
      &TreetimeOptimizeArgs::try_from(int_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    let rep_model = dir.path().join("rep.model.json");
    let rep_raw: TreetimeOptimizeArgsRaw = load_raw_with_config(
      &layout_yaml,
      &json!({
        "tree": built_nwk.display().to_string(),
        "representation": "sparse",
        "seed": SEED,
        "output_model": rep_model.display().to_string(),
      }),
    )?;
    run_optimize(
      &TreetimeOptimizeArgs::try_from(rep_raw)?,
      &NoopCancel,
      &NoopProgress,
      &NoopProgress,
    )?;

    assert_eq!(
      normalize_model_paths(read_file_to_string(&int_model)?)?,
      normalize_model_paths(read_file_to_string(&rep_model)?)?,
      "named alignment + hypervariable + shared_params replays without AmbiguousReference"
    );
    Ok(())
  }
}
