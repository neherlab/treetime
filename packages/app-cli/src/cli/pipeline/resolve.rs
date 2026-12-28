use crate::cli::pipeline::interpolate::{Interpolator, map_string_leaves, resolve_vars, template_context};
use crate::cli::pipeline::safety::reject_step_cli_rule_violations;
use crate::cli::pipeline::types::{RawStep, step_config};
use app_commands::command::AppCommand;
use app_commands::command_config::CommandConfig;
use app_commands::commands::shared::argument_error::{ArgumentError, argument_error};
use app_commands::config::load::InvalidSetting;
use app_commands::config::resolve_paths::resolve_config_paths;
use app_commands::config::source::{ConfigSource, escape_pointer};
use app_commands::config::suggest::{suggestion_suffix, valid_values};
use app_output::output_conditions::OutputCondition;
use app_output::output_plan::{OutputSelection, PathPlaceholder};
use eyre::Report;
use itertools::Itertools;
use regex::{Regex, regex};
use serde_json::{Map, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::str::FromStr;
use treetime_utils::make_internal_report;
use treetime_utils::{make_error, make_report};

pub(crate) const TOP_LEVEL_KEYS: [&str; 4] = ["$schema", "vars", "output_all", "steps"];

const OUTPUT_FOLDER_SETTINGS: [&str; 2] = ["output_all", "output_selection"];

pub(crate) fn resolve_pipeline(
  doc: &PipelineDoc,
  source: &ConfigSource,
  env: &Value,
  base: &Path,
  output_all: Option<&Path>,
) -> Result<ResolvedPipeline, Report> {
  let interp = Interpolator::default();
  let vars = resolve_vars(&interp, &doc.vars, env)?;

  let value_context = template_context(&vars, env);
  let workdir = match (output_all, &doc.output_all) {
    (Some(dir), _) => Some(dir.to_path_buf()),
    (None, Some(template)) => Some(base.join(interpolate_to_path(&interp, template, &value_context, "output_all")?)),
    (None, None) => None,
  };

  let all_names: BTreeSet<&str> = doc.steps.iter().map(|step| step.name.as_str()).collect();
  let mut resolved_steps: Vec<ResolvedStep> = Vec::new();
  let mut index: BTreeMap<String, usize> = BTreeMap::new();

  for (position, raw) in doc.steps.iter().enumerate() {
    let payload = substitute_step_refs(&raw.payload, &resolved_steps, &index, &raw.name, &all_names)?;
    let mut payload = interp
      .interpolate_value(&payload, &value_context)
      .map_err(|err| step_error(&raw.name, err))?;
    if let Ok(command) = AppCommand::from_str(&raw.tag) {
      resolve_config_paths(&mut payload, command.config_schema().as_value(), base)
        .map_err(|err| step_error(&raw.name, err))?;
    }

    if let Some(dir) = &workdir {
      set_output_all_if_absent(&mut payload, &dir.join(&raw.name));
    }

    let command = step_config(&raw.tag, &payload).map_err(|err| step_config_error(position, raw, err))?;
    reject_step_cli_rule_violations(position, &raw.name, &command, source)?;
    let resolved = command
      .resolve_outputs()
      .map_err(|err| step_error(&raw.name, missing_outputs_error(err)))?;
    let outputs = StepOutputs {
      output_all: command.output_all().map(Path::to_path_buf),
      by_selection: resolved.paths_by_selection(),
      conditional: resolved.conditional_selections(),
    };

    index.insert(raw.name.clone(), resolved_steps.len());
    resolved_steps.push(ResolvedStep {
      name: raw.name.clone(),
      command,
      outputs,
    });
  }

  Ok(ResolvedPipeline {
    workdir,
    steps: resolved_steps,
  })
}

pub(crate) struct PipelineDoc {
  pub vars: Map<String, Value>,
  pub output_all: Option<String>,
  pub steps: Vec<RawStep>,
}

impl PipelineDoc {
  pub(crate) fn from_value(value: Value) -> Result<Self, Report> {
    let Value::Object(mut map) = value else {
      return make_error!("a pipeline config must be a mapping with `steps`");
    };

    for key in map.keys() {
      if !TOP_LEVEL_KEYS.contains(&key.as_str()) {
        return make_error!(
          "unknown top-level key `{key}`; {}",
          suggestion_suffix(key, &TOP_LEVEL_KEYS)
        );
      }
    }

    if let Some(schema) = map.remove("$schema")
      && !schema.is_string()
    {
      return make_error!("top-level `$schema` must be a string");
    }

    let vars = match map.remove("vars") {
      Some(Value::Object(vars)) => vars,
      Some(_) => return make_error!("top-level `vars` must be a mapping"),
      None => Map::new(),
    };

    let output_all = match map.remove("output_all") {
      Some(Value::String(dir)) => Some(dir),
      Some(_) => return make_error!("top-level `output_all` must be a string"),
      None => None,
    };

    let steps_value = map
      .remove("steps")
      .ok_or_else(|| make_report!("pipeline config has no `steps`"))?;
    let Value::Array(step_values) = steps_value else {
      return make_error!("`steps` must be a list of steps");
    };

    let steps: Vec<RawStep> = step_values.into_iter().map(RawStep::from_value).try_collect()?;

    let mut seen = BTreeSet::new();
    for step in &steps {
      if !seen.insert(step.name.clone()) {
        return make_error!("duplicate step name `{}`; step names must be unique", step.name);
      }
    }

    Ok(Self {
      vars,
      output_all,
      steps,
    })
  }
}

pub(crate) struct ResolvedPipeline {
  pub workdir: Option<PathBuf>,
  pub steps: Vec<ResolvedStep>,
}

fn interpolate_to_path(interp: &Interpolator, template: &str, context: &Value, field: &str) -> Result<PathBuf, Report> {
  match interp.interpolate_str(template, context)? {
    Value::String(path) => Ok(PathBuf::from(path)),
    other => make_error!("`{field}` must resolve to a string path, got {other}"),
  }
}

fn substitute_step_refs(
  value: &Value,
  resolved: &[ResolvedStep],
  index: &BTreeMap<String, usize>,
  step: &str,
  all_names: &BTreeSet<&str>,
) -> Result<Value, Report> {
  map_string_leaves(value, &mut |leaf| {
    Ok(Value::String(substitute_step_refs_in_leaf(
      leaf, resolved, index, step, all_names,
    )?))
  })
}

fn substitute_step_refs_in_leaf(
  leaf: &str,
  resolved: &[ResolvedStep],
  index: &BTreeMap<String, usize>,
  step: &str,
  all_names: &BTreeSet<&str>,
) -> Result<String, Report> {
  let mut result = String::new();
  let mut last = 0;
  for captures in step_ref().captures_iter(leaf) {
    let whole = captures
      .get(0)
      .ok_or_else(|| make_internal_report!("A step reference match in '{leaf}' has no text"))?;
    result.push_str(leaf.get(last..whole.start()).unwrap_or_default());

    let producer = resolve_producer(&captures[1], resolved, index, step, all_names)?;
    let path = if captures.get(4).is_some() {
      producer_output_all(step, producer)?
    } else {
      let selection = captures
        .get(2)
        .or_else(|| captures.get(3))
        .ok_or_else(|| make_internal_report!("A step reference in '{leaf}' has no output selection"))?
        .as_str();
      resolve_selection_path(step, producer, selection)?
    };
    result.push_str(&path);
    last = whole.end();
  }
  result.push_str(leaf.get(last..).unwrap_or_default());
  Ok(result)
}

pub(crate) fn step_ref() -> &'static Regex {
  regex!(
    r#"\{\{\s*steps\.([A-Za-z0-9_\-]+)\.(?:outputs\.([A-Za-z0-9_\-]+)|outputs\[\s*['"]([A-Za-z0-9_\-]+)['"]\s*\]|(output_all))\s*\}\}"#
  )
}

fn resolve_producer<'a>(
  producer: &str,
  resolved: &'a [ResolvedStep],
  index: &BTreeMap<String, usize>,
  step: &str,
  all_names: &BTreeSet<&str>,
) -> Result<&'a ResolvedStep, Report> {
  if let Some(&position) = index.get(producer) {
    return Ok(&resolved[position]);
  }
  if producer == step || all_names.contains(producer) {
    return make_error!(
      "step `{step}` references `{producer}`, which is not an earlier step; steps may only reference steps before them"
    );
  }
  let earlier: Vec<&str> = index.keys().map(String::as_str).collect();
  make_error!(
    "step `{step}` references unknown step `{producer}`; {}",
    suggestion_suffix(producer, &earlier)
  )
}

fn producer_output_all(step: &str, producer: &ResolvedStep) -> Result<String, Report> {
  match &producer.outputs.output_all {
    Some(dir) => Ok(dir.to_string_lossy().into_owned()),
    None => make_error!(
      "step `{step}` references `steps.{}.output_all`, but that step has no output directory",
      producer.name
    ),
  }
}

fn resolve_selection_path(step: &str, producer: &ResolvedStep, selection: &str) -> Result<String, Report> {
  let by_selection = &producer.outputs.by_selection;
  let produced_tags: Vec<String> = by_selection
    .keys()
    .map(|selection| selection.as_ref().to_owned())
    .collect();
  let produced_tags: Vec<&str> = produced_tags.iter().map(String::as_str).collect();

  let Ok(parsed) = OutputSelection::from_str(selection) else {
    return make_error!(
      "step `{step}` references `steps.{}.outputs.{selection}`, an unknown output; {}",
      producer.name,
      suggestion_suffix(selection, &produced_tags)
    );
  };

  if let Some(condition) = producer.outputs.conditional.get(&parsed) {
    return make_error!(
      "step `{step}` references `{selection}` from step `{}`, an output {}; set `{}` in step `{}` to write it \
       in every run",
      producer.name,
      condition.description(),
      condition.requirement(),
      producer.name
    );
  }

  match by_selection.get(&parsed).map(Vec::as_slice) {
    None | Some([]) => match producer.command.output_settings().unavailable(parsed) {
      Some(cause) => make_error!(
        "step `{step}` references `{selection}` from step `{}`, which cannot write it: {}",
        producer.name,
        cause.reason(parsed)
      ),
      None => make_error!(
        "step `{step}` references `{selection}` from step `{}`, which does not produce it; it produces: {}",
        producer.name,
        valid_values(&produced_tags)
      ),
    },
    Some([path]) if parsed == OutputSelection::Translations && PathPlaceholder::Cds.is_in_file_name(path) => {
      make_error!(
        "step `{step}` references `{selection}` from step `{}`, which resolves to a per-CDS template (`{}`); \
         reference a specific CDS output path instead",
        producer.name,
        path.display()
      )
    },
    Some([path]) => Ok(path.to_string_lossy().into_owned()),
    Some(paths) => make_error!(
      "step `{step}` references `{selection}` from step `{}`, which resolves to one file per alignment file ({}); \
       reference one of these paths instead",
      producer.name,
      paths.iter().map(|path| format!("`{}`", path.display())).join(", ")
    ),
  }
}

pub(crate) struct ResolvedStep {
  pub name: String,
  pub command: CommandConfig,
  pub outputs: StepOutputs,
}

pub(crate) struct StepOutputs {
  pub output_all: Option<PathBuf>,
  pub by_selection: BTreeMap<OutputSelection, Vec<PathBuf>>,
  #[expect(
    clippy::zero_sized_map_values,
    reason = "the map names the condition of each output, of which there is one kind"
  )]
  pub conditional: BTreeMap<OutputSelection, OutputCondition>,
}

fn set_output_all_if_absent(payload: &mut Value, dir: &Path) {
  let Value::Object(map) = payload else {
    return;
  };
  let already_set = matches!(map.get("output_all"), Some(value) if !value.is_null());
  if !already_set {
    map.insert(
      "output_all".to_owned(),
      Value::String(dir.to_string_lossy().into_owned()),
    );
  }
}

fn missing_outputs_error(err: Report) -> Report {
  match err.downcast_ref::<ArgumentError>() {
    Some(error)
      if error
        .settings
        .iter()
        .all(|setting| OUTPUT_FOLDER_SETTINGS.contains(&setting.as_str())) =>
    {
      let settings = error.settings.iter().map(String::as_str).collect_vec();
      argument_error(
        &settings,
        "the step writes no outputs; set the top-level `output_all` key of the pipeline, pass `treetime pipeline \
         --output-all <dir>`, or name output files in the step",
      )
    },
    _ => err,
  }
}

fn step_config_error(position: usize, step: &RawStep, err: Report) -> Report {
  let located = err
    .chain()
    .find_map(|error| error.downcast_ref::<InvalidSetting>())
    .map(|invalid| InvalidSetting {
      pointer: format!("/steps/{position}/{}{}", escape_pointer(&step.tag), invalid.pointer),
      message: invalid.message.clone(),
    });
  match located {
    Some(invalid) => Report::new(invalid),
    None => step_error(&step.name, err),
  }
}

fn step_error(step: &str, err: Report) -> Report {
  err.wrap_err(format!("in pipeline step `{step}`"))
}

#[cfg(test)]
mod tests {
  const PIPELINE_FOLDER: &str = "/pipeline";

  use super::*;
  use app_commands::commands::shared::alignment::AlignmentItem;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::json;
  use treetime_utils::assert_error;
  use treetime_utils::error::report_to_string;

  fn resolve(config: Value) -> Result<ResolvedPipeline, Report> {
    let source = ConfigSource::new("pipeline.json", config.to_string());
    let doc = PipelineDoc::from_value(config)?;
    resolve_pipeline(&doc, &source, &json!({}), Path::new(PIPELINE_FOLDER), None)
  }

  fn tree_of(step: &ResolvedStep) -> String {
    match &step.command {
      CommandConfig::Ancestral { config: args } => args
        .tree
        .tree
        .as_deref()
        .expect("ancestral step has a tree")
        .to_string_lossy()
        .into_owned(),
      _ => panic!("expected ancestral step"),
    }
  }

  fn step<'a>(pipeline: &'a ResolvedPipeline, name: &str) -> &'a ResolvedStep {
    pipeline
      .steps
      .iter()
      .find(|step| step.name == name)
      .expect("step present")
  }

  #[test]
  fn test_resolve_chain_single_file_reference() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000 } },
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tt.outputs.nwk }}", "method_anc": "marginal" } }
      ]
    });
    let resolved = resolve(config).unwrap();
    assert_eq!("/pipeline/tmp/run/tt/timetree.nwk", tree_of(step(&resolved, "anc")));
  }

  #[test]
  fn test_resolve_chain_uses_explicit_step_output_all() {
    let config = json!({
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000, "output_all": "out/tt" } },
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tt.outputs.nwk }}", "output_all": "out/anc" } }
      ]
    });
    let resolved = resolve(config).unwrap();
    assert_eq!("/pipeline/out/tt/timetree.nwk", tree_of(step(&resolved, "anc")));
  }

  #[test]
  fn test_resolve_chain_reference_to_a_per_alignment_output_is_ambiguous() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "anc", "ancestral": { "tree": "in.nwk", "alignment": ["a.fasta", "b.fasta"] } },
        { "name": "opt", "optimize": { "tree": "in.nwk", "alignment": ["{{ steps.anc.outputs.sequences }}"] } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `opt` references `sequences` from step `anc`, which resolves to one file per alignment file (`/pipeline/tmp/run/anc/ancestral.1.sequences.fasta`, `/pipeline/tmp/run/anc/ancestral.2.sequences.fasta`); reference one of these paths instead"
    );
  }

  #[test]
  fn test_resolve_chain_reference_to_a_conditional_output_names_the_mode() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "alignment": ["a.fasta"] } },
        { "name": "opt", "optimize": { "tree": "in.nwk", "alignment": ["{{ steps.tt.outputs.sequences }}"] } }
      ]
    });
    assert_error!(
      resolve(config),
      "step `opt` references `sequences` from step `tt`, an output written when auto resolves to marginal; set \
       `branch_length_mode: marginal` in step `tt` to write it in every run"
    );
  }

  #[test]
  fn test_resolve_chain_reference_to_sequences_of_marginal_mode_resolves() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "alignment": ["a.fasta"], "branch_length_mode": "marginal" } },
        { "name": "opt", "optimize": { "tree": "in.nwk", "alignment": ["{{ steps.tt.outputs.sequences }}"] } }
      ]
    });
    let resolved = resolve(config).unwrap();
    let CommandConfig::Optimize { config: args } = &step(&resolved, "opt").command else {
      panic!("expected optimize step");
    };
    assert_eq!(
      vec![AlignmentItem::from_path(
        "/pipeline/tmp/run/tt/timetree.sequences.fasta"
      )],
      args.alignment.alignment
    );
  }

  #[test]
  fn test_resolve_chain_reference_to_a_per_alignment_nexus_is_ambiguous() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "alignment": ["a.fasta", "b.fasta"] } },
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tt.outputs.nexus }}" } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `anc` references `nexus` from step `tt`, which resolves to one file per alignment file (`/pipeline/tmp/run/tt/timetree.1.nexus`, `/pipeline/tmp/run/tt/timetree.2.nexus`); reference one of these paths instead"
    );
  }

  #[test]
  fn test_resolve_chain_per_cds_template_reference_rejected() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "anc", "ancestral": { "alignment": [{ "path": "a.fasta", "annotation": "genes.gff" }], "tree": "in.nwk", "translations": "tr/{cds}.fasta", "output_translations": "out/{cds}.fasta" } },
        { "name": "anc2", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.anc.outputs.translations }}" } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `anc2` references `translations` from step `anc`, which resolves to a per-CDS template (`/pipeline/out/{cds}.fasta`); reference a specific CDS output path instead"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::marginal(
    json!({ "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk", "method_anc": "marginal" } }),
    None,
  )]
  #[case::parsimony(
    json!({ "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk", "method_anc": "parsimony" } }),
    Some("step `b` references `model` from step `a`, which cannot write it: --method-anc parsimony fits no substitution model"),
  )]
  #[case::timetree_without_alignment(
    json!({ "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000 } }),
    Some("step `b` references `model` from step `a`, which cannot write it: a run without --alignment fits no substitution model"),
  )]
  #[trace]
  fn test_resolve_chain_reference_to_the_model_of_a_run_that_fits_none_rejected(
    #[case] producer: Value,
    #[case] expected: Option<&str>,
  ) {
    let mut producer = producer;
    producer["name"] = json!("a");
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        producer,
        { "name": "b", "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk", "model_file": "{{ steps.a.outputs.model }}" } }
      ]
    });
    assert_eq!(
      expected.map(ToOwned::to_owned),
      resolve(config).err().map(|report| report_to_string(&report))
    );
  }

  #[test]
  fn test_resolve_chain_forward_reference_rejected() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tt.outputs.nwk }}" } },
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000 } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `anc` references `tt`, which is not an earlier step; steps may only reference steps before them"
    );
  }

  #[test]
  fn test_resolve_chain_unknown_step_reference_suggests() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000 } },
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tta.outputs.nwk }}" } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `anc` references unknown step `tta`; did you mean `tt`? Valid values: `tt`"
    );
  }

  #[test]
  fn test_resolve_chain_unproduced_selection_rejected() {
    let config = json!({
      "output_all": "tmp/run",
      "steps": [
        { "name": "tt", "timetree": { "tree": "in.nwk", "metadata": "m.tsv", "sequence_length": 1000 } },
        { "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "{{ steps.tt.outputs.traits }}" } }
      ]
    });
    let result = resolve(config);
    assert_error!(
      result,
      "step `anc` references `traits` from step `tt`, which does not produce it; it produces: `auspice`, `clock-model`, `dates`, `divergence-nexus`, `divergence-nwk`, `nexus`, `node-data`, `nwk`"
    );
  }

  #[test]
  fn test_resolve_output_flag_alone_sets_the_folder_of_every_step() {
    let doc = PipelineDoc::from_value(json!({
      "steps": [{ "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk" } }]
    }))
    .unwrap();
    let resolved = resolve_pipeline(
      &doc,
      &ConfigSource::new("pipeline.json", ""),
      &json!({}),
      Path::new(PIPELINE_FOLDER),
      Some(Path::new("/work/out")),
    )
    .unwrap();
    assert_eq!(
      (Some(PathBuf::from("/work/out")), Some(PathBuf::from("/work/out/anc"))),
      (
        resolved.workdir.clone(),
        step(&resolved, "anc").outputs.output_all.clone()
      )
    );
  }

  #[test]
  fn test_resolve_output_flag_takes_precedence_over_the_file() {
    let doc = PipelineDoc::from_value(json!({
      "output_all": "from-file",
      "steps": [{ "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk" } }]
    }))
    .unwrap();
    let resolved = resolve_pipeline(
      &doc,
      &ConfigSource::new("pipeline.json", ""),
      &json!({}),
      Path::new(PIPELINE_FOLDER),
      Some(Path::new("/work/out")),
    )
    .unwrap();
    assert_eq!(Some(PathBuf::from("/work/out")), resolved.workdir);
  }

  #[test]
  fn test_resolve_top_level_output_of_the_file_resolves_from_its_folder() {
    let resolved = resolve(json!({
      "output_all": "out",
      "steps": [{ "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk" } }]
    }))
    .unwrap();
    assert_eq!(Some(PathBuf::from("/pipeline/out")), resolved.workdir);
  }

  #[test]
  fn test_resolve_step_error_keeps_the_error_chain() {
    let err = make_report!("inner cause").wrap_err("outer context");
    assert_error!(
      Err::<(), Report>(step_error("anc", err)),
      "in pipeline step `anc`: outer context: inner cause"
    );
  }

  #[test]
  fn test_resolve_step_without_an_output_folder_names_the_pipeline_options() {
    let result = resolve(json!({
      "steps": [{ "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "in.nwk" } }]
    }));
    assert_error!(
      result,
      "in pipeline step `anc`: the step writes no outputs; set the top-level `output_all` key of the pipeline, pass \
       `treetime pipeline --output-all <dir>`, or name output files in the step"
    );
  }

  #[test]
  fn test_resolve_step_input_that_a_generated_output_overwrites_keeps_the_overwrite_error() {
    let result = resolve(json!({
      "output_all": "out",
      "steps": [{ "name": "anc", "ancestral": { "alignment": ["a.fasta"], "tree": "out/anc/ancestral.nwk" } }]
    }));
    assert_error!(
      result,
      "in pipeline step `anc`: --tree '/pipeline/out/anc/ancestral.nwk' names the same file as the output \
       --output-all '/pipeline/out/anc/ancestral.nwk': the run would overwrite its own input"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::no_outputs(        &["output_all"],                      vec!["output_all"])]
  #[case::selection_only(    &["output_selection", "output_all"],  vec!["output_selection", "output_all"])]
  #[case::overwritten_input( &["tree", "output_all"],              vec!["tree", "output_all"])]
  #[trace]
  fn test_resolve_missing_outputs_error_stays_an_argument_error(
    #[case] settings: &[&str],
    #[case] expected: Vec<&str>,
  ) {
    let error = missing_outputs_error(argument_error(settings, "message"));
    assert_eq!(
      Some(expected),
      error
        .downcast_ref::<ArgumentError>()
        .map(|error| error.settings.iter().map(String::as_str).collect_vec())
    );
  }

  #[test]
  fn test_resolve_duplicate_step_names_rejected() {
    let config = json!({
      "steps": [
        { "name": "tt", "timetree": { "tree": "a.nwk" } },
        { "name": "tt", "timetree": { "tree": "b.nwk" } }
      ]
    });
    let result = PipelineDoc::from_value(config);
    assert_error!(result, "duplicate step name `tt`; step names must be unique");
  }

  #[test]
  fn test_resolve_unknown_top_level_key_rejected() {
    let config = json!({ "step": [] });
    let result = PipelineDoc::from_value(config);
    assert_error!(
      result,
      "unknown top-level key `step`; did you mean `steps`? Valid values: `$schema`, `output_all`, `steps`, `vars`"
    );
  }
}
