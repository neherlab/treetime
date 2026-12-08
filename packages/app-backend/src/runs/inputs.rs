use crate::runs::record::{AnnotationNotes, RunInput};
use app_commands::command::AppCommand;
use app_commands::commands::ancestral::aa_node_data::{cds_names, translation_path};
use app_commands::commands::shared::alignment::AlignmentItem;
use app_commands::config::input_paths::visit_input_paths;
use app_commands::config::properties::{PathRole, setting_properties};
use app_commands::config::source::escape_pointer;
use deser::adapters::As;
use deser_serde::Serde;
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use serde_json::{Map, Value};
use sha2::{Digest, Sha256};
use std::fmt::{self, Write};
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};
use treetime_io::annotation::read::annotation_read_file;
use treetime_utils::io::json::{JsonPretty, from_json_value, json_write_str};

const HASH_BUFFER_SIZE: usize = 1 << 16;

const ALIGNMENT_SETTING: &str = "alignment";

pub fn hash_inputs(command: AppCommand, config: &Map<String, Value>) -> Result<HashedInputs, Report> {
  let schema = command.config_schema();
  let mut canonical = config.clone();
  let mut inputs = vec![];
  visit_input_paths(schema.as_value(), &mut canonical, |place, path| {
    if place.role == PathRole::Input {
      let input = record_input(&place.setting, &place.pointer, Path::new(path.as_str()))?;
      path.clone_from(&input.sha256);
      inputs.push(input);
    }
    Ok(())
  })?;
  for property in setting_properties(schema.as_value())? {
    let setting = property.key.as_str();
    match property.path_role {
      Some(PathRole::Output) => {
        canonical.remove(setting);
      },
      Some(PathRole::InputTemplate) => {
        let paths = template_input_paths(config, setting)?;
        if let Some(value) = canonical.get_mut(setting) {
          let pointer = format!("/{}", escape_pointer(setting));
          let recorded: Vec<RunInput> = paths
            .iter()
            .map(|path| record_input(setting, &pointer, path))
            .try_collect()?;
          *value = Value::Array(
            recorded
              .iter()
              .map(|input| Value::String(input.sha256.clone()))
              .collect(),
          );
          inputs.extend(recorded);
        }
      },
      Some(PathRole::Input) | None => {},
    }
  }
  let canonical = json_write_str(
    &As::<_, Serde>::new(&sorted_keys(&Value::Object(canonical))),
    JsonPretty(false),
  )?;
  Ok(HashedInputs {
    inputs,
    config_hash: sha256_hex(canonical.as_bytes())?,
  })
}

pub fn annotation_notes(config: &Map<String, Value>) -> Result<Vec<AnnotationNotes>, Report> {
  let Some(value) = config.get(ALIGNMENT_SETTING) else {
    return Ok(vec![]);
  };
  let items: Vec<AlignmentItem> = from_json_value(value).wrap_err("When reading the alignment items")?;
  izip!(1.., &items)
    .filter_map(|(alignment, item)| item.annotation.as_ref().map(|path| (alignment, path)))
    .map(|(alignment, path)| {
      let annotation =
        annotation_read_file(path).wrap_err_with(|| format!("When reading the annotation of alignment {alignment}"))?;
      Ok(AnnotationNotes {
        alignment,
        path: path.clone(),
        notes: annotation.notes,
      })
    })
    .collect()
}

pub struct HashedInputs {
  pub inputs: Vec<RunInput>,
  pub config_hash: String,
}

pub fn sha256_hex(bytes: &[u8]) -> Result<String, Report> {
  Ok(hex(&Sha256::digest(bytes))?)
}

fn record_input(setting: &str, pointer: &str, path: &Path) -> Result<RunInput, Report> {
  let (size, sha256) = file_sha256(path).wrap_err_with(|| format!("When hashing the input of setting `{setting}`"))?;
  Ok(RunInput {
    setting: setting.to_owned(),
    pointer: pointer.to_owned(),
    path: path.to_path_buf(),
    size,
    sha256,
  })
}

pub fn file_sha256(path: &Path) -> Result<(usize, String), Report> {
  let mut file = File::open(path).wrap_err_with(|| format!("When opening input '{}'", path.display()))?;
  let mut hasher = Sha256::new();
  let mut buffer = vec![0_u8; HASH_BUFFER_SIZE];
  let mut size: usize = 0;
  loop {
    let read = file
      .read(&mut buffer)
      .wrap_err_with(|| format!("When reading input '{}'", path.display()))?;
    if read == 0 {
      break;
    }
    hasher.update(&buffer[..read]);
    size += read;
  }
  Ok((size, hex(&hasher.finalize())?))
}

fn hex(bytes: &[u8]) -> Result<String, fmt::Error> {
  bytes.iter().try_fold(String::new(), |mut hex, byte| {
    write!(hex, "{byte:02x}")?;
    Ok(hex)
  })
}

pub fn template_input_paths(config: &Map<String, Value>, key: &str) -> Result<Vec<PathBuf>, Report> {
  let Some(Value::String(template)) = config.get(key) else {
    return Ok(vec![]);
  };
  Ok(
    cds_names(config)?
      .iter()
      .map(|cds| translation_path(template, cds))
      .collect(),
  )
}

fn sorted_keys(value: &Value) -> Value {
  match value {
    Value::Object(object) => Value::Object(
      object
        .iter()
        .sorted_by(|(a, _), (b, _)| a.cmp(b))
        .map(|(key, value)| (key.clone(), sorted_keys(value)))
        .collect::<Map<String, Value>>(),
    ),
    Value::Array(items) => Value::Array(items.iter().map(sorted_keys).collect()),
    other => other.clone(),
  }
}
