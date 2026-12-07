use app_backend::runs::inputs::template_input_paths;
use app_commands::command::AppCommand;
use app_commands::config::input_paths::visit_input_paths;
use app_commands::config::properties::{PathRole, setting_properties};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use serde_json::{Map, Value};
use std::path::{Path, PathBuf};
use treetime_utils::io::fs::absolute_path;
use treetime_utils::{make_error, make_report};

#[derive(Clone, Debug)]
pub(crate) struct PathPolicy {
  input_roots: Vec<PathBuf>,
}

impl PathPolicy {
  pub(crate) fn new(input_roots: &[PathBuf]) -> Result<Self, Report> {
    let input_roots = input_roots
      .iter()
      .map(|root| canonical_dir(root).wrap_err("When resolving an input directory"))
      .try_collect()?;
    Ok(Self { input_roots })
  }

  pub(crate) fn confine(&self, command: AppCommand, config: &mut Value) -> Result<(), Report> {
    let Value::Object(settings) = config else {
      return make_error!("a command configuration must be a mapping of settings");
    };
    let schema = command.config_schema();
    visit_input_paths(schema.as_value(), settings, |place, path| {
      if place.role == PathRole::Input {
        *path = self
          .confine_path(&place.setting, Path::new(path.as_str()))?
          .to_string_lossy()
          .into_owned();
      }
      Ok(())
    })?;

    for property in setting_properties(schema.as_value())?
      .iter()
      .filter(|property| property.path_role == Some(PathRole::InputTemplate))
    {
      self.confine_template(&property.key, settings)?;
    }

    Ok(())
  }

  pub(crate) fn confine_path(&self, setting: &str, path: &Path) -> Result<PathBuf, Report> {
    let resolved = path.canonicalize().map_err(|err| {
      make_report!(
        "input `{}` of setting `{setting}` cannot be read: {err}",
        path.display()
      )
    })?;
    if self.input_roots.iter().any(|root| resolved.starts_with(root)) {
      Ok(resolved)
    } else {
      make_error!(
        "input `{}` of setting `{setting}` is outside the directories the server reads inputs from",
        path.display()
      )
    }
  }

  fn confine_template(&self, setting: &str, settings: &mut Map<String, Value>) -> Result<(), Report> {
    let Some(Value::String(template)) = settings.get_mut(setting) else {
      return Ok(());
    };
    *template = absolute_path(&*template)?.to_string_lossy().into_owned();

    let paths = template_input_paths(settings, setting)
      .wrap_err_with(|| format!("When listing the inputs of setting `{setting}`"))?;
    let rejected = paths
      .iter()
      .filter_map(|path| self.confine_path(setting, path).err())
      .map(|err| err.to_string())
      .collect_vec();
    if rejected.is_empty() {
      Ok(())
    } else {
      make_error!("{}", rejected.join("; "))
    }
  }
}

fn canonical_dir(dir: &Path) -> Result<PathBuf, Report> {
  let resolved = dir
    .canonicalize()
    .wrap_err_with(|| format!("When resolving directory '{}'", dir.display()))?;
  if resolved.is_dir() {
    Ok(resolved)
  } else {
    make_error!("'{}' is not a directory", dir.display())
  }
}
