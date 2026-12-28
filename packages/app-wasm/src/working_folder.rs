use eyre::{Report, WrapErr};
use std::env;
use std::path::{Path, PathBuf};

pub struct WorkingFolder {
  previous: PathBuf,
}

impl WorkingFolder {
  pub fn enter(folder: &Path) -> Result<Self, Report> {
    let previous = env::current_dir().wrap_err("When reading the working folder of the module")?;
    env::set_current_dir(folder).wrap_err_with(|| format!("When entering the folder '{}'", folder.display()))?;
    Ok(Self { previous })
  }
}

impl Drop for WorkingFolder {
  fn drop(&mut self) {
    drop(env::set_current_dir(&self.previous));
  }
}
