use eyre::{Report, WrapErr};
use std::env;
use std::path::Path;

pub fn in_working_folder<T>(folder: &Path, work: impl FnOnce() -> T) -> Result<T, Report> {
  let previous = env::current_dir().wrap_err("When reading the working folder of the module")?;
  env::set_current_dir(folder).wrap_err_with(|| format!("When entering the folder '{}'", folder.display()))?;
  let done = work();
  env::set_current_dir(&previous)
    .wrap_err_with(|| format!("When returning to the working folder '{}'", previous.display()))?;
  Ok(done)
}
