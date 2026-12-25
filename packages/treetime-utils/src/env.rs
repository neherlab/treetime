use eyre::{Report, WrapErr};
use std::env::{self, VarError};

pub fn env_var_optional(name: &str) -> Result<Option<String>, Report> {
  match env::var(name) {
    Ok(value) => Ok(Some(value)),
    Err(VarError::NotPresent) => Ok(None),
    Err(error @ VarError::NotUnicode(_)) => {
      Err(error).wrap_err_with(|| format!("When reading environment variable '{name}'"))
    },
  }
}
