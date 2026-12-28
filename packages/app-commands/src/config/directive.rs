const SCHEMA_DIRECTIVE: &str = "yaml-language-server:";
const SCHEMA_KEY: &str = "$schema=";
const SCHEMA_FILE_PREFIX: &str = "input-config-";
const SCHEMA_FILE_SUFFIX: &str = ".schema.json";
const SCHEMA_URL_BASE: &str = "https://raw.githubusercontent.com/neherlab/treetime/rust/packages/schemas";

pub fn schema_directive(command: &str) -> String {
  format!("# {SCHEMA_DIRECTIVE} {SCHEMA_KEY}{SCHEMA_URL_BASE}/{SCHEMA_FILE_PREFIX}{command}{SCHEMA_FILE_SUFFIX}")
}

pub fn text_schema_command(content: &str) -> Option<&str> {
  schema_command(content.lines().map(str::trim).find(|line| !line.is_empty())?)
}

fn schema_command(directive: &str) -> Option<&str> {
  let directive = directive
    .strip_prefix('#')?
    .trim()
    .strip_prefix(SCHEMA_DIRECTIVE)?
    .trim();
  let url = directive.strip_prefix(SCHEMA_KEY)?.trim();
  let file = url.rsplit('/').next()?;
  file.strip_prefix(SCHEMA_FILE_PREFIX)?.strip_suffix(SCHEMA_FILE_SUFFIX)
}
