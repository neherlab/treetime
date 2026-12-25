use crate::cli::treetime_cli::TreetimeArgs;
use clap::{Command, CommandFactory};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use regex::{Captures, Regex};
use std::borrow::Cow;
use std::io::{self, Write};
use std::iter;

pub(crate) fn print_help_markdown() -> Result<(), Report> {
  let help = help_markdown()?;

  writeln!(io::stdout().lock(), "{help}").wrap_err("When writing help to standard output")?;
  Ok(())
}

fn help_markdown() -> Result<String, Report> {
  let command = markdown_command();
  let help = clap_markdown::help_markdown_command(&command);

  let help = replace(&help, "# Command-Line Help for `treetime`", "")?;

  let help = replace(
    &help,
    "This document contains the help content for the `treetime` command-line program.",
    r#"
This document contains the automatically generated reference documentation for command-line arguments of the latest version of TreeTime CLI.

If you have TreeTime CLI installed, you can type `treetime --help` to read the latest documentation for your installed version of TreeTime. To generate this document in markdown format, run `treetime help-markdown > reference.md`
  "#,
  )?;

  let help = replace(&help, r"(.*)\x{2014} REMOVED(.*)", "")?;
  let help = replace(&help, r"(.*)\x{2014} RENAMED(.*)", "")?;
  let help = usage_code_blocks(&help)?;
  let help = examples_code_blocks(&help)?;

  Ok(help.into_owned())
}

fn usage_code_blocks(help: &str) -> Result<Cow<'_, str>, Report> {
  let usage = Regex::new(r"(?s)(## `([^`]+)`\n.*?)\*\*Usage:\*\* `([^`]*)`")?;
  Ok(usage.replace_all(help, |captures: &Captures<'_>| {
    let path = &captures[2];
    let lines = captures[3].lines().map(str::trim).collect_vec();
    let lines = match (path.rsplit_once(' '), lines.split_first()) {
      (Some((parent, _)), Some((&first, rest))) => {
        let first = first
          .strip_prefix(parent)
          .and_then(|line| line.strip_prefix(' '))
          .filter(|line| line.starts_with(path))
          .unwrap_or(first);
        iter::once(first).chain(rest.iter().copied()).join("\n")
      },
      _ => lines.join("\n"),
    };
    format!("{}**Usage:**\n\n```sh\n{lines}\n```", &captures[1])
  }))
}

fn examples_code_blocks(help: &str) -> Result<Cow<'_, str>, Report> {
  let examples = Regex::new(r"(?m)^Examples:\n((?:  .+\n?)+)")?;
  Ok(examples.replace_all(help, |captures: &Captures<'_>| {
    let lines = captures[1].lines().map(|line| line.trim_start_matches("  ")).join("\n");
    format!("**Examples:**\n\n```sh\n{lines}\n```\n")
  }))
}

fn markdown_command() -> Command {
  hide_jobs_default_recursive(TreetimeArgs::command())
}

fn hide_jobs_default_recursive(command: Command) -> Command {
  command
    .mut_args(|arg| {
      if arg.get_id() == "jobs" {
        arg.default_value(None::<&str>)
      } else {
        arg
      }
    })
    .mut_subcommands(hide_jobs_default_recursive)
}

fn replace<'t>(text: &'t str, what: &str, with_what: &str) -> Result<Cow<'t, str>, Report> {
  let res = Regex::new(what)
    .wrap_err_with(|| format!("When compiling regex: {what}"))?
    .replace_all(text, with_what);
  Ok(res)
}

#[cfg(test)]
mod tests {
  use crate::cli::print_help_markdown::help_markdown;
  use eyre::Report;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use regex::Regex;

  #[test]
  fn test_print_help_markdown_has_no_html_tags_outside_code() -> Result<(), Report> {
    let help = help_markdown()?;
    let (body, _footer) = help.rsplit_once("<hr/>").unwrap_or((help.as_str(), ""));
    let prose = Regex::new(r"(?s)```.*?```")?.replace_all(body, "");
    let prose = Regex::new(r"`[^`\n]*`")?.replace_all(&prose, "");
    let tags = Regex::new(r"<[A-Za-z/][^>\n]*>?")?
      .find_iter(&prose)
      .map(|tag| tag.as_str().to_owned())
      .unique()
      .collect_vec();

    assert_eq!(Vec::<String>::new(), tags);
    Ok(())
  }

}
