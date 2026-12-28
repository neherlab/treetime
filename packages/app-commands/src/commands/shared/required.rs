use crate::commands::shared::argument_error::argument_error;
use eyre::Report;
use itertools::Itertools;

pub fn missing_required_args<C: clap::CommandFactory>(missing_ids: &[&str]) -> Report {
  argument_error(missing_ids, required_args_message::<C>(missing_ids))
}

pub fn missing_required_args_with_tip<C: clap::CommandFactory>(missing_ids: &[&str], tip: &str) -> Report {
  argument_error(
    missing_ids,
    format!("{}\n\n  tip: {tip}", required_args_message::<C>(missing_ids)),
  )
}

fn required_args_message<C: clap::CommandFactory>(missing_ids: &[&str]) -> String {
  let command = C::command();
  let list = missing_ids.iter().map(|id| required_flag(&command, id)).join("\n  ");
  format!("the following required arguments were not provided:\n  {list}")
}

fn required_flag(command: &clap::Command, id: &str) -> String {
  let arg = command.get_arguments().find(|arg| arg.get_id() == id);
  let long = arg
    .and_then(clap::Arg::get_long)
    .map_or_else(|| id.replace('_', "-"), str::to_owned);
  let value = arg
    .and_then(|arg| arg.get_value_names().and_then(|names| names.first()))
    .map_or_else(|| id.to_uppercase(), ToString::to_string);
  format!("--{long} <{value}>")
}
