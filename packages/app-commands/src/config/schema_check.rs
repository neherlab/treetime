use crate::config::source::RawDiagnostic;
use crate::config::suggest::suggestion_suffix;
use crate::yaml::boolean_word_hint;
use itertools::Itertools;
use jsonschema::JsonType;
use jsonschema::ValidationError;
use jsonschema::error::{TypeKind, ValidationErrorKind};
use schemars::Schema;
use serde_json::Value;
use std::cmp::Reverse;

pub fn schema_diagnostics(value: &Value, schema: &Schema, skip_templates: bool) -> Vec<RawDiagnostic> {
  schema_diagnostics_prefixed(value, schema, skip_templates, "")
}

pub fn schema_diagnostics_prefixed(
  value: &Value,
  schema: &Schema,
  skip_templates: bool,
  base: &str,
) -> Vec<RawDiagnostic> {
  let validator = match jsonschema::validator_for(schema.as_value()) {
    Ok(validator) => validator,
    Err(err) => return vec![RawDiagnostic::builder("config::internal", format!("invalid schema: {err}")).build()],
  };

  validator
    .iter_errors(value)
    .flat_map(|error| error_diagnostics(&error, skip_templates, base))
    .collect()
}

fn error_diagnostics(error: &ValidationError<'_>, skip_templates: bool, base: &str) -> Vec<RawDiagnostic> {
  if skip_templates {
    if let Value::String(text) = error.instance().as_ref() {
      if text.contains("{{") {
        return vec![];
      }
    }
  }

  let pointer = format!("{base}{}", error.instance_path().as_str());
  match error.kind() {
    ValidationErrorKind::AnyOf { context } | ValidationErrorKind::OneOfNotValid { context } => {
      let branches = fitting_branches(error, context);
      if let Some(options) = listed_values(error, &branches) {
        return vec![enum_diagnostic(error.instance().as_ref(), &options, pointer)];
      }
      match branches
        .into_iter()
        .min_by_key(|branch| (Reverse(deepest_error(branch)), branch.len()))
      {
        Some(branch) => branch
          .iter()
          .flat_map(|error| error_diagnostics(error, skip_templates, base))
          .collect(),
        None => vec![
          RawDiagnostic::builder("config::schema", error.to_string())
            .at(pointer)
            .build(),
        ],
      }
    },
    ValidationErrorKind::Enum { options } => {
      let options = options
        .as_array()
        .map_or_else(Vec::new, |options| options.iter().collect());
      vec![enum_diagnostic(error.instance().as_ref(), &options, pointer)]
    },
    ValidationErrorKind::Type { kind } => vec![
      RawDiagnostic::builder("config::type", error.to_string())
        .at(pointer)
        .maybe_help(boolean_word_help(kind, error.instance().as_ref()))
        .build(),
    ],
    ValidationErrorKind::Required { property } => {
      let property = property.as_str().unwrap_or_default();
      vec![
        RawDiagnostic::builder("config::required", format!("missing required field `{property}`"))
          .at(pointer)
          .build(),
      ]
    },
    ValidationErrorKind::AdditionalProperties { unexpected } => unexpected
      .iter()
      .map(|key| {
        RawDiagnostic::builder("config::unknown-field", format!("unknown field `{key}`"))
          .at(format!("{pointer}/{key}"))
          .key_span(true)
          .build()
      })
      .collect(),
    ValidationErrorKind::MinItems { limit } => {
      let noun = if *limit == 1 { "entry" } else { "entries" };
      vec![
        RawDiagnostic::builder("config::schema", format!("needs at least {limit} {noun}"))
          .at(pointer)
          .build(),
      ]
    },
    _ => vec![
      RawDiagnostic::builder("config::schema", error.to_string())
        .at(pointer)
        .build(),
    ],
  }
}

fn fitting_branches<'e>(
  error: &ValidationError<'_>,
  branches: &'e [Vec<ValidationError<'static>>],
) -> Vec<&'e Vec<ValidationError<'static>>> {
  let typed = branches
    .iter()
    .filter(|branch| !branch_mismatches_type(error, branch))
    .collect_vec();
  let tagged = typed
    .iter()
    .copied()
    .filter(|branch| !branch_mismatches_tag(error, branch))
    .collect_vec();
  if tagged.is_empty() { typed } else { tagged }
}

fn branch_mismatches_tag(error: &ValidationError<'_>, branch: &[ValidationError<'static>]) -> bool {
  branch.iter().any(|inner| {
    matches!(inner.kind(), ValidationErrorKind::Constant { .. })
      && inner
        .instance_path()
        .as_str()
        .rsplit_once('/')
        .is_some_and(|(parent, _)| parent == error.instance_path().as_str())
  })
}

fn branch_mismatches_type(error: &ValidationError<'_>, branch: &[ValidationError<'static>]) -> bool {
  branch
    .iter()
    .any(|inner| inner.instance_path() == error.instance_path() && mismatches_type(inner))
}

fn mismatches_type(error: &ValidationError<'_>) -> bool {
  match error.kind() {
    ValidationErrorKind::Type { .. } => true,
    ValidationErrorKind::AnyOf { context } | ValidationErrorKind::OneOfNotValid { context } => {
      context.iter().all(|branch| branch_mismatches_type(error, branch))
    },
    _ => false,
  }
}

fn deepest_error(branch: &[ValidationError<'static>]) -> usize {
  branch
    .iter()
    .map(|error| error.instance_path().as_str().matches('/').count())
    .max()
    .unwrap_or_default()
}

fn listed_values<'e>(
  error: &ValidationError<'_>,
  branches: &[&'e Vec<ValidationError<'static>>],
) -> Option<Vec<&'e Value>> {
  let mut options = Vec::new();
  for inner in branches.iter().flat_map(|branch| branch.iter()) {
    if inner.instance_path() != error.instance_path() {
      return None;
    }
    match inner.kind() {
      ValidationErrorKind::Constant { expected_value } => options.push(expected_value),
      ValidationErrorKind::Enum { options: values } => options.extend(values.as_array()?.iter()),
      _ => return None,
    }
  }
  (!options.is_empty()).then_some(options)
}

fn enum_diagnostic(instance: &Value, options: &[&Value], pointer: String) -> RawDiagnostic {
  let candidates = options.iter().filter_map(|value| value.as_str()).collect_vec();
  let bad = instance_string(instance);
  RawDiagnostic::builder("config::enum", format!("`{bad}` is not a valid value"))
    .at(pointer)
    .help(suggestion_suffix(&bad, &candidates))
    .build()
}

fn boolean_word_help(kind: &TypeKind, instance: &Value) -> Option<String> {
  let wants_text = match kind {
    TypeKind::Single(ty) => *ty == JsonType::String,
    TypeKind::Multiple(types) => types.contains(JsonType::String),
  };
  (wants_text && instance.is_boolean()).then(boolean_word_hint)
}

fn instance_string(value: &Value) -> String {
  match value {
    Value::String(text) => text.clone(),
    other => other.to_string(),
  }
}
