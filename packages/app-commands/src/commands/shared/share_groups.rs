use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::partition_rules::parse_nested;
#[cfg(feature = "clap")]
use crate::yaml::yaml_read_str;
use derive_more::{Display, Error};
use deser::adapters::TryFromInto;
use deser::{Deserialize, Serialize};
use deser_serde::Serde;
use eyre::Report;
use itertools::Itertools;
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde_json::Value;
use std::borrow::Cow;
use treetime::gtr::shared_params::{SharedParam, SharedParams};
use treetime::partition::share::{ShareError, ShareErrorKind, ShareGroupSpec, ShareSpec};
use treetime_schema::skip_serializing_optionals;
#[cfg(feature = "clap")]
use treetime_utils::error::report_to_string;

const NONE: &str = "none";

const VALUE_FORMS: &str = "a --shared-params value is none, a comma-separated list of exchange-rates, frequencies and \
  gamma-shape, or a map with the keys partitions and params";

pub(crate) fn share_spec(values: &[ShareGroupSetting]) -> Result<ShareSpec, Report> {
  match values {
    [] => Ok(ShareSpec::Default),
    [ShareGroupSetting::None] => Ok(ShareSpec::None),
    values if values.contains(&ShareGroupSetting::None) => Err(argument_error(
      &["shared_params"],
      format!(
        "--shared-params takes 'none' alone, but got {}",
        values.iter().map(|value| format!("'{}'", value.text())).join(", ")
      ),
    )),
    values => Ok(ShareSpec::Groups(
      values.iter().filter_map(ShareGroupSetting::group).collect(),
    )),
  }
}

pub(crate) fn share_argument_error(error: ShareError) -> Report {
  let settings: &[&str] = match error.kind {
    ShareErrorKind::NoRateVariation => &["shared_params", "gamma_categories"],
    ShareErrorKind::NoParams
    | ShareErrorKind::InferredGroupNotAlone
    | ShareErrorKind::UnknownReference
    | ShareErrorKind::AmbiguousReference
    | ShareErrorKind::TooFewMembers
    | ShareErrorKind::NotInferred
    | ShareErrorKind::Overlap => &["shared_params"],
  };
  argument_error(settings, error.message)
}

#[cfg(feature = "clap")]
pub fn parse_share_group(text: &str) -> Result<ShareGroupSetting, String> {
  if text.trim_start().starts_with('{') {
    yaml_read_str(text).map_err(|report| report_to_string(&report))
  } else {
    ShareGroupSetting::from_text(text).map_err(|error| error.message)
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[deser(as = TryFromInto<ShareGroupValue>)]
pub enum ShareGroupSetting {
  None,
  Group(ShareGroupMap),
}

impl ShareGroupSetting {
  fn from_text(text: &str) -> Result<Self, InvalidShareGroup> {
    let text = text.trim();
    if text == NONE {
      return Ok(Self::None);
    }
    let params = text
      .split(',')
      .map(|param| {
        parse_nested::<SharedParam>(&Value::String(param.trim().to_owned())).map_err(|message| InvalidShareGroup {
          message: format!("{VALUE_FORMS}: {message}"),
        })
      })
      .try_collect()?;
    Ok(Self::Group(ShareGroupMap {
      partitions: None,
      params,
    }))
  }

  fn text(&self) -> String {
    match self {
      Self::None => NONE.to_owned(),
      Self::Group(ShareGroupMap {
        partitions: None,
        params,
      }) => params.iter().join(","),
      Self::Group(ShareGroupMap {
        partitions: Some(partitions),
        params,
      }) => format!(
        "{{partitions: [{}], params: [{}]}}",
        partitions.join(", "),
        params.iter().join(", ")
      ),
    }
  }

  fn group(&self) -> Option<ShareGroupSpec> {
    match self {
      Self::None => None,
      Self::Group(ShareGroupMap { partitions, params }) => Some(ShareGroupSpec {
        partitions: partitions.clone(),
        params: SharedParams::from_params(params.iter().copied()),
      }),
    }
  }
}

impl TryFrom<ShareGroupValue> for ShareGroupSetting {
  type Error = InvalidShareGroup;

  fn try_from(value: ShareGroupValue) -> Result<Self, InvalidShareGroup> {
    match value {
      ShareGroupValue::Text(text) => Self::from_text(&text),
      ShareGroupValue::Map(map) => Ok(Self::Group(map)),
      ShareGroupValue::Other(value @ Value::Object(_)) => Err(InvalidShareGroup {
        message: parse_nested::<ShareGroupMap>(&value)
          .err()
          .unwrap_or_else(|| VALUE_FORMS.to_owned()),
      }),
      ShareGroupValue::Other(other) => Err(InvalidShareGroup {
        message: format!("{VALUE_FORMS}, but found {other}"),
      }),
    }
  }
}

impl From<ShareGroupSetting> for ShareGroupValue {
  fn from(setting: ShareGroupSetting) -> Self {
    match setting {
      ShareGroupSetting::Group(map) => Self::Map(map),
      ShareGroupSetting::None => Self::Text(NONE.to_owned()),
    }
  }
}

impl JsonSchema for ShareGroupSetting {
  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("ShareGroupSetting")
  }

  fn json_schema(generator: &mut SchemaGenerator) -> Schema {
    let map = generator.subschema_for::<ShareGroupMap>();
    json_schema!({
      "description": "One share group: `none` alone for no share group, a comma-separated list of the parameters \
        that every partition whose model is infer shares, or a map with the member partitions and the parameters \
        they share",
      "anyOf": [
        { "const": NONE, "description": "No share group: every partition fits its own model." },
        {
          "type": "string",
          "pattern": "^ *(exchange-rates|frequencies|gamma-shape) *(, *(exchange-rates|frequencies|gamma-shape) *)*$",
        },
        map,
      ],
    })
  }
}

/// Partitions that share model parameters
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct ShareGroupMap {
  /// Member partitions: full partition names, alignment labels (every partition of that alignment) or partition
  /// rule names (every partition of that rule; `<alignment label>/<rule name>` with two or more alignments); left
  /// out, every partition whose model is `infer`, and the group is then the only one
  pub partitions: Option<Vec<String>>,

  /// Parameters that the members share: `exchange-rates` and `frequencies` need members whose model is `infer`,
  /// `gamma-shape` needs 2 or more gamma rate categories on every member
  pub params: Vec<SharedParam>,
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidShareGroup {
  #[error(not(source))]
  pub message: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[deser(untagged)]
enum ShareGroupValue {
  Text(String),
  Map(ShareGroupMap),
  Other(#[deser(as = Serde)] Value),
}
