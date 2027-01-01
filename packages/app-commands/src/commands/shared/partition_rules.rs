use crate::commands::shared::argument_error::ArgumentError;
use crate::commands::shared::documented_default::documented_default;
use crate::commands::shared::model::{GtrModelNameCli, MODEL_DEFAULT, ModelArgs, ModelSource, parse_model_params};
use crate::config::load::{InvalidSetting, read_settings};
use crate::yaml::boolean_word_hint;
use derive_more::{Display, Error};
use deser::adapters::TryFromInto;
use deser::de::DeserializeOwned;
use deser::{Deserialize, Serialize};
use deser_serde::Serde;
use eyre::Report;
use itertools::Itertools;
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde_json::Value;
use std::borrow::Cow;
use std::fmt::Display;
use std::num::NonZeroUsize;
use std::slice;
use strum_macros::{EnumIter, EnumString};
use treetime::gtr::get_gtr::GtrModel;
use treetime::partition::resolve::AlignmentLabel;
use treetime::partition::resolve_error::{ResolveError, ResolveErrorKind};
use treetime::partition::rules::{Axis, CodonPosition, RuleName, RuleSelection, RuleSpec};
use treetime::partition::sites::SiteRange;
use treetime_schema::skip_serializing_optionals;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[deser(as = TryFromInto<PartitionRulesValue>)]
pub enum PartitionRules {
  Preset(PartitionPreset),
  Rules(Vec<PartitionRule>),
}

impl PartitionRules {
  pub fn rules(&self) -> Cow<'_, [PartitionRule]> {
    match self {
      Self::Preset(preset) => Cow::Owned(preset.rules()),
      Self::Rules(rules) => Cow::Borrowed(rules),
    }
  }

  pub fn rule_specs(&self, alignment: &AlignmentLabel, run: &ModelArgs) -> Result<Vec<RuleSpec>, ResolveError> {
    self
      .rules()
      .iter()
      .zip(1..)
      .map(|(rule, number)| rule.rule_spec(alignment, number, run))
      .collect()
  }
}

impl TryFrom<PartitionRulesValue> for PartitionRules {
  type Error = InvalidPartitionRules;

  fn try_from(value: PartitionRulesValue) -> Result<Self, InvalidPartitionRules> {
    match value {
      PartitionRulesValue::Preset(preset) => Ok(Self::Preset(preset)),
      PartitionRulesValue::Rules(rules) if !rules.is_empty() => Ok(Self::Rules(rules)),
      PartitionRulesValue::Rules(_) => Err(InvalidPartitionRules {
        message: invalid_rules_message(&Value::Array(vec![])),
      }),
      PartitionRulesValue::Other(value) => Err(InvalidPartitionRules {
        message: invalid_rules_message(&value),
      }),
    }
  }
}

impl JsonSchema for PartitionRules {
  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("PartitionRules")
  }

  fn json_schema(generator: &mut SchemaGenerator) -> Schema {
    let preset = generator.subschema_for::<PartitionPreset>();
    let rule = generator.subschema_for::<PartitionRule>();
    json_schema!({
      "description": "Partitions of the alignment: a preset, or a list of partition rules. Without the key, the \
        alignment is one partition.",
      "anyOf": [
        preset,
        { "type": "array", "items": rule, "minItems": 1 },
      ],
    })
  }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[deser(untagged)]
enum PartitionRulesValue {
  Preset(PartitionPreset),
  Rules(Vec<PartitionRule>),
  Other(#[deser(as = Serde)] Value),
}

impl From<PartitionRules> for PartitionRulesValue {
  fn from(rules: PartitionRules) -> Self {
    match rules {
      PartitionRules::Preset(preset) => Self::Preset(preset),
      PartitionRules::Rules(rules) => Self::Rules(rules),
    }
  }
}

/// Name of a fixed list of partition rules
#[derive(Debug, Clone, Copy, PartialEq, Eq, JsonSchema, Serialize, Deserialize, Display, EnumString, EnumIter)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
#[strum(serialize_all = "kebab-case")]
pub enum PartitionPreset {
  /// One partition per CDS, and the non-coding sites: the rules `[{cds: each}]`
  #[display("cds")]
  Cds,
  /// One partition per codon position, and the non-coding sites: the rules `[{codon_positions: each}]`
  #[display("codon-positions")]
  CodonPositions,
}

impl PartitionPreset {
  pub fn rules(self) -> Vec<PartitionRule> {
    let rule = match self {
      Self::Cds => PartitionRule {
        cds: Some(AxisValue::Each),
        ..PartitionRule::default()
      },
      Self::CodonPositions => PartitionRule {
        codon_positions: Some(AxisValue::Each),
        ..PartitionRule::default()
      },
    };
    vec![rule]
  }
}

impl AxisItem for String {
  const NOUN: &'static str = "label";
}

impl AxisItem for CodonPosition {
  const NOUN: &'static str = "codon position";
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidPartitionRules {
  #[error(not(source))]
  pub message: String,
}

fn invalid_rules_message(value: &Value) -> String {
  const FORMS: &str = "give a preset (cds, codon-positions) or a list of partition rules";
  match value {
    Value::String(text) => format!("{FORMS}; '{text}' is not a preset"),
    Value::Array(rules) if rules.is_empty() => format!("{FORMS}; the list is empty"),
    Value::Array(rules) => rules
      .iter()
      .zip(1..)
      .find_map(|(rule, number)| {
        parse_nested::<PartitionRule>(rule)
          .err()
          .map(|message| format!("partition rule {number}: {message}"))
      })
      .unwrap_or_else(|| FORMS.to_owned()),
    other => format!("{FORMS}; found {other}"),
  }
}

/// One partition rule: it selects sites of the alignment and makes one or more partitions of them
///
/// The selecting keys `cds`, `peptides`, `codon_positions`, `noncoding` and `sites` give the kind of the rule. A rule
/// with `cds`, `peptides` or `codon_positions` selects coding sites; `noncoding: true` selects the sites outside every
/// CDS; a rule with only `sites` selects its sites, coding or not; a rule without a selecting key takes the sites that
/// the other rules leave, and an alignment has at most one such rule. Rules with `cds`, `peptides`, `codon_positions`
/// or `noncoding` need the `annotation` or the `reading_frame` of the alignment. The axes `cds`, `peptides` and
/// `codon_positions` take values of one form, and the rule makes one partition per combination of the blocks of its
/// axes; at most one axis of a rule takes `rest` or `each-rest`. Two rules that select one site are an error. Without
/// a rule that takes the sites the other rules leave, coding sites that no rule selects are an error, and non-coding
/// sites that no rule selects form the partition `noncoding`; on an alignment without `annotation` and
/// `reading_frame`, every site that no rule selects is an error.
#[derive(Debug, Clone, Default, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
#[schemars(deny_unknown_fields)]
#[deser(default, deny_unknown_fields)]
pub struct PartitionRule {
  /// Name of the partition of the rule, or the prefix of the names of the partitions of a rule that makes several:
  /// text without `/`, unique among the rules of the alignment. Left out, the names come from the blocks of the rule
  /// (`ORF1a+ORF1b.cp3`, `other-cds`, `noncoding`), and a rule with only `sites` makes a partition without a name
  pub name: Option<RuleName>,

  /// CDSs of the rule, by their labels in the annotation; left out on a rule with `peptides` or `codon_positions`,
  /// `all`. A CDS owns the coding sites where it is the longest CDS that covers them
  pub cds: Option<AxisValue<String>>,

  /// Mature peptides of the CDSs of the rule, by their labels; only together with `cds`. Left out, the CDSs are not
  /// split. The sites of a CDS outside every peptide form the peptide block `rest`
  pub peptides: Option<AxisValue<String>>,

  /// Codon positions of the rule, from 1 to 3, in the reading frame of the CDS that owns each site; left out on a rule
  /// with `cds` or `peptides`, `all`: the positions 1, 2 and 3 in one partition
  pub codon_positions: Option<AxisValue<CodonPosition>>,

  /// `true` selects the sites outside every CDS; not together with `cds`, `peptides` or `codon_positions`. The key
  /// takes only `true`: leave it out on a rule that does not select the non-coding sites
  #[schemars(extend("const" = true))]
  pub noncoding: Option<bool>,

  /// Sites of the rule, as site ranges numbered from 1: `a`, `a-b`, or `a-b\k` for every k-th site from a to b. Alone,
  /// they select these sites, coding or not; with the other selecting keys, they narrow the selection to these sites
  pub sites: Option<Vec<SiteRange>>,

  /// Substitution model of the partitions of the rule; left out, the model of `--model`
  #[schemars(transform = documented_default(&MODEL_DEFAULT))]
  pub model: Option<GtrModelNameCli>,

  /// Parameters of the model of the rule, as the `key=value` items of `--model-params`; they replace the run's list.
  /// Left out, the run's `--model-params` when the rule sets no `model`, else none, so every key keeps its default
  pub model_params: Option<Vec<String>>,

  /// Explicit 1-based partition sort key used by exported frozen layouts to preserve exact partition ordering
  /// (for example when a leading non-coding region or appended hypervariable partition precedes or follows other
  /// partitions); left out, partitions are ordered by TreeTime's default rule ordering
  pub order: Option<NonZeroUsize>,
}

impl PartitionRule {
  pub fn rule_spec(
    &self,
    alignment: &AlignmentLabel,
    number: usize,
    run: &ModelArgs,
  ) -> Result<RuleSpec, ResolveError> {
    let subject = format!("{}, partition rule {number}", alignment.subject());
    let error =
      |kind: ResolveErrorKind, message: String| ResolveError::of_rule(kind, alignment.number, number, message);
    let coding = self.cds.is_some() || self.peptides.is_some() || self.codon_positions.is_some();
    let noncoding = match self.noncoding {
      None => false,
      Some(true) => true,
      Some(false) => {
        return Err(error(
          ResolveErrorKind::RuleForm,
          format!(
            "{subject}: `noncoding` takes only `true`, which selects the sites outside every CDS: leave the key out \
             on a rule that does not select them"
          ),
        ));
      },
    };
    if noncoding && coding {
      return Err(error(
        ResolveErrorKind::RuleForm,
        format!(
          "{subject}: `noncoding: true` selects the sites outside every CDS, so it cannot go together with `cds`, \
           `peptides` or `codon_positions`"
        ),
      ));
    }
    if self.peptides.is_some() && self.cds.is_none() {
      return Err(error(
        ResolveErrorKind::RuleForm,
        format!("{subject}: `peptides` splits the CDSs of `cds`, so the rule needs `cds`"),
      ));
    }
    let sites = self.sites.clone();
    let selection = if coding {
      RuleSelection::Coding {
        cds: self.cds.as_ref().map_or(Axis::All, core_axis),
        peptides: self.peptides.as_ref().map(core_axis),
        codon_positions: self.codon_positions.as_ref().map_or(Axis::All, core_axis),
        sites,
      }
    } else if noncoding {
      RuleSelection::Noncoding { sites }
    } else if let Some(sites) = sites {
      RuleSelection::Sites(sites)
    } else {
      RuleSelection::Fallback
    };
    let model = self
      .model(&subject, run)
      .map_err(|ArgumentError { message, .. }| error(ResolveErrorKind::RuleModel, message))?;
    Ok(RuleSpec {
      name: self.name.clone(),
      selection,
      model,
      order: self.order,
    })
  }

  fn model(&self, subject: &str, run: &ModelArgs) -> Result<Option<GtrModel>, ArgumentError> {
    let params = match (&self.model, &self.model_params) {
      (None, None) => return Ok(None),
      (_, Some(params)) => params.as_slice(),
      (Some(_), None) => &[],
    };
    let model = self.model.or(run.model).unwrap_or(MODEL_DEFAULT);
    parse_model_params(model, params, ModelSource::Rule { label: subject }).map(Some)
  }
}

fn core_axis<T: Clone>(value: &AxisValue<T>) -> Axis<T> {
  match value {
    AxisValue::All => Axis::All,
    AxisValue::Each => Axis::Each,
    AxisValue::Rest => Axis::Rest,
    AxisValue::EachRest => Axis::EachRest,
    AxisValue::Block(block) => Axis::Blocks(vec![block.clone()]),
    AxisValue::Blocks(blocks) => Axis::Blocks(blocks.clone()),
  }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[deser(as = TryFromInto<AxisValueRepr<T>>)]
pub enum AxisValue<T> {
  All,
  Each,
  Rest,
  EachRest,
  Block(Vec<T>),
  Blocks(Vec<Vec<T>>),
}

impl<T: AxisItem + DeserializeOwned> TryFrom<AxisValueRepr<T>> for AxisValue<T> {
  type Error = InvalidAxisValue;

  fn try_from(repr: AxisValueRepr<T>) -> Result<Self, InvalidAxisValue> {
    let invalid = |message: String| InvalidAxisValue { message };
    match repr {
      AxisValueRepr::Keyword(keyword) => Ok(match keyword {
        AxisKeyword::All => Self::All,
        AxisKeyword::Each => Self::Each,
        AxisKeyword::Rest => Self::Rest,
        AxisKeyword::EachRest => Self::EachRest,
      }),
      AxisValueRepr::Block(block) => {
        check_blocks(slice::from_ref(&block)).map_err(invalid)?;
        Ok(Self::Block(block))
      },
      AxisValueRepr::Blocks(blocks) => {
        check_blocks(&blocks).map_err(invalid)?;
        Ok(Self::Blocks(blocks))
      },
      AxisValueRepr::Other(value) => Err(invalid(invalid_axis_message::<T>(&value))),
    }
  }
}

impl<T: AxisItem> JsonSchema for AxisValue<T> {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Owned(format!("AxisValue_{}", T::schema_name()))
  }

  fn json_schema(generator: &mut SchemaGenerator) -> Schema {
    let item = generator.subschema_for::<T>();
    json_schema!({
      "anyOf": [
        {
          "type": "string",
          "enum": ["all", "each", "rest", "each-rest"],
          "description": "all: one block of every value; each: one block per value; rest: one block of the values \
            that no other rule names; each-rest: one block per value that no other rule names",
        },
        {
          "type": "array",
          "items": item,
          "minItems": 1,
          "uniqueItems": true,
          "description": "One block of these values",
        },
        {
          "type": "array",
          "items": { "type": "array", "items": item, "minItems": 1 },
          "minItems": 1,
          "description": "One block per inner list",
        },
      ],
    })
  }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[deser(untagged)]
enum AxisValueRepr<T> {
  Keyword(AxisKeyword),
  Block(Vec<T>),
  Blocks(Vec<Vec<T>>),
  Other(#[deser(as = Serde)] Value),
}

impl<T: AxisItem> From<AxisValue<T>> for AxisValueRepr<T> {
  fn from(value: AxisValue<T>) -> Self {
    match value {
      AxisValue::All => Self::Keyword(AxisKeyword::All),
      AxisValue::Each => Self::Keyword(AxisKeyword::Each),
      AxisValue::Rest => Self::Keyword(AxisKeyword::Rest),
      AxisValue::EachRest => Self::Keyword(AxisKeyword::EachRest),
      AxisValue::Block(block) => Self::Block(block),
      AxisValue::Blocks(blocks) => Self::Blocks(blocks),
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{message}")]
pub struct InvalidAxisValue {
  #[error(not(source))]
  pub message: String,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[deser(rename_all = "kebab-case")]
enum AxisKeyword {
  All,
  Each,
  Rest,
  EachRest,
}

fn invalid_axis_message<T: AxisItem + DeserializeOwned>(value: &Value) -> String {
  let forms = format!(
    "an axis takes all, each, rest, each-rest, a list of {noun}s, or a list of lists of {noun}s",
    noun = T::NOUN
  );
  let element_error = |value: &Value| match value {
    Value::Bool(word) => Some(format!(
      "`{word}` is not a {noun}; {hint}",
      noun = T::NOUN,
      hint = boolean_word_hint()
    )),
    _ => parse_nested::<T>(value).err().map(|report| report.to_string()),
  };
  match value {
    Value::String(text) => format!("{forms}, but found '{text}'"),
    Value::Array(items) => items
      .iter()
      .flat_map(|item| match item {
        Value::Array(inner) => inner.iter().collect_vec(),
        _ => vec![item],
      })
      .find_map(element_error)
      .map_or_else(
        || {
          format!(
            "{forms}; a list holds either {noun}s or lists, not both",
            noun = T::NOUN
          )
        },
        |error| format!("{forms}: {error}"),
      ),
    other => format!("{forms}, but found {other}"),
  }
}

pub(crate) fn parse_nested<T: DeserializeOwned>(value: &Value) -> Result<T, Report> {
  read_settings(value).map_err(|report| {
    let message = match report.downcast_ref::<InvalidSetting>() {
      Some(InvalidSetting { pointer, message }) => {
        let message = message.strip_prefix("invalid value: ").unwrap_or(message);
        match pointer.strip_prefix('/') {
          Some(place) if !place.is_empty() => format!("`{}`: {message}", place.replace('/', ".")),
          _ => message.to_owned(),
        }
      },
      None => report.root_cause().downcast_ref::<deser::Error>().map_or_else(
        || report.root_cause().to_string(),
        |error| {
          let message = error.message();
          message.strip_prefix("invalid value: ").unwrap_or(message).to_owned()
        },
      ),
    };
    report.wrap_err(message)
  })
}

fn check_blocks<T: AxisItem>(blocks: &[Vec<T>]) -> Result<(), String> {
  if blocks.is_empty() || blocks.iter().any(Vec::is_empty) {
    return Err(format!(
      "an axis list needs at least one {noun}, and each inner list too",
      noun = T::NOUN
    ));
  }
  let values = blocks.iter().flatten().collect_vec();
  match values
    .iter()
    .enumerate()
    .find(|(index, value)| values[..*index].contains(value))
  {
    Some((_, repeated)) => Err(format!(
      "the {noun} {repeated} is listed more than once in one axis",
      noun = T::NOUN
    )),
    None => Ok(()),
  }
}

pub trait AxisItem: Clone + Display + PartialEq + JsonSchema + 'static {
  const NOUN: &'static str;
}
