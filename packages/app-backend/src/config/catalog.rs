use crate::check_inputs::InputSlot;
use crate::command::{AppCommandExt, ensure_in_apps, offered_commands};
use crate::config::choices::{SettingChoice, setting_choices};
use crate::config::labels::setting_label;
use app_commands::command::AppCommand;
use app_commands::commands::shared::alignment::{AlignmentItem, AlignmentItemKeys, alignment_item_keys};
use app_commands::commands::shared::share_groups::ShareGroupSetting;
use app_commands::config::cli_flags::setting_arg;
use app_commands::config::cli_rules::setting_conflicts;
use app_commands::config::properties::{
  DEFS_PREFIX, ObjectSetting, PathRole, SettingProperty, def_pointer, object_setting, setting_properties,
};
use app_commands::json_value::JsonValue;
use clap::Arg;
use deser::Serialize;
use eyre::Report;
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use serde_json::{Map, Value};
use std::iter;
use treetime_schema::UNSET_KEY;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::{make_error, make_report};

pub fn setting_catalog() -> Result<SettingCatalog, Report> {
  Ok(SettingCatalog {
    commands: offered_commands().map(command_settings).try_collect()?,
  })
}

pub fn command_settings(command: AppCommand) -> Result<CommandSettings, Report> {
  ensure_in_apps(command)?;
  let schema = command.config_schema().to_value();
  let cli = command.cli_command();
  let defaults = command.default_config()?;
  let properties = setting_properties(&schema)?;

  let args: Vec<&Arg> = properties
    .iter()
    .map(|property| setting_arg(&cli, property))
    .try_collect()?;
  let mut settings = izip!(&properties, &args)
    .map(|(property, arg)| {
      let order = cli
        .get_arguments()
        .position(|candidate| candidate.get_id() == arg.get_id())
        .unwrap_or(usize::MAX);
      let spec = setting_spec(
        &schema,
        property,
        arg,
        &defaults,
        setting_conflicts(&cli, &properties, &args, arg),
      )?;
      Ok((order, arg.get_display_order(), spec))
    })
    .collect::<Result<Vec<_>, Report>>()?;

  let groups = settings
    .iter()
    .sorted_by_key(|(order, _, _)| *order)
    .map(|(_, _, spec)| spec.group.clone())
    .unique()
    .collect_vec();
  settings.sort_by_key(|(order, display_order, spec)| {
    (
      groups.iter().position(|group| *group == spec.group),
      *display_order,
      *order,
    )
  });

  let specs = settings.iter().map(|(_, _, spec)| spec).collect_vec();
  let inputs = command
    .inputs()
    .iter()
    .map(|input| {
      let list = specs.iter().any(|spec| {
        spec.key == input.kind.setting() && matches!(spec.kind, SettingKind::List | SettingKind::AlignmentItems)
      });
      InputSlot::new(*input, list)
    })
    .collect();
  let settings = settings.into_iter().map(|(_, _, spec)| spec).collect_vec();
  Ok(CommandSettings {
    command,
    title: command.title().to_owned(),
    description: command.description().to_owned(),
    inputs,
    uses_dates: command.uses_dates(),
    groups,
    main_settings: command.main_settings().iter().map(|key| (*key).to_owned()).collect(),
    choices: setting_choices(command, &settings)?,
    settings,
    alignment_item_keys: item_keys(command),
  })
}

/// Settings of every command the app runs, as the settings form shows them.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
pub struct SettingCatalog {
  /// Settings of each command.
  pub commands: Vec<CommandSettings>,
}

/// Settings of one command.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
pub struct CommandSettings {
  /// The command.
  pub command: AppCommand,
  /// Name of the analysis as the app shows it, for example `Time tree`.
  pub title: String,
  /// One sentence on what the analysis does.
  pub description: String,
  /// Input files the command reads, in the order the form asks for them.
  pub inputs: Vec<InputSlot>,
  /// Whether the command reads sampling dates from the metadata.
  pub uses_dates: bool,
  /// Setting groups, in the order `treetime <command> --help` lists their headings.
  pub groups: Vec<String>,
  /// Keys of the settings the form shows first, in the order it shows them.
  pub main_settings: Vec<String>,
  /// Settings that the form shows as one choice between options.
  pub choices: Vec<SettingChoice>,
  /// Every setting of the command, by group, in the order `--help` lists them.
  pub settings: Vec<SettingSpec>,
  /// Keys that an item of the alignment setting may set.
  pub alignment_item_keys: Vec<AlignmentItemKey>,
}

/// Key of an alignment item, spelled as in the config.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "snake_case")]
#[deser(rename_all = "snake_case")]
pub enum AlignmentItemKey {
  Path,
  Name,
  Annotation,
  ReadingFrame,
  Partitions,
}

fn item_keys(command: AppCommand) -> Vec<AlignmentItemKey> {
  let AlignmentItemKeys {
    partitions,
    translation_annotation,
  } = alignment_item_keys(command);
  [
    (AlignmentItemKey::Path, true),
    (AlignmentItemKey::Name, true),
    (AlignmentItemKey::Annotation, partitions || translation_annotation),
    (AlignmentItemKey::ReadingFrame, partitions),
    (AlignmentItemKey::Partitions, partitions),
  ]
  .into_iter()
  .filter_map(|(key, read)| read.then_some(key))
  .collect()
}

fn setting_spec(
  schema: &Value,
  setting: &SettingProperty,
  arg: &Arg,
  defaults: &Map<String, Value>,
  conflicts: Vec<String>,
) -> Result<SettingSpec, Report> {
  let key = setting.key.clone();
  let property = schema
    .pointer(&setting.schema_pointer)
    .ok_or_else(|| make_report!("schema has no property at `{}`", setting.schema_pointer))?;
  let long = arg
    .get_long()
    .ok_or_else(|| make_report!("config key `{key}` has no command-line flag"))?;
  let group = arg
    .get_help_heading()
    .ok_or_else(|| make_report!("config key `{key}` has no help heading"))?;
  let description = Description::parse(property.get("description").and_then(Value::as_str).unwrap_or(""));
  let value = value_spec(schema, property, &key)?;
  let base = deref(schema, property)?;

  Ok(SettingSpec {
    label: setting_label(&key),
    flag: format!("--{long}"),
    group: group.to_owned(),
    role: setting.path_role.into(),
    kind: value.kind,
    nullable: value.nullable,
    options: value.options,
    item_kind: value.item_kind,
    fields: value.fields,
    variants: value.variants,
    default_value: defaults.get(&key).cloned().map(JsonValue),
    documented_default: documented_default(property, defaults.get(&key)),
    minimum: base.get("minimum").and_then(Value::as_f64),
    examples: property
      .get("examples")
      .and_then(Value::as_array)
      .map(|examples| examples.iter().cloned().map(JsonValue).collect())
      .unwrap_or_default(),
    value_names: arg
      .get_value_names()
      .unwrap_or_default()
      .iter()
      .map(ToString::to_string)
      .collect(),
    conflicts,
    help: description.help,
    more: description.more,
    key,
  })
}

fn documented_default(property: &Value, default_value: Option<&Value>) -> Option<JsonValue> {
  match default_value {
    Some(_) => None,
    None => property.get("default").cloned().map(JsonValue),
  }
}

/// One setting of a command.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct SettingSpec {
  /// Key of the setting in the configuration, for example `clock_rate`.
  pub key: String,
  /// Name of the setting as the form shows it, for example `Clock rate std. dev.`.
  pub label: String,
  /// Command-line flag, for example `--clock-rate`.
  pub flag: String,
  /// Heading of the setting in `--help`.
  pub group: String,
  /// What the setting names: a file, or a value.
  pub role: SettingRole,
  /// Form of the value, which selects the control that edits it.
  pub kind: SettingKind,
  /// Whether the setting can be unset.
  pub nullable: bool,
  /// Allowed values of an `enum`, `enum-or-text` or `enum-list` setting, and the values that stand for a whole
  /// `shared-params` setting.
  pub options: Vec<SettingOption>,
  /// Type of the items of a `list` setting.
  pub item_kind: ListItemKind,
  /// Fields of the entries of a `records` setting and of the groups of a `shared-params` setting, in the order of the
  /// configuration.
  pub fields: Vec<RecordFieldSpec>,
  /// Entries of a `tree-builder-params` setting, one per tree-building method, each with the fields of that method.
  pub variants: Vec<VariantSpec>,
  /// Value of the setting when the configuration does not set it; absent when the setting has no default.
  pub default_value: Option<JsonValue>,
  /// Value the run uses when the configuration does not set the setting, for a setting without `default_value` that
  /// applies only together with another setting: the run checks it only when a configuration sets it.
  pub documented_default: Option<JsonValue>,
  /// Smallest allowed value of a number, when there is one.
  pub minimum: Option<f64>,
  /// Typical values of the setting, as the configuration spells them; the first one is the value the form fills in
  /// when the setting is turned on.
  pub examples: Vec<JsonValue>,
  /// Names of the values the command-line flag takes, in order, for example `SLACK` and `COUPLING`.
  pub value_names: Vec<String>,
  /// Keys of the settings this setting cannot be used together with, as the command line rejects them.
  pub conflicts: Vec<String>,
  /// First paragraph of the setting's description.
  pub help: String,
  /// Remaining paragraphs of the setting's description.
  pub more: String,
}

/// What a setting names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum SettingRole {
  /// A value that controls the analysis.
  Setting,
  /// Path of an input file.
  Input,
  /// Path template of input files, with a placeholder.
  InputTemplate,
  /// Path of an output file.
  Output,
}

impl From<Option<PathRole>> for SettingRole {
  fn from(role: Option<PathRole>) -> Self {
    match role {
      None => Self::Setting,
      Some(PathRole::Input) => Self::Input,
      Some(PathRole::InputTemplate) => Self::InputTemplate,
      Some(PathRole::Output) => Self::Output,
    }
  }
}

pub(crate) fn value_spec(schema: &Value, property: &Value, key: &str) -> Result<ValueSpec, Report> {
  if let Some(ObjectSetting::TreeBuilderParams) = object_setting(property) {
    return tree_builder_params_spec(schema, property, key);
  }
  kind_spec(schema, property, key, Place::Setting)
}

fn kind_spec(schema: &Value, property: &Value, key: &str, place: Place) -> Result<ValueSpec, Report> {
  let nullable = is_nullable(property);
  let base = deref(schema, property)?;
  let options = enum_options(schema, base)?;
  let types = type_list(base);
  let value = |kind, options, item_kind| ValueSpec {
    kind,
    nullable,
    options,
    item_kind,
    fields: vec![],
    variants: vec![],
    tag: None,
  };

  if !options.is_empty() {
    let kind = if has_free_value(schema, base)? {
      SettingKind::EnumOrText
    } else {
      SettingKind::Enum
    };
    return Ok(value(kind, options, ListItemKind::String));
  }
  if types.contains(&"array") {
    let definition = base
      .get("items")
      .and_then(|items| items.get("$ref"))
      .and_then(Value::as_str)
      .and_then(|reference| reference.strip_prefix(DEFS_PREFIX));
    let items = base.get("items").map(|items| deref(schema, items)).transpose()?;
    if definition == Some(AlignmentItem::schema_name().as_ref()) {
      return Ok(value(SettingKind::AlignmentItems, vec![], ListItemKind::String));
    }
    if let Some(items) = items.filter(|_| definition == Some(ShareGroupSetting::schema_name().as_ref())) {
      return share_group_spec(schema, items, key, nullable);
    }
    if let Some(items) = items.filter(|items| type_list(items).contains(&"object")) {
      return Ok(ValueSpec {
        fields: record_fields(schema, items, key)?,
        ..value(SettingKind::Records, vec![], ListItemKind::String)
      });
    }
    let item_options = items
      .map(|items| enum_options(schema, items))
      .transpose()?
      .unwrap_or_default();
    if item_options.is_empty() {
      let item_types = items.map(type_list).unwrap_or_default();
      return Ok(value(SettingKind::List, vec![], list_item_kind(&item_types, key)?));
    }
    return Ok(value(SettingKind::EnumList, item_options, ListItemKind::String));
  }
  if types.contains(&"boolean") {
    if nullable && place == Place::Setting {
      return make_error!("setting `{key}` is an optional on/off value, which the settings form does not render");
    }
    return Ok(value(SettingKind::Switch, vec![], ListItemKind::String));
  }
  if place == Place::Field {
    if let Some((tag, variants)) = tagged_variants(schema, base, key)? {
      return Ok(ValueSpec {
        variants,
        tag: Some(tag.to_owned()),
        ..value(SettingKind::Variants, vec![], ListItemKind::String)
      });
    }
    if let Some(properties) = object_properties(schema, base)?.filter(|properties| !properties.is_empty()) {
      return Ok(ValueSpec {
        fields: fields_of(schema, &properties, &required_fields(base), key)?,
        ..value(SettingKind::Object, vec![], ListItemKind::String)
      });
    }
  }
  let kind = if types.contains(&"integer") {
    SettingKind::Integer
  } else if types.contains(&"number") {
    SettingKind::Number
  } else if types.contains(&"string") {
    SettingKind::Text
  } else {
    return make_error!("setting `{key}` has a schema construct the settings form does not render");
  };
  Ok(value(kind, vec![], ListItemKind::String))
}

fn share_group_spec(schema: &Value, items: &Value, key: &str, nullable: bool) -> Result<ValueSpec, Report> {
  let branches = items.get("anyOf").and_then(Value::as_array).into_iter().flatten();
  let options = branches
    .clone()
    .map(|branch| enum_options(schema, branch))
    .flatten_ok()
    .try_collect()?;
  let group = branches
    .map(|branch| deref(schema, branch))
    .filter_ok(|branch| type_list(branch).contains(&"object"))
    .next()
    .transpose()?
    .ok_or_else(|| {
      make_report!("setting `{key}` has share groups without a map form, which the settings form does not render")
    })?;
  Ok(ValueSpec {
    kind: SettingKind::SharedParams,
    nullable,
    options,
    item_kind: ListItemKind::String,
    fields: record_fields(schema, group, key)?,
    variants: vec![],
    tag: None,
  })
}

fn tree_builder_params_spec(schema: &Value, property: &Value, key: &str) -> Result<ValueSpec, Report> {
  let base = deref(schema, property)?;
  let methods = base
    .get("properties")
    .and_then(Value::as_object)
    .ok_or_else(|| make_report!("setting `{key}` has no methods"))?;
  let variants = methods
    .iter()
    .map(|(method, entry)| {
      let path = format!("{key}.{method}");
      let fields = record_fields(schema, deref(schema, entry)?, &path)?;
      Ok(VariantSpec {
        value: method.clone(),
        help: Description::parse(entry.get("description").and_then(Value::as_str).unwrap_or("")).help,
        fields,
      })
    })
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(ValueSpec {
    kind: SettingKind::TreeBuilderParams,
    nullable: is_nullable(property),
    options: vec![],
    item_kind: ListItemKind::String,
    fields: vec![],
    variants,
    tag: None,
  })
}

fn tagged_variants<'a>(
  schema: &'a Value,
  base: &'a Value,
  key: &str,
) -> Result<Option<(&'a str, Vec<VariantSpec>)>, Report> {
  let Some(branches) = base.get("oneOf").and_then(Value::as_array) else {
    return Ok(None);
  };
  let branches = branches
    .iter()
    .map(|branch| {
      let branch = if branch.get("properties").is_some() {
        branch
      } else {
        deref(schema, branch)?
      };
      Ok((branch, object_properties(schema, branch)?.unwrap_or_default()))
    })
    .collect::<Result<Vec<_>, Report>>()?;
  let tags = branches
    .iter()
    .map(|(_, properties)| {
      properties
        .iter()
        .filter_map(|(name, property)| Some((*name, property.get("const")?.as_str()?)))
        .collect_vec()
    })
    .collect_vec();
  let Some(tag) = tags
    .first()
    .into_iter()
    .flatten()
    .map(|(name, _)| *name)
    .find(|name| tags.iter().all(|branch| branch.iter().any(|(other, _)| other == name)))
  else {
    return Ok(None);
  };
  izip!(&branches, &tags)
    .map(|((branch, properties), branch_tags)| {
      let value = branch_tags
        .iter()
        .find_map(|(name, value)| (*name == tag).then_some(*value))
        .unwrap_or_default();
      let fields = properties
        .iter()
        .filter(|(name, _)| *name != tag)
        .map(|(name, property)| (*name, *property))
        .collect_vec();
      Ok(VariantSpec {
        value: value.to_owned(),
        help: Description::parse(branch.get("description").and_then(Value::as_str).unwrap_or("")).help,
        fields: fields_of(schema, &fields, &required_fields(branch), &format!("{key}.{value}"))?,
      })
    })
    .collect::<Result<Vec<_>, Report>>()
    .map(|variants| Some((tag, variants)))
}

fn object_properties<'a>(schema: &'a Value, node: &'a Value) -> Result<Option<Vec<(&'a str, &'a Value)>>, Report> {
  let parts = iter::once(Ok(node))
    .chain(node.get("$ref").map(|_| deref(schema, node)))
    .chain(
      node
        .get("allOf")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|part| deref(schema, part)),
    )
    .collect::<Result<Vec<_>, Report>>()?;
  let properties = parts
    .iter()
    .filter_map(|part| part.get("properties").and_then(Value::as_object))
    .flatten()
    .map(|(name, property)| (name.as_str(), property))
    .collect_vec();
  let is_object = parts
    .iter()
    .any(|part| type_list(part).contains(&"object") || part.get("properties").is_some());
  Ok(is_object.then_some(properties))
}

fn required_fields(node: &Value) -> Vec<&str> {
  node
    .get("required")
    .and_then(Value::as_array)
    .into_iter()
    .flatten()
    .filter_map(Value::as_str)
    .collect_vec()
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ValueSpec {
  pub kind: SettingKind,
  pub nullable: bool,
  pub options: Vec<SettingOption>,
  pub item_kind: ListItemKind,
  pub fields: Vec<RecordFieldSpec>,
  pub variants: Vec<VariantSpec>,
  pub tag: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Place {
  Setting,
  Field,
}

fn record_fields(schema: &Value, items: &Value, key: &str) -> Result<Vec<RecordFieldSpec>, Report> {
  let properties = items
    .get("properties")
    .and_then(Value::as_object)
    .filter(|properties| !properties.is_empty())
    .ok_or_else(|| {
      make_report!(
        "list setting `{key}` has objects without named fields as items, which the settings form does not render"
      )
    })?
    .iter()
    .map(|(name, field)| (name.as_str(), field))
    .collect_vec();
  fields_of(schema, &properties, &required_fields(items), key)
}

fn fields_of(
  schema: &Value,
  properties: &[(&str, &Value)],
  required: &[&str],
  key: &str,
) -> Result<Vec<RecordFieldSpec>, Report> {
  properties
    .iter()
    .map(|(name, field)| {
      let path = format!("{key}.{name}");
      let value = kind_spec(schema, field, &path, Place::Field)?;
      if value.kind == SettingKind::Records {
        return make_error!(
          "field `{path}` is a list of objects inside a list of objects, which the settings form does not render"
        );
      }
      let description = Description::parse(field.get("description").and_then(Value::as_str).unwrap_or(""));
      Ok(RecordFieldSpec {
        key: (*name).to_owned(),
        label: setting_label(name),
        kind: value.kind,
        nullable: value.nullable || !required.contains(name),
        options: value.options,
        item_kind: value.item_kind,
        fields: value.fields,
        variants: value.variants,
        tag: value.tag,
        documented_default: field.get("default").cloned().map(JsonValue),
        examples: field
          .get("examples")
          .and_then(Value::as_array)
          .map(|examples| examples.iter().cloned().map(JsonValue).collect())
          .unwrap_or_default(),
        help: description.help,
        more: description.more,
      })
    })
    .collect()
}

/// One field of the entries of a `records` setting.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct RecordFieldSpec {
  /// Key of the field in an entry, for example `name`.
  pub key: String,
  /// Name of the field as the form shows it, for example `Name`.
  pub label: String,
  /// Form of the value, which selects the control that edits it; never `records`.
  pub kind: SettingKind,
  /// Whether an entry can leave the field out.
  pub nullable: bool,
  /// Allowed values of an `enum`, `enum-or-text` or `enum-list` field.
  pub options: Vec<SettingOption>,
  /// Type of the items of a `list` field.
  pub item_kind: ListItemKind,
  /// Fields of an `object` field, in the order of the configuration.
  pub fields: Vec<RecordFieldSpec>,
  /// Forms of a `variants` field.
  pub variants: Vec<VariantSpec>,
  /// Key of the field that names the form of a `variants` field, for example `kind`.
  pub tag: Option<String>,
  /// Value the command uses when an entry leaves the field out, as the form shows it; absent when the field has none.
  pub documented_default: Option<JsonValue>,
  /// Typical values of the field, as the configuration spells them.
  pub examples: Vec<JsonValue>,
  /// First paragraph of the field's description.
  pub help: String,
  /// Remaining paragraphs of the field's description.
  pub more: String,
}

/// One form of a `variants` field, or one method entry of a `tree-builder-params` setting.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct VariantSpec {
  /// Value of the tag field that selects the form, or the name of the method, as the configuration spells it.
  pub value: String,
  /// Description of the form.
  pub help: String,
  /// Fields of the form besides the tag, in the order of the configuration.
  pub fields: Vec<RecordFieldSpec>,
}

/// Form of a setting's value.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum SettingKind {
  /// On or off.
  Switch,
  /// One of a set of values.
  Enum,
  /// One of a set of values, or a value entered as text, for example `opt`, `skyline` or the time scale `10y`.
  EnumOrText,
  /// A whole number.
  Integer,
  /// A number.
  Number,
  /// Text.
  Text,
  /// A list of text or numbers.
  List,
  /// A list of values from a set.
  EnumList,
  /// A list of entries, each with named fields of the kinds above.
  Records,
  /// A list of alignment items: the path of each FASTA file, or a map with the path, the annotation, and the
  /// partition rules of the alignment.
  AlignmentItems,
  /// A list of share groups: `none` alone, or groups, each with its member partitions and the parameters they share.
  SharedParams,
  /// A map of named fields, each of the kinds above; only a field of a `records`, `variants`, or `tree-builder-params`
  /// value takes this kind.
  Object,
  /// One of several forms, each a map whose tag field names the form, with the fields of that form; only a field takes
  /// this kind. The tag field is the one that every form sets to its constant value, such as `kind`.
  Variants,
  /// A map with at most one entry, named after the tree-building method of `tree_builder`, which holds an optional
  /// preset and the fields of that method; each field left out takes its value from the preset.
  TreeBuilderParams,
}

fn list_item_kind(types: &[&str], key: &str) -> Result<ListItemKind, Report> {
  if types.contains(&"integer") {
    Ok(ListItemKind::Integer)
  } else if types.contains(&"number") {
    Ok(ListItemKind::Number)
  } else if types.contains(&"string") {
    Ok(ListItemKind::String)
  } else {
    make_error!("list setting `{key}` has items the settings form does not render")
  }
}

/// Type of the items of a list setting.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum ListItemKind {
  String,
  Number,
  Integer,
}

fn is_nullable(property: &Value) -> bool {
  property.get(UNSET_KEY) == Some(&Value::Bool(true))
}

fn enum_options(schema: &Value, node: &Value) -> Result<Vec<SettingOption>, Report> {
  let target = deref(schema, node)?;
  let direct = target
    .get("enum")
    .and_then(Value::as_array)
    .into_iter()
    .flatten()
    .filter_map(Value::as_str)
    .map(|value| SettingOption {
      value: value.to_owned(),
      help: String::new(),
    });
  let constant = target.get("const").and_then(Value::as_str).map(|value| SettingOption {
    value: value.to_owned(),
    help: Description::parse(target.get("description").and_then(Value::as_str).unwrap_or("")).help,
  });
  let mut options = direct.chain(constant).collect_vec();
  for branch in target.get("oneOf").and_then(Value::as_array).into_iter().flatten() {
    options.extend(enum_options(schema, branch)?);
  }
  Ok(options)
}

fn has_free_value(schema: &Value, node: &Value) -> Result<bool, Report> {
  let target = deref(schema, node)?;
  target
    .get("oneOf")
    .and_then(Value::as_array)
    .into_iter()
    .flatten()
    .map(|branch| deref(schema, branch))
    .process_results(|mut branches| {
      branches.any(|branch| branch.get("enum").is_none() && branch.get("const").is_none())
    })
}

/// One allowed value of a setting.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct SettingOption {
  /// The value, as the configuration spells it.
  pub value: String,
  /// Description of the value, when it has one.
  pub help: String,
}

fn deref<'a>(schema: &'a Value, node: &'a Value) -> Result<&'a Value, Report> {
  match node.get("$ref").and_then(Value::as_str) {
    None => Ok(node),
    Some(reference) => {
      let name = reference
        .strip_prefix(DEFS_PREFIX)
        .ok_or_else(|| make_report!("schema reference `{reference}` is not a local definition"))?;
      schema
        .pointer(&def_pointer(name))
        .ok_or_else(|| make_report!("schema has no definition `{name}`"))
    },
  }
}

fn type_list(node: &Value) -> Vec<&str> {
  match node.get("type") {
    Some(Value::String(single)) => vec![single.as_str()],
    Some(Value::Array(types)) => types.iter().filter_map(Value::as_str).collect(),
    _ => vec![],
  }
}

struct Description {
  help: String,
  more: String,
}

impl Description {
  fn parse(description: &str) -> Self {
    let paragraphs = description
      .lines()
      .map(str::trim)
      .chunk_by(|line| line.is_empty())
      .into_iter()
      .filter(|(blank, _)| !blank)
      .map(|(_, mut lines)| lines.join(" "))
      .collect_vec();
    Self {
      help: paragraphs.first().cloned().unwrap_or_default(),
      more: paragraphs.iter().skip(1).join("\n\n"),
    }
  }
}
