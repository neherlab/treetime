use crate::check_config::{CheckConfigRequest, CheckConfigResponse};
use crate::check_inputs::{CheckInputsRequest, InputFacts};
use crate::command::CommandOutcome;
use crate::config::catalog::SettingCatalog;
use crate::error::ErrorResponse;
use crate::events::JobEvent;
use crate::results::clades::{CladeInRuns, CladeRequest};
use crate::results::compare::{CompareRunsRequest, RunComparison};
use crate::results::outputs::FinishedRun;
use crate::results::run_results::RunView;
use crate::run::RunRequest;
use crate::version::VersionInfo;
use crate::web_command::WebCommand;
use app_commands::command::AppCommand;
use app_commands::config::cli_flags::annotated_config_schema;
use app_commands::config::properties::DEFS_PREFIX;
use app_commands::config::schema::{SCHEMA_KEY, draft2020_settings};
use app_commands::data_index::DataIndex;
use eyre::Report;
use heck::ToUpperCamelCase;
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use schemars::generate::SchemaSettings;
use serde_json::{Map, Value, json};
use strum::IntoEnumIterator;
use treetime_utils::make_error;

const OPENAPI_VERSION: &str = "3.1.0";

const COMPONENTS_PREFIX: &str = "#/components/schemas/";

const UNION_ROOT_KEYS: &[&str] = &["description", "oneOf", "type", "properties", "required"];

const REQUIRED_KEY: &str = "required";

const SCHEMA_MAPS: &[&str] = &["properties", "$defs", "patternProperties"];

const SCHEMA_LISTS: &[&str] = &["anyOf", "oneOf", "allOf", "prefixItems"];

const SCHEMA_SINGLES: &[&str] = &["items", "additionalProperties", "not", "if", "then", "else"];

type AddType = fn(&mut Map<String, Value>, &SchemaSettings) -> Result<(), Report>;

const REQUEST_TYPES: &[AddType] = &[
  add_type::<CheckConfigRequest>,
  add_type::<CheckInputsRequest>,
  add_type::<FinishedRun>,
  add_type::<CompareRunsRequest>,
  add_type::<CladeRequest>,
  add_type::<RunRequest>,
];

const REPLY_TYPES: &[AddType] = &[
  add_type::<CheckConfigResponse>,
  add_type::<InputFacts>,
  add_type::<RunView>,
  add_type::<RunComparison>,
  add_type::<CladeInRuns>,
  add_type::<VersionInfo>,
  add_type::<CommandOutcome>,
  add_type::<JobEvent>,
  add_type::<ErrorResponse>,
  add_type::<SettingCatalog>,
  add_type::<DataIndex>,
];

pub fn contracts_document() -> Result<Value, Report> {
  let mut components = Map::new();
  let replies = draft2020_settings().for_serialize();
  for add in REPLY_TYPES {
    add(&mut components, &replies)?;
  }
  let mut requests = Map::new();
  let request_settings = draft2020_settings().for_deserialize();
  for add in REQUEST_TYPES {
    add(&mut requests, &request_settings)?;
  }
  for (name, request) in requests {
    add_request_schema(&mut components, name, request)?;
  }
  for command in WebCommand::iter() {
    add_config(&mut components, AppCommand::from(command))?;
  }
  add_discriminators(&mut components)?;
  let schemas: Map<String, Value> = components.into_iter().sorted_by(|(a, _), (b, _)| a.cmp(b)).collect();
  Ok(json!({
    "openapi": OPENAPI_VERSION,
    "info": {
      "title": "TreeTime web module contracts",
      "description": "Schemas of the values that cross between the TreeTime WebAssembly module and the web app.",
      "version": env!("CARGO_PKG_VERSION"),
      "license": { "name": env!("CARGO_PKG_LICENSE") },
    },
    "components": { "schemas": schemas },
  }))
}

fn add_discriminators(components: &mut Map<String, Value>) -> Result<(), Report> {
  let unions = components
    .iter()
    .filter_map(|(name, schema)| tagged_union(name, schema).transpose())
    .collect::<Result<Vec<_>, _>>()?;
  for union in unions {
    for (variant_name, variant) in union.variants {
      if components.contains_key(&variant_name) {
        return make_error!(
          "the variant `{variant_name}` of the tagged union `{}` has the name of another schema; rename one of the types",
          union.name
        );
      }
      components.insert(variant_name, variant);
    }
    components.insert(union.name, union.schema);
  }
  Ok(())
}

fn add_request_schema(components: &mut Map<String, Value>, name: String, request: Value) -> Result<(), Report> {
  match components.get(&name) {
    None => {
      components.insert(name, request);
      Ok(())
    },
    Some(reply) if reply_fits_request(&without_annotations(reply), &without_annotations(&request)) => Ok(()),
    Some(_) => make_error!(
      "the reply schema of `{name}` accepts values that its request schema rejects; give the request type its own name"
    ),
  }
}

fn reply_fits_request(reply: &Value, request: &Value) -> bool {
  match (reply, request) {
    (Value::Object(reply), Value::Object(request)) => reply.keys().chain(request.keys()).all(|key| {
      if key == REQUIRED_KEY {
        let required = |schema: &Map<String, Value>| schema.get(REQUIRED_KEY).cloned().unwrap_or_else(|| json!([]));
        requires_at_least(&required(reply), &required(request))
      } else {
        reply
          .get(key)
          .zip(request.get(key))
          .is_some_and(|(reply, request)| reply_fits_request(reply, request))
      }
    }),
    (Value::Array(reply), Value::Array(request)) => {
      reply.len() == request.len() && izip!(reply, request).all(|(reply, request)| reply_fits_request(reply, request))
    },
    _ => reply == request,
  }
}

fn requires_at_least(reply: &Value, request: &Value) -> bool {
  match (reply.as_array(), request.as_array()) {
    (Some(reply), Some(request)) => request.iter().all(|key| reply.contains(key)),
    _ => reply == request,
  }
}

fn without_annotations(schema: &Value) -> Value {
  let mut schema = schema.clone();
  strip_keys(&mut schema, &["description", "default"]);
  schema
}

fn add_type<T: JsonSchema>(components: &mut Map<String, Value>, settings: &SchemaSettings) -> Result<(), Report> {
  let schema = settings.clone().into_generator().into_root_schema_for::<T>();
  add_root(components, &T::schema_name(), schema.to_value())
}

fn add_config(components: &mut Map<String, Value>, command: AppCommand) -> Result<(), Report> {
  let mut schema = annotated_config_schema(command)?.to_value();
  if let Some(Value::Object(properties)) = schema.get_mut("properties") {
    properties.remove(SCHEMA_KEY);
  }
  strip_keys(&mut schema, &["default"]);
  add_root(components, &command.config_schema_name(), schema)
}

fn add_root(components: &mut Map<String, Value>, name: &str, mut root: Value) -> Result<(), Report> {
  let defs = match &mut root {
    Value::Object(object) => {
      object.remove("$schema");
      object.remove("title");
      object.remove("$defs")
    },
    _ => return make_error!("the schema of `{name}` is not an object"),
  };
  rewrite_refs(&mut root);
  if let Some(Value::Object(defs)) = defs {
    for (def_name, mut def) in defs {
      rewrite_refs(&mut def);
      insert_unique(components, &def_name, def)?;
    }
  }
  insert_unique(components, name, root)
}

fn insert_unique(components: &mut Map<String, Value>, name: &str, schema: Value) -> Result<(), Report> {
  match components.get(name) {
    Some(existing) if *existing != schema => {
      make_error!("two different schemas are named `{name}`; rename one of the types")
    },
    Some(_) => Ok(()),
    None => {
      components.insert(name.to_owned(), schema);
      Ok(())
    },
  }
}

fn rewrite_refs(value: &mut Value) {
  match value {
    Value::Object(object) => {
      for (key, child) in object.iter_mut() {
        match child {
          Value::String(reference) if key == "$ref" => {
            if let Some(def) = reference.strip_prefix(DEFS_PREFIX) {
              *reference = format!("{COMPONENTS_PREFIX}{def}");
            }
          },
          _ => rewrite_refs(child),
        }
      }
    },
    Value::Array(items) => items.iter_mut().for_each(rewrite_refs),
    _ => {},
  }
}

fn strip_keys(schema: &mut Value, keys: &[&str]) {
  let Value::Object(object) = schema else {
    return;
  };
  for key in keys {
    object.remove(*key);
  }
  for key in SCHEMA_MAPS {
    if let Some(Value::Object(children)) = object.get_mut(*key) {
      children.values_mut().for_each(|child| strip_keys(child, keys));
    }
  }
  for key in SCHEMA_LISTS {
    if let Some(Value::Array(children)) = object.get_mut(*key) {
      children.iter_mut().for_each(|child| strip_keys(child, keys));
    }
  }
  for key in SCHEMA_SINGLES {
    if let Some(child) = object.get_mut(*key) {
      strip_keys(child, keys);
    }
  }
}

fn tagged_union(name: &str, schema: &Value) -> Result<Option<TaggedUnion>, Report> {
  let Some(root) = schema.as_object() else {
    return Ok(None);
  };
  let Some(Value::Array(one_of)) = root.get("oneOf") else {
    return Ok(None);
  };
  let Some(variants) = one_of
    .iter()
    .map(|variant| {
      variant
        .as_object()
        .filter(|variant| variant.get("type") == Some(&json!("object")))
    })
    .collect::<Option<Vec<_>>>()
  else {
    return Ok(None);
  };
  let Some((tag, values)) = tag_property(name, &variants)? else {
    return Ok(None);
  };
  if let Some((key, _)) = root.iter().find(|(key, value)| {
    !UNION_ROOT_KEYS.contains(&key.as_str()) || (key.as_str() == "type" && *value != &json!("object"))
  }) {
    return make_error!(
      "the tagged union `{name}` has the keyword `{key}` next to `oneOf`, which its variants cannot take over"
    );
  }
  let empty = Map::new();
  let shared_properties = root.get("properties").and_then(Value::as_object).unwrap_or(&empty);
  let shared_required = root
    .get("required")
    .and_then(Value::as_array)
    .map_or(&[][..], Vec::as_slice);

  let mut refs = vec![];
  let mut mapping = Map::new();
  let mut named_variants = vec![];
  for (variant, value) in izip!(variants, values) {
    let variant_name = format!("{name}{}", value.to_upper_camel_case());
    let reference = format!("{COMPONENTS_PREFIX}{variant_name}");
    refs.push(json!({ "$ref": reference }));
    mapping.insert(value.to_owned(), json!(reference));
    let variant = with_shared_fields(name, variant, shared_properties, shared_required)?;
    named_variants.push((variant_name, Value::Object(variant)));
  }

  let mut union = Map::new();
  if let Some(description) = root.get("description") {
    union.insert("description".to_owned(), description.clone());
  }
  union.insert("oneOf".to_owned(), Value::Array(refs));
  union.insert(
    "discriminator".to_owned(),
    json!({ "propertyName": tag, "mapping": mapping }),
  );
  Ok(Some(TaggedUnion {
    name: name.to_owned(),
    schema: Value::Object(union),
    variants: named_variants,
  }))
}

struct TaggedUnion {
  name: String,
  schema: Value,
  variants: Vec<(String, Value)>,
}

fn tag_property<'a>(name: &str, variants: &[&'a Map<String, Value>]) -> Result<Option<(String, Vec<&'a str>)>, Report> {
  let Some(first) = variants
    .first()
    .and_then(|variant| variant.get("properties"))
    .and_then(Value::as_object)
  else {
    return Ok(None);
  };
  let tags = first
    .keys()
    .filter(|property| {
      variants.iter().all(|variant| {
        tag_value(variant, property).is_some()
          && variant
            .get("required")
            .and_then(Value::as_array)
            .is_some_and(|required| required.contains(&json!(property)))
      })
    })
    .collect_vec();
  match tags.as_slice() {
    [] => Ok(None),
    [tag] => {
      let values = variants
        .iter()
        .filter_map(|variant| tag_value(variant, tag))
        .collect_vec();
      if values.iter().all_unique() {
        Ok(Some(((*tag).clone(), values)))
      } else {
        make_error!("the tagged union `{name}` has two variants with the same `{tag}`")
      }
    },
    _ => make_error!(
      "the union `{name}` can be told apart by each of {}; the discriminator needs exactly one tag property",
      tags.iter().map(|tag| format!("`{tag}`")).join(", ")
    ),
  }
}

fn tag_value<'a>(variant: &'a Map<String, Value>, tag: &str) -> Option<&'a str> {
  variant.get("properties")?.get(tag)?.get("const")?.as_str()
}

fn with_shared_fields(
  name: &str,
  variant: &Map<String, Value>,
  shared_properties: &Map<String, Value>,
  shared_required: &[Value],
) -> Result<Map<String, Value>, Report> {
  let mut variant = variant.clone();
  if shared_properties.is_empty() && shared_required.is_empty() {
    return Ok(variant);
  }
  if variant.get("additionalProperties") == Some(&Value::Bool(false)) {
    return make_error!("the tagged union `{name}` has fields next to a variant that allows no other fields");
  }
  let mut properties = shared_properties.clone();
  if let Some(own) = variant.get("properties").and_then(Value::as_object) {
    for (property, schema) in own {
      match properties.get(property) {
        Some(shared) if shared != schema => {
          return make_error!("the tagged union `{name}` describes the field `{property}` twice, differently");
        },
        _ => {
          properties.insert(property.clone(), schema.clone());
        },
      }
    }
  }
  let own_required = variant
    .get("required")
    .and_then(Value::as_array)
    .cloned()
    .unwrap_or_default();
  let required = shared_required
    .iter()
    .chain(&own_required)
    .filter_map(Value::as_str)
    .unique()
    .map(|property| json!(property))
    .collect_vec();
  variant.insert("properties".to_owned(), Value::Object(properties));
  variant.insert("required".to_owned(), Value::Array(required));
  Ok(variant)
}
