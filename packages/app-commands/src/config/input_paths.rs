use crate::config::properties::{DEFS_PREFIX, PATH_ROLE_KEY, PathRole, def_pointer, setting_properties};
use crate::config::source::escape_pointer;
use eyre::Report;
use serde_json::{Map, Value};
use std::collections::BTreeSet;
use treetime_utils::make_report;

pub fn input_paths(schema: &Value, settings: &Map<String, Value>) -> Result<Vec<InputPath>, Report> {
  let mut settings = settings.clone();
  let mut paths = vec![];
  visit_input_paths(schema, &mut settings, |place, path| {
    paths.push(InputPath {
      place: place.clone(),
      path: path.clone(),
    });
    Ok(())
  })?;
  Ok(paths)
}

pub fn visit_input_paths(
  schema: &Value,
  settings: &mut Map<String, Value>,
  mut visit: impl FnMut(&PathPlace, &mut String) -> Result<(), Report>,
) -> Result<(), Report> {
  for property in setting_properties(schema)? {
    if property.path_role.is_none() {
      continue;
    }
    let Some(value) = settings.get_mut(&property.key) else {
      continue;
    };
    let node = schema
      .pointer(&property.schema_pointer)
      .ok_or_else(|| make_report!("schema has no property at `{}`", property.schema_pointer))?;
    let place = PathPlace {
      setting: property.key.clone(),
      pointer: format!("/{}", property.key),
      role: PathRole::Input,
    };
    walk(schema, node, value, &place, &mut visit)?;
  }
  Ok(())
}

pub fn nested_path_role(schema: &Value, property: &Value) -> Result<Option<PathRole>, Report> {
  let mut roles = BTreeSet::new();
  collect_roles(schema, property, &mut BTreeSet::new(), &mut roles)?;
  match roles.into_iter().collect::<Vec<_>>().as_slice() {
    [] => Ok(None),
    [role] => Ok(Some(*role)),
    roles => Err(make_report!(
      "a setting holds paths of the roles {roles:?}, which the readers of input paths do not tell apart"
    )),
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InputPath {
  pub place: PathPlace,
  pub path: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathPlace {
  pub setting: String,
  pub pointer: String,
  pub role: PathRole,
}

impl PathPlace {
  fn child(&self, segment: &str, role: PathRole) -> Self {
    Self {
      setting: self.setting.clone(),
      pointer: format!("{}/{}", self.pointer, escape_pointer(segment)),
      role,
    }
  }
}

fn walk(
  schema: &Value,
  node: &Value,
  value: &mut Value,
  place: &PathPlace,
  visit: &mut impl FnMut(&PathPlace, &mut String) -> Result<(), Report>,
) -> Result<(), Report> {
  let node = deref(schema, node)?;
  if let Some(role) = own_role(node)? {
    let place = PathPlace { role, ..place.clone() };
    return match value {
      Value::String(path) => visit(&place, path),
      Value::Array(items) => items.iter_mut().enumerate().try_for_each(|(index, item)| match item {
        Value::String(path) => visit(&place.child(&index.to_string(), role), path),
        _ => Ok(()),
      }),
      _ => Ok(()),
    };
  }
  for branch in alternatives(node) {
    let branch = deref(schema, branch)?;
    if accepts(branch, value) {
      return walk(schema, branch, value, place, visit);
    }
  }
  match value {
    Value::Array(items) => {
      if let Some(item_node) = node.get("items") {
        for (index, item) in items.iter_mut().enumerate() {
          walk(
            schema,
            item_node,
            item,
            &place.child(&index.to_string(), place.role),
            visit,
          )?;
        }
      }
    },
    Value::Object(fields) => {
      if let Some(properties) = node.get("properties").and_then(Value::as_object) {
        for (key, field) in fields.iter_mut() {
          if let Some(field_node) = properties.get(key) {
            walk(schema, field_node, field, &place.child(key, place.role), visit)?;
          }
        }
      }
    },
    _ => {},
  }
  Ok(())
}

fn collect_roles(
  schema: &Value,
  node: &Value,
  visited: &mut BTreeSet<String>,
  roles: &mut BTreeSet<PathRole>,
) -> Result<(), Report> {
  if let Some(reference) = reference_name(node) {
    if !visited.insert(reference.to_owned()) {
      return Ok(());
    }
  }
  let node = deref(schema, node)?;
  if let Some(role) = own_role(node)? {
    roles.insert(role);
  }
  let children = alternatives(node).chain(node.get("items")).chain(
    node
      .get("properties")
      .and_then(Value::as_object)
      .into_iter()
      .flat_map(Map::values),
  );
  for child in children {
    collect_roles(schema, child, visited, roles)?;
  }
  Ok(())
}

fn own_role(node: &Value) -> Result<Option<PathRole>, Report> {
  node
    .get(PATH_ROLE_KEY)
    .and_then(Value::as_str)
    .map(|role| {
      role
        .parse()
        .map_err(|err| make_report!("unknown `{PATH_ROLE_KEY}` value `{role}`: {err}"))
    })
    .transpose()
}

fn alternatives(node: &Value) -> impl Iterator<Item = &Value> {
  ["anyOf", "oneOf", "allOf"]
    .into_iter()
    .filter_map(|key| node.get(key).and_then(Value::as_array))
    .flatten()
}

fn accepts(node: &Value, value: &Value) -> bool {
  let kind = match value {
    Value::Null => "null",
    Value::Bool(_) => "boolean",
    Value::Number(_) => "number",
    Value::String(_) => "string",
    Value::Array(_) => "array",
    Value::Object(_) => "object",
  };
  match node.get("type") {
    Some(Value::String(single)) => single == kind || (kind == "number" && single == "integer"),
    Some(Value::Array(types)) => types
      .iter()
      .filter_map(Value::as_str)
      .any(|single| single == kind || (kind == "number" && single == "integer")),
    _ => match kind {
      "object" => node.get("properties").is_some(),
      "array" => node.get("items").is_some(),
      _ => false,
    },
  }
}

fn reference_name(node: &Value) -> Option<&str> {
  node
    .get("$ref")
    .and_then(Value::as_str)
    .and_then(|reference| reference.strip_prefix(DEFS_PREFIX))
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
