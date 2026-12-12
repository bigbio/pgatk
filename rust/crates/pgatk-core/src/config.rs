//! Configuration loading with the same precedence as the Python
//! `ParameterConfiguration` helper:
//!
//! 1. explicit pipeline argument (CLI),
//! 2. bundled/user YAML under the command's root key,
//! 3. hard-coded default.

use std::collections::HashMap;
use std::path::Path;

use serde_yaml::Value;

use crate::error::{PgatkError, Result};

const ENSEMBL_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/ensembl_config.yaml"
));
const ENSEMBL_DOWNLOADER_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/ensembl_downloader_config.yaml"
));
const COSMIC_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/cosmic_config.yaml"
));
const CBIOPORTAL_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/cbioportal_config.yaml"
));
const PROTEIN_DECOY_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/protein_decoy.yaml"
));
const CLINVAR_CONFIG: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../config/clinvar_config.yaml"
));

/// `load_config` from `pgatk.config.registry`.
pub fn load_config(key: &str, user_config_file: Option<&Path>) -> Result<Value> {
    if let Some(path) = user_config_file {
        let text = std::fs::read_to_string(path)?;
        return parse_yaml(&text);
    }
    let text = match key {
        "ensembl_downloader" => ENSEMBL_DOWNLOADER_CONFIG,
        "ensembl_config" => ENSEMBL_CONFIG,
        "cosmic" => COSMIC_CONFIG,
        "cbioportal" => CBIOPORTAL_CONFIG,
        "protein_decoy" => PROTEIN_DECOY_CONFIG,
        "clinvar" => CLINVAR_CONFIG,
        _ => return Ok(Value::Mapping(Default::default())),
    };
    parse_yaml(text)
}

pub fn parse_yaml(text: &str) -> Result<Value> {
    serde_yaml::from_str(text).map_err(|e| PgatkError::Message(format!("invalid YAML: {e}")))
}

/// A parsed configuration plus CLI overrides.
#[derive(Clone, Debug)]
pub struct Params {
    root: String,
    yaml: Value,
    pipeline: HashMap<String, Value>,
}

impl Params {
    pub fn new(root: impl Into<String>, yaml: Value, pipeline: HashMap<String, Value>) -> Self {
        Self {
            root: root.into(),
            yaml,
            pipeline,
        }
    }

    pub fn yaml(&self) -> &Value {
        &self.yaml
    }

    pub fn pipeline(&self) -> &HashMap<String, Value> {
        &self.pipeline
    }

    pub fn set_pipeline(&mut self, key: impl Into<String>, value: Value) {
        self.pipeline.insert(key.into(), value);
    }

    /// Flat lookup: pipeline -> yaml[root][key] -> default.
    pub fn get_value(&self, key: &str, default: Value) -> Value {
        if let Some(v) = self.pipeline.get(key) {
            return v.clone();
        }
        lookup(&self.yaml, &[&self.root, key])
            .cloned()
            .unwrap_or(default)
    }

    /// Nested lookup under yaml[root][section][key], used by Ensembl and
    /// CancerGenomes services.
    pub fn get_section_value(&self, section: &str, key: &str, default: Value) -> Value {
        if let Some(v) = self.pipeline.get(key) {
            return v.clone();
        }
        lookup(&self.yaml, &[&self.root, section, key])
            .cloned()
            .unwrap_or(default)
    }

    /// Lookup under an arbitrary path (e.g. `["proteindb", "filter_info"]`).
    pub fn get_path_value(&self, path: &[&str], key: &str, default: Value) -> Value {
        if let Some(v) = self.pipeline.get(key) {
            return v.clone();
        }
        let mut keys: Vec<&str> = path.to_vec();
        keys.push(key);
        lookup(&self.yaml, &keys).cloned().unwrap_or(default)
    }
}

pub fn lookup<'a>(value: &'a Value, path: &[&str]) -> Option<&'a Value> {
    let mut current = value;
    for key in path {
        current = current.get(*key)?;
    }
    Some(current)
}

pub fn as_string(value: &Value) -> Option<String> {
    match value {
        Value::String(s) => Some(s.clone()),
        Value::Number(n) => Some(n.to_string()),
        Value::Bool(b) => Some(if *b { "True".into() } else { "False".into() }),
        Value::Null => None,
        _ => None,
    }
}

pub fn as_bool(value: &Value) -> Option<bool> {
    match value {
        Value::Bool(b) => Some(*b),
        Value::String(s) => match s.to_ascii_lowercase().as_str() {
            "true" | "yes" | "on" | "1" => Some(true),
            "false" | "no" | "off" | "0" | "" => Some(false),
            _ => None,
        },
        Value::Number(n) => n.as_i64().map(|v| v != 0),
        _ => None,
    }
}

pub fn as_i64(value: &Value) -> Option<i64> {
    match value {
        Value::Number(n) => n.as_i64(),
        Value::String(s) => s.trim().parse().ok(),
        Value::Bool(b) => Some(if *b { 1 } else { 0 }),
        _ => None,
    }
}

pub fn as_f64(value: &Value) -> Option<f64> {
    match value {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => s.trim().parse().ok(),
        Value::Bool(b) => Some(if *b { 1.0 } else { 0.0 }),
        _ => None,
    }
}

/// Python's `str.split(",")` followed by `strip()` on every element.
pub fn comma_list(value: &Value) -> Vec<String> {
    let raw = as_string(value).unwrap_or_default();
    raw.split(',').map(|s| s.trim().to_string()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn precedence_matches_python() {
        let yaml = parse_yaml("root:\n  a: 1\n  b: False\n").unwrap();
        let mut pipeline = HashMap::new();
        pipeline.insert("a".to_string(), Value::from(2));
        let p = Params::new("root", yaml, pipeline);
        assert_eq!(as_i64(&p.get_value("a", Value::from(0))), Some(2));
        assert_eq!(as_i64(&p.get_value("b", Value::from(1))), Some(0));
        assert_eq!(as_i64(&p.get_value("c", Value::from(9))), Some(9));
        assert_eq!(as_bool(&p.get_value("b", Value::from(true))), Some(false));
    }

    #[test]
    fn loads_bundled_configs() {
        for key in [
            "ensembl_downloader",
            "ensembl_config",
            "cosmic",
            "cbioportal",
            "protein_decoy",
            "clinvar",
        ] {
            let v = load_config(key, None).unwrap();
            assert!(v.is_mapping(), "{key}");
        }
    }
}
