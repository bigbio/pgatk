use std::collections::HashMap;
use std::path::Path;

use pgatk_core::config::{self, as_bool, as_f64, as_i64, as_string, comma_list, Params};
use pgatk_core::error::Result;
use pgatk_core::translate::{reverse_complement, translate};
use serde_yaml::Value;

pub const ROOT: &str = "ensembl_translation";

pub fn load_params(config_file: Option<&str>, pipeline: HashMap<String, Value>) -> Result<Params> {
    let yaml = config::load_config("ensembl_config", config_file.map(Path::new))?;
    Ok(Params::new(ROOT, yaml, pipeline))
}

pub struct EnsemblParams {
    pub params: Params,
}

impl EnsemblParams {
    pub fn new(config_file: Option<&str>, pipeline: HashMap<String, Value>) -> Result<Self> {
        Ok(Self {
            params: load_params(config_file, pipeline)?,
        })
    }

    pub fn output(&self) -> String {
        as_string(
            &self
                .params
                .get_value("proteindb_output_file", Value::from("peptide-database.fa")),
        )
        .unwrap_or_else(|| "peptide-database.fa".to_string())
    }

    pub fn translation_table(&self) -> u8 {
        as_i64(&self.params.get_value("translation_table", Value::from(1)))
            .unwrap_or(1)
            .clamp(0, 255) as u8
    }

    pub fn mito_translation_table(&self) -> u8 {
        as_i64(&self.prop("mito_translation_table", Value::from(2)))
            .unwrap_or(2)
            .clamp(0, 255) as u8
    }

    pub fn prop(&self, key: &str, default: Value) -> Value {
        self.params.get_section_value(ROOT, key, default)
    }

    pub fn prop_string(&self, key: &str, default: &str) -> String {
        as_string(&self.prop(key, Value::from(default))).unwrap_or_else(|| default.to_string())
    }

    pub fn prop_bool(&self, key: &str, default: bool) -> bool {
        as_bool(&self.prop(key, Value::from(default))).unwrap_or(default)
    }

    pub fn prop_i64(&self, key: &str, default: i64) -> i64 {
        as_i64(&self.prop(key, Value::from(default))).unwrap_or(default)
    }

    pub fn prop_f64(&self, key: &str, default: f64) -> f64 {
        as_f64(&self.prop(key, Value::from(default))).unwrap_or(default)
    }

    pub fn prop_list(&self, key: &str, default: &str) -> Vec<String> {
        comma_list(&self.prop(key, Value::from(default)))
    }
}

/// `get_orfs_dna`: forward frames plus optional reverse-complement frames.
pub fn get_orfs_dna(
    ref_seq: &[u8],
    translation_table: u8,
    num_orfs: usize,
    num_orfs_complement: usize,
    to_stop: bool,
) -> Result<Vec<String>> {
    let mut orfs = Vec::with_capacity(num_orfs + num_orfs_complement);
    for n in 0..num_orfs {
        let start = n.min(ref_seq.len());
        orfs.push(translate(&ref_seq[start..], translation_table, to_stop)?);
    }
    let rev = reverse_complement(ref_seq);
    for n in 0..num_orfs_complement {
        let start = n.min(rev.len());
        orfs.push(translate(&rev[start..], translation_table, to_stop)?);
    }
    Ok(orfs)
}

/// Python `str.replace(' ', sep)`.
pub fn replace_spaces(text: &str, sep: &str) -> String {
    text.replace(' ', sep)
}

/// Python `text[text.find(' ') + 1:]` (full string when no space).
pub fn after_first_space(text: &str) -> &str {
    match text.find(' ') {
        Some(i) => &text[i + 1..],
        None => text,
    }
}
