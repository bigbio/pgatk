//! Rust port of the Python `spectrumai` validator.
//!
//! The Python implementation predicts a singly charged b/y spectrum with
//! pyopenms, matches it against the experimental MS2 peaks of the requested
//! scan, and reports whether ions spanning the substituted residue and ions
//! flanking it support the variant call.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use mzdata::prelude::*;
use mzdata::MzMLReader;
use pgatk_core::config::load_config;
use pgatk_core::logging;
use rayon::prelude::*;
use serde_yaml::Value;

use crate::cli::SpectrumaiArgs;

/// Monoisotopic residue masses used by pyopenms' ResidueDB (Internal).
const RESIDUES: [(char, f64); 23] = [
    ('A', 71.0371141595),
    ('C', 103.0091848895),
    ('D', 115.0269441595),
    ('E', 129.0425942233),
    ('F', 147.0684142871),
    ('G', 57.0214640957),
    ('H', 137.0589122233),
    ('I', 113.0840643509),
    ('J', 113.0840643509),
    ('K', 128.0949633828),
    ('L', 113.0840643509),
    ('M', 131.0404850171),
    ('N', 114.0429281914),
    ('O', 237.1477276061),
    ('P', 97.0527642233),
    ('Q', 128.0585782552),
    ('R', 156.1011113828),
    ('S', 87.0320291595),
    ('T', 101.0476792233),
    ('U', 150.9536354595),
    ('V', 99.0684142871),
    ('W', 186.0793133190),
    ('Y', 163.0633292871),
];

const PROTON: f64 = 1.007276466621;
const H2O: f64 = 18.0105650638;
const NH3: f64 = 17.0265490957;

const ADDED_COLUMNS: [&str; 14] = [
    "peptide_length",
    "status",
    "ions_support",
    "support_ions",
    "sum.supportions.intensity",
    "flanking_ions_support",
    "flanking_ions",
    "sum.flanking.ions.intensity",
    "matched_ions",
    "sum.matchedions.intensity",
    "sum.fragmentions.intensity",
    "maxintensity",
    "average_intensity",
    "median_intensity",
];

struct Table {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

#[derive(Clone, Debug)]
struct Peak {
    mz: f64,
    intensity: f32,
}

#[derive(Clone, Debug)]
struct PredictedPeak {
    mz: f64,
    ion: String,
    kind: u8,
    pos: i64,
}

#[derive(Clone, Debug)]
struct MatchedIon {
    ion: String,
    intensity: f32,
    kind: u8,
    pos: i64,
}

#[derive(Clone, Debug)]
struct Settings {
    mzml_path: Option<String>,
    mzml_files: Option<String>,
    mztab: bool,
    ions_tolerance: f64,
    relative: bool,
}

#[derive(Clone, Debug)]
struct Metrics {
    peptide_length: usize,
    status: &'static str,
    ions_support: &'static str,
    support_ions: String,
    sum_support: Option<f64>,
    flanking_support: &'static str,
    flanking_ions: String,
    sum_flanking: Option<f32>,
    matched_ions: String,
    sum_matched: Option<f32>,
    sum_fragment: Option<f32>,
    max_intensity: Option<f32>,
    average_intensity: Option<f32>,
    median_intensity: Option<f32>,
}

impl Default for Metrics {
    fn default() -> Self {
        Self {
            peptide_length: 0,
            status: "skiped",
            ions_support: "NO",
            support_ions: String::new(),
            sum_support: None,
            flanking_support: "NO",
            flanking_ions: String::new(),
            sum_flanking: None,
            matched_ions: String::new(),
            sum_matched: None,
            sum_fragment: None,
            max_intensity: None,
            average_intensity: None,
            median_intensity: None,
        }
    }
}

fn yaml_number(value: &Value) -> Option<f64> {
    match value {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => s.trim().parse().ok(),
        _ => None,
    }
}

fn yaml_bool(value: &Value) -> Option<bool> {
    match value {
        Value::Bool(b) => Some(*b),
        Value::String(s) => match s.to_ascii_lowercase().as_str() {
            "true" | "1" | "yes" => Some(true),
            "false" | "0" | "no" => Some(false),
            _ => None,
        },
        _ => None,
    }
}

fn section_value(config: &Value, key: &str) -> Option<Value> {
    config
        .get("validate_peptides")
        .and_then(|section| section.get(key))
        .cloned()
}

fn table_delimiter(path: &Path) -> u8 {
    let name = path.to_string_lossy();
    if name.ends_with(".csv") || name.ends_with(".csv.gz") {
        b','
    } else {
        b'\t'
    }
}

fn open_read(path: &Path) -> Result<Box<dyn Read>> {
    let file = File::open(path)?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(MultiGzDecoder::new(file)))
    } else {
        Ok(Box::new(file))
    }
}

fn read_table(path: &Path) -> Result<Table> {
    let delimiter = table_delimiter(path);
    let reader = open_read(path)?;
    let mut csv = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .has_headers(false)
        .flexible(true)
        .from_reader(reader);
    let mut records = csv.records();
    let header = records
        .next()
        .transpose()?
        .map(|record| record.iter().map(str::to_string).collect::<Vec<_>>())
        .unwrap_or_default();
    let mut header = header;
    if let Some(first) = header.first_mut() {
        *first = first.trim_start_matches('\u{feff}').to_string();
    }
    let mut rows = Vec::new();
    for record in records {
        let record = record?;
        rows.push(record.iter().map(str::to_string).collect());
    }
    Ok(Table { header, rows })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ColumnKind {
    Text,
    Int,
    Float,
    Bool,
}

fn infer_column_kind(rows: &[Vec<String>], index: usize) -> ColumnKind {
    let mut all_int = true;
    let mut all_float = true;
    let mut all_bool = true;
    let mut any_value = false;
    let mut any_missing = false;
    for row in rows {
        let Some(value) = row.get(index) else {
            any_missing = true;
            all_int = false;
            all_bool = false;
            continue;
        };
        if is_pandas_na(value) {
            any_missing = true;
            all_int = false;
            all_bool = false;
            continue;
        }
        any_value = true;
        if value.trim().parse::<i64>().is_err() {
            all_int = false;
        }
        if value.trim().parse::<f64>().is_err() {
            all_float = false;
        }
        if !matches!(value.to_ascii_lowercase().as_str(), "true" | "false") {
            all_bool = false;
        }
    }
    if !any_value {
        ColumnKind::Text
    } else if all_bool {
        ColumnKind::Bool
    } else if all_int && !any_missing {
        ColumnKind::Int
    } else if all_float {
        ColumnKind::Float
    } else {
        ColumnKind::Text
    }
}

fn encode_column_value(kind: ColumnKind, value: &str) -> String {
    if is_pandas_na(value) {
        return String::new();
    }
    match kind {
        ColumnKind::Int => value
            .trim()
            .parse::<i64>()
            .map(|v| v.to_string())
            .unwrap_or_else(|_| value.to_string()),
        ColumnKind::Float => value
            .trim()
            .parse::<f64>()
            .map(float_text)
            .unwrap_or_else(|_| value.to_string()),
        ColumnKind::Bool => {
            if value.eq_ignore_ascii_case("true") {
                "True".to_string()
            } else {
                "False".to_string()
            }
        }
        ColumnKind::Text => value.to_string(),
    }
}

fn write_table(
    path: &Path,
    header: &[String],
    rows: &[Vec<String>],
    original_columns: &[bool],
    kinds: &[ColumnKind],
) -> Result<()> {
    let delimiter = table_delimiter(path);
    let out: Box<dyn Write> = if path.to_string_lossy().ends_with(".gz") {
        Box::new(GzEncoder::new(File::create(path)?, Compression::default()))
    } else {
        Box::new(File::create(path)?)
    };
    let mut writer = csv::WriterBuilder::new()
        .delimiter(delimiter)
        .quote_style(csv::QuoteStyle::Necessary)
        .from_writer(out);
    writer.write_record(header)?;
    for row in rows {
        let encoded: Vec<String> = row
            .iter()
            .enumerate()
            .map(|(index, value)| {
                if original_columns.get(index).copied().unwrap_or(false) {
                    encode_column_value(kinds[index], value)
                } else {
                    value.clone()
                }
            })
            .collect();
        writer.write_record(encoded)?;
    }
    writer.flush()?;
    Ok(())
}

/// Python `int(...)` accepts a float row value and truncates it.
fn parse_int(text: &str) -> Option<i64> {
    if let Ok(value) = text.trim().parse::<i64>() {
        return Some(value);
    }
    text.trim().parse::<f64>().ok().map(|value| value as i64)
}

fn is_pandas_na(text: &str) -> bool {
    matches!(
        text,
        "" | "#N/A"
            | "#N/A N/A"
            | "#NA"
            | "-1.#IND"
            | "-1.#QNAN"
            | "-NaN"
            | "-nan"
            | "1.#IND"
            | "1.#QNAN"
            | "<NA>"
            | "N/A"
            | "NA"
            | "NULL"
            | "NaN"
            | "None"
            | "n/a"
            | "nan"
            | "null"
    )
}

fn trailing_scan_number(native_id: &str) -> Option<i64> {
    let bytes = native_id.as_bytes();
    let mut start = bytes.len();
    while start > 0 && bytes[start - 1].is_ascii_digit() {
        start -= 1;
    }
    if start == bytes.len() {
        return None;
    }
    native_id[start..].parse().ok()
}

fn npy_pairwise_sum_f32(values: &[f32]) -> f32 {
    // NumPy's pairwise summation, including its 128-element block and
    // eight-accumulator unrolling. The output float text depends on the exact
    // float32 rounding, so this mirrors `numpy.add.reduce`.
    fn pairwise(values: &[f32]) -> f32 {
        let n = values.len();
        if n == 0 {
            return 0.0;
        }
        if n < 8 {
            let mut result = -0.0f32;
            for value in values {
                result += *value;
            }
            return result;
        }
        if n <= 128 {
            let mut r = [
                values[0], values[1], values[2], values[3], values[4], values[5], values[6],
                values[7],
            ];
            let mut i = 8usize;
            while i < n - (n % 8) {
                for j in 0..8 {
                    r[j] += values[i + j];
                }
                i += 8;
            }
            let mut result = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
            while i < n {
                result += values[i];
                i += 1;
            }
            return result;
        }
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise(&values[..n2]) + pairwise(&values[n2..])
    }
    pairwise(values)
}

fn npy_median_f32(values: &mut [f32]) -> f32 {
    if values.is_empty() {
        return f32::NAN;
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = values.len();
    if n % 2 == 1 {
        values[n / 2]
    } else {
        (values[n / 2 - 1] + values[n / 2]) / 2.0
    }
}

fn python_round2(value: f64) -> f64 {
    // Python's round() is correctly rounded; Rust's formatter uses the same
    // tie-to-even rule for `{:.2}`.
    format!("{value:.2}").parse::<f64>().unwrap_or(value)
}

fn residue_mass(letter: char) -> Option<f64> {
    RESIDUES
        .iter()
        .find_map(|(aa, mass)| (*aa == letter).then_some(*mass))
}

fn named_modification_mass(name: &str) -> Option<f64> {
    Some(match name {
        "Oxidation" => 15.994915,
        "Phospho" => 79.966331,
        "Carbamidomethyl" => 57.021464,
        "Acetyl" => 42.010565,
        "Amidated" => -0.984016,
        "Deamidated" => 0.984016,
        "Methyl" => 14.015650,
        "Dimethyl" => 28.031300,
        "Trimethyl" => 42.046950,
        "Formyl" => 27.994915,
        "Gln->pyro-Glu" => -17.026549,
        "Glu->pyro-Glu" => -18.010565,
        "Carbamyl" => 43.005814,
        "Propionyl" => 56.026215,
        "Butyryl" => 70.041865,
        "Crotonyl" => 68.026215,
        "Malonyl" => 86.000394,
        "Succinyl" => 100.016044,
        "Glutaryl" => 114.031694,
        // Isobaric labelling reagents are common in quantms output.
        "TMT6plex" | "TMT10plex" | "TMT11plex" | "TMTpro" => 229.162932,
        "TMT2plex" => 225.155833,
        "iTRAQ4plex" => 144.102063,
        "iTRAQ8plex" => 304.205360,
        // Common SILAC labels.
        "Label:13C(6)" => 6.020129,
        "Label:13C(6)15N(1)" => 7.017164,
        "Label:13C(6)15N(2)" => 8.014199,
        "Label:13C(6)15N(4)" => 10.008269,
        "Label:2H(4)" => 4.025107,
        _ => return None,
    })
}

/// Resolve a modification name, numeric shift or `UniMod:<id>` reference.
fn modification_mass(name: &str) -> Option<f64> {
    if let Some(rest) = name
        .strip_prefix("UniMod:")
        .or_else(|| name.strip_prefix("UNIMOD:"))
    {
        let id = rest.trim();
        return match id {
            "1" => Some(42.010565),    // Acetyl
            "2" => Some(-0.984016),    // Amidated
            "4" => Some(57.021464),    // Carbamidomethyl
            "7" => Some(0.984016),     // Deamidated
            "21" => Some(79.966331),   // Phospho
            "26" => Some(14.015650),   // Methyl
            "35" => Some(15.994915),   // Oxidation
            "36" => Some(28.031300),   // Dimethyl
            "37" => Some(42.046950),   // Trimethyl
            "214" => Some(144.102063), // iTRAQ4plex
            "259" => Some(8.014199),   // Label:13C(6)15N(2)
            "267" => Some(10.008269),  // Label:13C(6)15N(4)
            "730" => Some(304.205360), // iTRAQ8plex
            "737" => Some(229.162932), // TMT6plex
            _ => None,
        };
    }
    named_modification_mass(name)
}

struct ParsedPeptide {
    residues: Vec<f64>,
    n_term: f64,
    c_term: f64,
}

/// Parse the pyopenms AASequence syntax produced by the Python command.
///
/// Supports residue modifications (`M(Oxidation)`), N-terminal modifications
/// (`(Acetyl)PEPTIDEK` / `.(Acetyl)PEPTIDEK`) and C-terminal modifications
/// (`PEPTIDEK.(Amidated)`), plus nested modification names.
fn parse_peptide(sequence: &str) -> Result<ParsedPeptide> {
    let chars: Vec<char> = sequence.chars().collect();
    let mut parsed = ParsedPeptide {
        residues: Vec::new(),
        n_term: 0.0,
        c_term: 0.0,
    };
    let mut terminal_marker = false;
    let mut i = 0usize;
    while i < chars.len() {
        let ch = chars[i];
        if ch == '.' {
            if terminal_marker {
                anyhow::bail!("invalid terminal modification marker in {sequence}");
            }
            terminal_marker = true;
            i += 1;
            continue;
        }
        if ch == '(' {
            let mut depth = 1usize;
            let start = i + 1;
            let mut end = start;
            while end < chars.len() {
                match chars[end] {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    _ => {}
                }
                end += 1;
            }
            if end >= chars.len() {
                anyhow::bail!("unclosed modification in {sequence}");
            }
            let modification: String = chars[start..end].iter().collect();
            let shift = if let Some(rest) = modification.strip_prefix('+') {
                rest.parse::<f64>()
                    .with_context(|| format!("invalid modification {modification}"))?
            } else if modification.starts_with('-') {
                modification
                    .parse::<f64>()
                    .with_context(|| format!("invalid modification {modification}"))?
            } else {
                modification_mass(&modification).ok_or_else(|| {
                    anyhow::anyhow!("unknown modification {modification} in {sequence}")
                })?
            };
            if parsed.residues.is_empty() {
                parsed.n_term += shift;
            } else if terminal_marker {
                parsed.c_term += shift;
            } else if let Some(last) = parsed.residues.last_mut() {
                *last += shift;
            }
            terminal_marker = false;
            i = end + 1;
            continue;
        }
        if terminal_marker {
            anyhow::bail!("terminal modification marker without a modification in {sequence}");
        }
        let mass = residue_mass(ch)
            .ok_or_else(|| anyhow::anyhow!("unknown amino acid {ch} in peptide {sequence}"))?;
        parsed.residues.push(mass);
        i += 1;
    }
    if parsed.residues.is_empty() {
        anyhow::bail!("empty peptide");
    }
    if terminal_marker {
        anyhow::bail!("trailing terminal modification marker in {sequence}");
    }
    Ok(parsed)
}

/// Predict the same peak list as `_predict_ms2_spectrum` in Python.
fn predict_ms2(peptide: &str, size: usize) -> Result<Vec<PredictedPeak>> {
    let ParsedPeptide {
        residues,
        n_term,
        c_term,
    } = parse_peptide(peptide)?;
    let n = residues.len();
    let mut peaks: Vec<PredictedPeak> = Vec::with_capacity(2 * n + 1);
    let mut prefix = n_term;
    for (index, mass) in residues.iter().enumerate().take(n.saturating_sub(1)) {
        prefix += mass;
        peaks.push(PredictedPeak {
            mz: prefix + PROTON,
            ion: format!("b{}+", index + 1),
            kind: b'b',
            pos: (index + 1) as i64,
        });
    }
    let mut suffix = c_term;
    for (offset, mass) in residues.iter().rev().enumerate().take(n.saturating_sub(1)) {
        suffix += mass;
        peaks.push(PredictedPeak {
            mz: suffix + H2O + PROTON,
            ion: format!("y{}+", offset + 1),
            kind: b'y',
            pos: (offset + 1) as i64,
        });
    }
    let total: f64 = residues.iter().sum::<f64>() + n_term + c_term;
    let precursor = total + H2O + PROTON;
    peaks.push(PredictedPeak {
        mz: precursor - H2O,
        ion: "[M+H]-H2O+".to_string(),
        kind: 0,
        pos: 0,
    });
    peaks.push(PredictedPeak {
        mz: precursor - NH3,
        ion: "[M+H]-NH3+".to_string(),
        kind: 0,
        pos: 0,
    });
    peaks.push(PredictedPeak {
        mz: precursor,
        ion: "[M+H]+".to_string(),
        kind: 0,
        pos: 0,
    });
    peaks.sort_by(|a, b| a.mz.partial_cmp(&b.mz).unwrap_or(std::cmp::Ordering::Equal));

    // Python relabels the last three (precursor) peaks as b<size>, drops the
    // middle one, and labels the last as y<size>.
    if peaks.len() != 2 * size + 1 {
        anyhow::bail!(
            "theoretical spectrum has {} peaks, expected {}",
            peaks.len(),
            2 * size + 1
        );
    }
    peaks[2 * size - 2].ion = format!("b{size}");
    peaks[2 * size].ion = format!("y{size}");
    peaks.remove(2 * size - 1);
    for peak in &mut peaks {
        peak.ion = peak.ion.replace('+', "");
        // The terminal labels already have the right kind/position; the
        // remaining precursor labels have no b/y type.
        if peak.ion.starts_with('b') {
            peak.kind = b'b';
            peak.pos = peak.ion[1..].parse().unwrap_or(0);
        } else if peak.ion.starts_with('y') {
            peak.kind = b'y';
            peak.pos = peak.ion[1..].parse().unwrap_or(0);
        } else {
            peak.kind = 0;
            peak.pos = 0;
        }
    }
    Ok(peaks)
}

fn match_peaks(
    experimental: &[Peak],
    predicted: &[PredictedPeak],
    tolerance: f64,
    relative: bool,
) -> Result<Vec<MatchedIon>> {
    if experimental.is_empty() && !predicted.is_empty() {
        anyhow::bail!("cannot match a theoretical spectrum against an empty MS2 spectrum");
    }
    let mut matched = Vec::new();
    for peak in predicted {
        let mut best_error = f64::INFINITY;
        let mut best_intensity = 0f32;
        for exp in experimental {
            let error = (peak.mz - exp.mz).abs();
            if error < best_error {
                best_error = error;
                best_intensity = exp.intensity;
            }
        }
        let ppm = if peak.mz != 0.0 {
            python_round2(best_error / peak.mz * 1_000_000.0)
        } else {
            0.0
        };
        let keep = if relative {
            ppm < tolerance
        } else {
            best_error < tolerance
        };
        if keep {
            matched.push(MatchedIon {
                ion: peak.ion.clone(),
                intensity: best_intensity,
                kind: peak.kind,
                pos: peak.pos,
            });
        }
    }
    Ok(matched)
}

fn load_spectra(path: &Path, required: &HashSet<i64>) -> Result<HashMap<i64, Vec<Peak>>> {
    let reader =
        MzMLReader::open_path(path).with_context(|| format!("loading mzML {}", path.display()))?;
    let mut spectra = HashMap::new();
    for spectrum in reader {
        let Some(scan) = trailing_scan_number(spectrum.id()) else {
            continue;
        };
        if !required.contains(&scan) {
            continue;
        }
        let peaks: Vec<Peak> = spectrum
            .peaks()
            .iter()
            .map(|point| Peak {
                mz: point.mz,
                intensity: point.intensity,
            })
            .collect();
        // A later spectrum with the same scan number replaces the earlier one,
        // matching pyopenms' SpectrumLookup map assignment.
        spectra.insert(scan, peaks);
    }
    let mut missing: Vec<i64> = required
        .iter()
        .filter(|scan| !spectra.contains_key(scan))
        .copied()
        .collect();
    if !missing.is_empty() {
        missing.sort_unstable();
        let preview: Vec<String> = missing.iter().take(5).map(i64::to_string).collect();
        logging::warning(&format!(
            "{} requested scan(s) were not found in {} (first: {}); the mzML may use \
             unsupported compression or have stopped early",
            missing.len(),
            path.display(),
            preview.join(", ")
        ));
    }
    Ok(spectra)
}

fn resolve_mzml_path(spectra_file: &str, settings: &Settings) -> Result<PathBuf> {
    match (&settings.mzml_files, &settings.mzml_path) {
        (Some(files), None) => {
            for candidate in files.split(',') {
                if candidate.contains(spectra_file) {
                    return Ok(PathBuf::from(candidate));
                }
            }
            anyhow::bail!("mzML file for {spectra_file} was not found in --mzml_files")
        }
        (None, Some(path)) => Ok(Path::new(path).join(spectra_file)),
        (Some(_), Some(_)) => {
            anyhow::bail!("use either --mzml_path or --mzml_files, not both")
        }
        (None, None) => anyhow::bail!("either --mzml_path or --mzml_files is required"),
    }
}

fn process_row(
    row: &[String],
    columns: &HashMap<&str, usize>,
    settings: &Settings,
    spectra: Option<&HashMap<i64, Vec<Peak>>>,
    prediction_cache: &mut HashMap<(String, usize), Vec<PredictedPeak>>,
) -> Result<Metrics> {
    let get = |name: &str| -> Result<&str> {
        let index = columns
            .get(name)
            .copied()
            .with_context(|| format!("input table has no '{name}' column"))?;
        row.get(index)
            .map(String::as_str)
            .with_context(|| format!("row has no value for '{name}'"))
    };
    let sequence = get("sequence")?;
    let length = sequence.chars().count();
    let mut metrics = Metrics {
        peptide_length: length,
        ..Metrics::default()
    };

    let Some(spectra) = spectra else {
        metrics.ions_support = "mzML ERROR";
        return Ok(metrics);
    };

    let scan_text = if settings.mztab {
        get("ScanNum")?
    } else {
        get("scan_number")?
    };
    let scan =
        parse_int(scan_text).with_context(|| format!("invalid scan number {scan_text:?}"))?;
    let Some(experimental) = spectra.get(&scan) else {
        return Ok(metrics);
    };

    let mut intensities: Vec<f32> = experimental.iter().map(|peak| peak.intensity).collect();
    let sum_fragment = npy_pairwise_sum_f32(&intensities);
    let mut max_intensity = f32::NEG_INFINITY;
    for value in &intensities {
        if *value > max_intensity {
            max_intensity = *value;
        }
    }
    if intensities.is_empty() {
        max_intensity = f32::NAN;
    }
    let average_intensity = if intensities.is_empty() {
        f32::NAN
    } else {
        sum_fragment / intensities.len() as f32
    };
    let median_intensity = npy_median_f32(&mut intensities);
    metrics.sum_fragment = Some(sum_fragment);
    metrics.max_intensity = Some(max_intensity);
    metrics.average_intensity = Some(average_intensity);
    metrics.median_intensity = Some(median_intensity);

    let raw_peptide = if settings.mztab {
        get("opt_global_cv_MS:1000889_peptidoform_sequence")?
    } else {
        get("peptidoform")?
    };
    let peptide = if settings.mztab {
        raw_peptide.to_string()
    } else {
        raw_peptide
            .replace('[', "(")
            .replace(']', ")")
            .replace('-', "")
    };
    let cache_key = (peptide.clone(), length);
    if !prediction_cache.contains_key(&cache_key) {
        match predict_ms2(&peptide, length) {
            Ok(predicted) => {
                prediction_cache.insert(cache_key.clone(), predicted);
            }
            Err(err) => {
                // pyopenms parses every modification it knows; for anything we
                // cannot resolve, skip the row with a warning instead of
                // aborting a whole multi-thousand-row run.
                logging::warning(&format!(
                    "skipping peptide {peptide:?} (scan {scan}): {err:#}"
                ));
                return Ok(metrics);
            }
        }
    }
    let predicted = prediction_cache.get(&cache_key).expect("inserted above");
    let matched = match_peaks(
        experimental,
        predicted,
        settings.ions_tolerance,
        settings.relative,
    )?;
    if matched.is_empty() {
        return Ok(metrics);
    }
    metrics.matched_ions = matched
        .iter()
        .map(|ion| ion.ion.as_str())
        .collect::<Vec<_>>()
        .join(",");
    let matched_intensities: Vec<f32> = matched.iter().map(|ion| ion.intensity).collect();
    metrics.sum_matched = Some(npy_pairwise_sum_f32(&matched_intensities));

    let position_text = get("position")?;
    if position_text == "canonical" || position_text == "non-canonical" {
        return Ok(metrics);
    }
    let position =
        parse_int(position_text).with_context(|| format!("invalid position {position_text:?}"))?;
    if position == 0 || position > length as i64 {
        return Ok(metrics);
    }
    metrics.status = "checked";

    // Python starts from the Python int ``0`` and adds ``np.float32`` values.
    // pgatk pins numpy<2, where that legacy promotion yields np.float64, so
    // each float32 intensity is widened exactly and summed in float64.
    // (NumPy 2 would instead apply NEP 50 and keep float32.)
    let mut support_intensity = 0f64;
    let mut support_ions = String::new();
    let mut ions_support = "NO";
    for ion in &matched {
        let supports = (ion.kind == b'b' && ion.pos >= position)
            || (ion.kind == b'y' && ion.pos > length as i64 - position);
        if supports {
            ions_support = "YES";
            support_intensity += f64::from(ion.intensity);
            support_ions.push(',');
            support_ions.push_str(&ion.ion);
        }
    }
    metrics.ions_support = ions_support;
    metrics.support_ions = support_ions;
    metrics.sum_support = Some(support_intensity);
    if support_intensity < f64::from(median_intensity) {
        metrics.ions_support = "NO";
    }

    let n1 = length as i64;
    let n2 = position;
    let matched_names: HashSet<&str> = matched.iter().map(|ion| ion.ion.as_str()).collect();
    let flanking_names: Vec<String> = if n2 == 1 {
        ["b1", &format!("y{}", n1 - 1)]
            .into_iter()
            .filter(|name| matched_names.contains(*name))
            .map(str::to_string)
            .collect()
    } else if n2 == n1 {
        ["y1", &format!("b{}", n1 - 1)]
            .into_iter()
            .filter(|name| matched_names.contains(*name))
            .map(str::to_string)
            .collect()
    } else {
        let left = [format!("b{}", n2 - 1), format!("y{}", n1 - n2 + 1)];
        let right = [format!("b{}", n2), format!("y{}", n1 - n2)];
        let left_matched: Vec<String> = left
            .into_iter()
            .filter(|name| matched_names.contains(name.as_str()))
            .collect();
        let right_matched: Vec<String> = right
            .into_iter()
            .filter(|name| matched_names.contains(name.as_str()))
            .collect();
        let mut flanking = left_matched.clone();
        flanking.extend(right_matched.iter().cloned());
        if left_matched.is_empty() || right_matched.is_empty() {
            metrics.flanking_support = "NO";
        } else {
            metrics.flanking_support = "YES";
        }
        flanking
    };
    if (n2 == 1 || n2 == n1) && !flanking_names.is_empty() {
        metrics.flanking_support = "YES";
    }
    let mut flanking_names = flanking_names;
    flanking_names.sort();
    metrics.flanking_ions = flanking_names.join(",");

    if !flanking_names.is_empty() {
        let mut flanking_intensities = Vec::new();
        for ion in &matched {
            if flanking_names
                .iter()
                .any(|name| ion.ion.contains(name.as_str()))
            {
                flanking_intensities.push(ion.intensity);
            }
        }
        let sum = npy_pairwise_sum_f32(&flanking_intensities);
        metrics.sum_flanking = Some(sum);
        if sum < median_intensity {
            metrics.flanking_support = "NO";
        }
    }

    // Fragmentation is poor at the C-terminal side of proline, so the Python
    // command falls back to the mutation-ion support result.
    let mutation_residue = sequence.chars().nth(position as usize - 1);
    if mutation_residue == Some('P') {
        metrics.flanking_support = metrics.ions_support;
    }

    Ok(metrics)
}

fn process_group(
    group: &str,
    row_indices: &[usize],
    table: &Table,
    columns: &HashMap<&str, usize>,
    output_columns: &HashMap<&str, usize>,
    output_header: &[String],
    settings: &Settings,
) -> Result<Vec<Vec<String>>> {
    let spectra_file = if settings.mztab {
        group.to_string()
    } else {
        format!("{group}.mzML")
    };
    let path = resolve_mzml_path(&spectra_file, settings)?;

    let mut required = HashSet::new();
    for &index in row_indices {
        let row = &table.rows[index];
        let column = if settings.mztab {
            "ScanNum"
        } else {
            "scan_number"
        };
        if let Some(&scan_column) = columns.get(column) {
            if let Some(value) = row.get(scan_column) {
                if let Some(scan) = parse_int(value) {
                    required.insert(scan);
                }
            }
        }
    }

    let spectra = match load_spectra(&path, &required) {
        Ok(spectra) => Some(spectra),
        Err(error) => {
            pgatk_core::logging::error(&format!("{} has ERROR! {error}", path.display()));
            None
        }
    };

    let mut prediction_cache = HashMap::new();
    let mut out = Vec::with_capacity(row_indices.len());
    for &index in row_indices {
        let metrics = process_row(
            &table.rows[index],
            columns,
            settings,
            spectra.as_ref(),
            &mut prediction_cache,
        )?;
        let mut output = table.rows[index].clone();
        output.resize(output_header.len(), String::new());
        output.truncate(output_header.len());
        fill_metrics(&mut output, output_columns, &metrics);
        out.push(output);
    }
    Ok(out)
}

/// CPython's shortest round-tripping `repr(float)`.
///
/// Rust's Grisu/Ryu formatter picks the other decimal when two shortest
/// candidates are equidistant (e.g. 557255.09814453125 -> .5313 instead of
/// Python's tie-to-even .5312), so choose the shortest correctly rounded
/// decimal explicitly.
fn float_text(value: f64) -> String {
    if value.is_nan() {
        return String::new();
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0.0".to_string()
        } else {
            "0.0".to_string()
        };
    }
    if !value.is_finite() {
        return value.to_string();
    }
    let exponent: i32 = format!("{:e}", value.abs())
        .split_once('e')
        .and_then(|(_, exp)| exp.parse().ok())
        .unwrap_or(0);
    if !(-4..=15).contains(&exponent) {
        for significant in 1..=17i32 {
            let candidate = format!("{:.*e}", significant as usize - 1, value);
            if candidate
                .parse::<f64>()
                .map(|parsed| parsed.to_bits() == value.to_bits())
                .unwrap_or(false)
            {
                let (mantissa, exp) = candidate.split_once('e').unwrap_or((&candidate, "0"));
                let exp: i32 = exp.parse().unwrap_or(0);
                let sign = if exp < 0 { '-' } else { '+' };
                return format!("{mantissa}e{sign}{:02}", exp.abs());
            }
        }
    }
    for significant in 1..=17i32 {
        let decimals = (significant - 1 - exponent).max(0) as usize;
        let candidate = format!("{value:.decimals$}");
        if candidate
            .parse::<f64>()
            .map(|parsed| parsed.to_bits() == value.to_bits())
            .unwrap_or(false)
        {
            return if candidate.contains('.') {
                candidate
            } else {
                format!("{candidate}.0")
            };
        }
    }
    let mut fallback = value.to_string();
    if !fallback.contains('.') {
        fallback.push_str(".0");
    }
    fallback
}

fn float_column(value: Option<f32>) -> String {
    value
        .map(|value| float_text(value as f64))
        .unwrap_or_else(|| "0.0".to_string())
}

fn float_column_f64(value: Option<f64>) -> String {
    value.map(float_text).unwrap_or_else(|| "0.0".to_string())
}

fn fill_metrics(row: &mut [String], columns: &HashMap<&str, usize>, metrics: &Metrics) {
    let mut set = |name: &str, value: String| {
        if let Some(&index) = columns.get(name) {
            if index < row.len() {
                row[index] = value;
            }
        }
    };
    set("peptide_length", metrics.peptide_length.to_string());
    set("status", metrics.status.to_string());
    set("ions_support", metrics.ions_support.to_string());
    set("support_ions", metrics.support_ions.clone());
    set(
        "sum.supportions.intensity",
        float_column_f64(metrics.sum_support),
    );
    set(
        "flanking_ions_support",
        metrics.flanking_support.to_string(),
    );
    set("flanking_ions", metrics.flanking_ions.clone());
    set(
        "sum.flanking.ions.intensity",
        float_column(metrics.sum_flanking),
    );
    set("matched_ions", metrics.matched_ions.clone());
    set(
        "sum.matchedions.intensity",
        float_column(metrics.sum_matched),
    );
    set(
        "sum.fragmentions.intensity",
        float_column(metrics.sum_fragment),
    );
    set("maxintensity", float_column(metrics.max_intensity));
    set("average_intensity", float_column(metrics.average_intensity));
    set("median_intensity", float_column(metrics.median_intensity));
}

pub fn run(args: SpectrumaiArgs) -> Result<()> {
    let yaml = load_config("ensembl_config", args.config_file.as_deref().map(Path::new))?;
    let config_tolerance = section_value(&yaml, "ions_tolerance")
        .as_ref()
        .and_then(yaml_number)
        .unwrap_or(0.02);
    let tolerance = match &args.ions_tolerance {
        Some(value) => yaml_number(&Value::String(value.clone())).unwrap_or(0.02),
        None => config_tolerance,
    };
    let processes = match &args.number_of_processes {
        Some(value) => parse_int(value).unwrap_or(40).max(1) as usize,
        None => section_value(&yaml, "number_of_processes")
            .as_ref()
            .and_then(yaml_number)
            .map(|value| value as usize)
            .unwrap_or(40)
            .max(1),
    };
    let relative = args.relative
        || section_value(&yaml, "relative")
            .as_ref()
            .and_then(yaml_bool)
            .unwrap_or(false);
    let mztab = args.mztab
        || section_value(&yaml, "mztab")
            .as_ref()
            .and_then(yaml_bool)
            .unwrap_or(false);
    let settings = Settings {
        mzml_path: args.mzml_path,
        mzml_files: args.mzml_files,
        mztab,
        ions_tolerance: tolerance,
        relative,
    };

    let table = read_table(Path::new(&args.infile_name))?;
    let group_column = if settings.mztab {
        "SpecFile"
    } else {
        "reference_file_name"
    };
    let mut columns = HashMap::new();
    for (index, name) in table.header.iter().enumerate() {
        columns.entry(name.as_str()).or_insert(index);
    }
    let group_index = *columns
        .get(group_column)
        .with_context(|| format!("input table has no '{group_column}' column"))?;

    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (index, row) in table.rows.iter().enumerate() {
        let Some(key) = row.get(group_index) else {
            continue;
        };
        if is_pandas_na(key) {
            continue;
        }
        groups.entry(key.clone()).or_default().push(index);
    }

    let mut output_header = table.header.clone();
    let mut output_columns = columns.clone();
    for name in ADDED_COLUMNS {
        if !output_columns.contains_key(name) {
            output_columns.insert(name, output_header.len());
            output_header.push(name.to_string());
        }
    }

    let mut groups_vec: Vec<(String, Vec<usize>)> = groups.into_iter().collect();
    match infer_column_kind(&table.rows, group_index) {
        ColumnKind::Int => groups_vec.sort_by_key(|(key, _)| key.parse::<i64>().unwrap_or(0)),
        ColumnKind::Float => groups_vec.sort_by(|a, b| {
            a.0.parse::<f64>()
                .unwrap_or(0.0)
                .partial_cmp(&b.0.parse::<f64>().unwrap_or(0.0))
                .unwrap_or(std::cmp::Ordering::Equal)
        }),
        _ => {}
    }
    let process = |(group, indices): &(String, Vec<usize>)| {
        process_group(
            group,
            indices,
            &table,
            &columns,
            &output_columns,
            &output_header,
            &settings,
        )
    };
    let results: Vec<Vec<Vec<String>>> = if processes > 1 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(processes)
            .build()?
            .install(|| {
                groups_vec
                    .par_iter()
                    .map(process)
                    .collect::<Result<Vec<_>>>()
            })?
    } else {
        groups_vec.iter().map(process).collect::<Result<Vec<_>>>()?
    };

    let output_rows: Vec<Vec<String>> = results.into_iter().flatten().collect();
    let original_count = table.header.len();
    let original_columns: Vec<bool> = (0..output_header.len())
        .map(|index| index < original_count)
        .collect();
    let kinds: Vec<ColumnKind> = (0..output_header.len())
        .map(|index| {
            if index < original_count {
                infer_column_kind(&table.rows, index)
            } else {
                ColumnKind::Text
            }
        })
        .collect();
    write_table(
        Path::new(&args.outfile_name),
        &output_header,
        &output_rows,
        &original_columns,
        &kinds,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn predicted_spectrum_matches_pyopenms() {
        let peaks = predict_ms2("PEPTIDEK", 8).unwrap();
        let got: Vec<(f64, &str)> = peaks
            .iter()
            .map(|peak| (peak.mz, peak.ion.as_str()))
            .collect();
        let expected = [
            (98.06004069007099, "b1"),
            (147.112804913371, "y1"),
            (227.102634913371, "b2"),
            (276.15539913667106, "y2"),
            (324.155399136671, "b3"),
            (391.18234329617104, "y3"),
            (425.203078359971, "b4"),
            (504.26640764707105, "y4"),
            (538.287142710871, "b5"),
            (605.314086870371, "y5"),
            (653.3140868703709, "b6"),
            (702.366851093671, "y6"),
            (782.3566810936709, "b7"),
            (831.409445316971, "y7"),
            (910.451644476471, "b8"),
            (928.4622095402708, "y8"),
        ];
        assert_eq!(got.len(), expected.len());
        for ((mz, ion), (expected_mz, expected_ion)) in got.iter().zip(expected.iter()) {
            assert_eq!(*ion, *expected_ion);
            assert!((mz - expected_mz).abs() < 1e-8, "{mz} != {expected_mz}");
        }
    }

    #[test]
    fn predicted_spectrum_with_named_modification() {
        let peaks = predict_ms2("M(Oxidation)K", 2).unwrap();
        let got: Vec<(f64, &str)> = peaks
            .iter()
            .map(|peak| (peak.mz, peak.ion.as_str()))
            .collect();
        let expected = [
            (147.11280491, "y1"),
            (148.04267648, "b1"),
            (276.13763987, "b2"),
            (294.14820493, "y2"),
        ];
        assert_eq!(got.len(), expected.len());
        for ((mz, ion), (expected_mz, expected_ion)) in got.iter().zip(expected.iter()) {
            assert_eq!(*ion, *expected_ion);
            assert!((mz - expected_mz).abs() < 1e-7, "{mz} != {expected_mz}");
        }
    }

    #[test]
    #[allow(clippy::excessive_precision)]
    fn float_text_matches_python_repr() {
        assert_eq!(float_text(557255.09814453125), "557255.0981445312");
        assert_eq!(float_text(837668.26611328125), "837668.2661132812");
        assert_eq!(float_text(20_846_124.0), "20846124.0");
        assert_eq!(float_text(1e-5), "1e-05");
        assert_eq!(float_text(1.2e-5), "1.2e-05");
        assert_eq!(float_text(1e16), "1e+16");
        assert_eq!(float_text(1.2e16), "1.2e+16");
        assert_eq!(float_text(1e15), "1000000000000000.0");
    }

    #[test]
    fn pairwise_sum_matches_numpy() {
        let values: Vec<f32> = (0..1000).map(|i| ((i * 37) % 997) as f32 * 13.25).collect();
        let sum = npy_pairwise_sum_f32(&values);
        assert_eq!(sum, 6_580_175.0);
    }

    fn peak_mz(peaks: &[PredictedPeak], ion: &str) -> f64 {
        peaks
            .iter()
            .find(|peak| peak.ion == ion)
            .unwrap_or_else(|| panic!("missing {ion}"))
            .mz
    }

    #[test]
    fn terminal_and_unimod_modifications_are_accepted() {
        let plain = predict_ms2("PEPTIDEK", 8).unwrap();
        let n_term = predict_ms2("(Acetyl)PEPTIDEK", 8).unwrap();
        let n_term_dot = predict_ms2(".(Acetyl)PEPTIDEK", 8).unwrap();
        let c_term = predict_ms2("PEPTIDEK.(Amidated)", 8).unwrap();
        let tmt = predict_ms2("PEPTIDEK(TMT6plex)", 8).unwrap();
        let unimod = predict_ms2("PEPTIDEK(UniMod:737)", 8).unwrap();
        assert!((peak_mz(&n_term, "b1") - peak_mz(&plain, "b1") - 42.010565).abs() < 1e-9);
        assert!((peak_mz(&n_term, "y1") - peak_mz(&plain, "y1")).abs() < 1e-9);
        assert!((peak_mz(&n_term_dot, "b1") - peak_mz(&n_term, "b1")).abs() < 1e-9);
        assert!((peak_mz(&c_term, "y1") - peak_mz(&plain, "y1") + 0.984016).abs() < 1e-9);
        assert!((peak_mz(&c_term, "b1") - peak_mz(&plain, "b1")).abs() < 1e-9);
        assert!((peak_mz(&tmt, "y1") - peak_mz(&plain, "y1") - 229.162932).abs() < 1e-9);
        assert!((peak_mz(&unimod, "y1") - peak_mz(&tmt, "y1")).abs() < 1e-9);
    }

    #[test]
    fn nested_modification_names_are_parsed() {
        assert!(predict_ms2("M(Oxidation)K", 2).is_ok());
        assert!(predict_ms2("M(Foo(Bar))K", 2).is_err());
        assert!(parse_peptide("PEPTIDEK").is_ok());
    }
}
