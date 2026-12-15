//! Python bindings for the Rust pgatk core.
//!
//! `run_command(argv)` reuses the same parser/dispatch as the `pgatk` binary.
//! Only commands that return normally are allowed through the bindings; the
//! network downloaders are intentionally excluded because they may call
//! `std::process::exit` on usage errors.

use std::path::Path;

use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use serde_json::json;

use pgatk_core::proteomics::cleave as core_cleave;
use pgatk_core::translate::translate as core_translate;
use pgatk_graph::{
    CarrierRow, GraphBuilder as CoreGraphBuilder, GraphMetadata, GraphReader, OriginDraft,
    ProteinRow, SampleRow, SiteRow,
};

const ALLOWED_COMMANDS: &[&str] = &[
    "vcf-to-proteindb",
    "clinvar-to-proteindb",
    "cbioportal-to-proteindb",
    "cosmic-to-proteindb",
    "dnaseq-to-proteindb",
    "threeframe-translation",
    "ensembl-check",
    "generate-decoy",
    "digest-mutant-protein",
    "map-peptide2genome",
    "blast_get_position",
    "export-fasta",
    "spectrumai",
];

fn map_anyhow(err: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{err:#}"))
}

/// Run a pgatk command line through the Rust implementation.
#[pyfunction]
fn run_command(argv: Vec<String>, py: Python<'_>) -> PyResult<usize> {
    let Some(command) = argv.first() else {
        return Err(PyValueError::new_err("argv must not be empty"));
    };
    if !ALLOWED_COMMANDS.contains(&command.as_str()) {
        return Err(PyValueError::new_err(format!(
            "command '{command}' is not available through the bindings (network downloaders stay in Python)"
        )));
    }
    match py.detach(|| pgatk::run_argv(argv)) {
        Ok(()) => Ok(0),
        Err(pgatk::RunError::Clap(err)) if !err.use_stderr() => {
            let _ = err.print();
            Ok(0)
        }
        Err(pgatk::RunError::Clap(err)) => Err(PyValueError::new_err(err.to_string())),
        Err(pgatk::RunError::Command(err)) => Err(map_anyhow(err)),
    }
}

#[pyfunction]
#[pyo3(signature = (graph, output, max_alterations=1))]
fn export_fasta(
    graph: &str,
    output: &str,
    max_alterations: usize,
    py: Python<'_>,
) -> PyResult<usize> {
    py.detach(|| {
        let reader = GraphReader::open(Path::new(graph)).map_err(map_anyhow)?;
        reader
            .export_fasta_with_combinations(Path::new(output), max_alterations)
            .map_err(map_anyhow)
    })
}

#[pyfunction]
#[pyo3(signature = (graph, max_alterations=1))]
fn graph_info(graph: &str, max_alterations: usize, py: Python<'_>) -> PyResult<Py<PyDict>> {
    let (proteins, alterations, origins, samples, carriers, combinations, protein_ids) = py
        .detach(|| {
            let reader = GraphReader::open(Path::new(graph)).map_err(map_anyhow)?;
            let combinations = if max_alterations >= 2 {
                reader
                    .enumerate_combinations(max_alterations)
                    .map(|c| c.len())
                    .map_err(map_anyhow)?
            } else {
                0
            };
            Ok::<_, PyErr>((
                reader.proteins.len(),
                reader.alterations.len(),
                reader.origins.len(),
                reader.samples.len(),
                reader.carriers.len(),
                combinations,
                reader.proteins.keys().cloned().collect::<Vec<_>>(),
            ))
        })?;
    let dict = PyDict::new(py);
    dict.set_item("proteins", proteins)?;
    dict.set_item("alterations", alterations)?;
    dict.set_item("origins", origins)?;
    dict.set_item("samples", samples)?;
    dict.set_item("carriers", carriers)?;
    dict.set_item("combinations", combinations)?;
    dict.set_item("protein_ids", protein_ids)?;
    Ok(dict.unbind())
}

#[pyfunction]
#[pyo3(signature = (sequence, table=1, to_stop=false))]
fn translate(sequence: &str, table: u8, to_stop: bool) -> PyResult<String> {
    core_translate(sequence.as_bytes(), table, to_stop)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (sequence, enzyme="Trypsin", missed_cleavages=0, min_length=0))]
fn cleave(
    sequence: &str,
    enzyme: &str,
    missed_cleavages: usize,
    min_length: usize,
) -> PyResult<Vec<String>> {
    core_cleave(sequence, enzyme, missed_cleavages, min_length)
        .map(|s| s.into_iter().collect())
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyclass]
pub struct GraphBuilder {
    inner: CoreGraphBuilder,
}

#[pymethods]
impl GraphBuilder {
    #[new]
    fn new() -> Self {
        Self {
            inner: CoreGraphBuilder::new(),
        }
    }

    #[pyo3(signature = (
        protein_id, accession, sequence, mutant_sequence, fasta_header,
        gene=None, transcript=None, consequence=None,
        assembly=None, chrom=None, pos=None, ref_allele=None, alt_allele=None,
        source_database=None, source_version=None, record_id=None,
        population_af=None, clinical_significance=None, evidence=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn add_variant(
        &mut self,
        protein_id: &str,
        accession: &str,
        sequence: &str,
        mutant_sequence: &str,
        fasta_header: &str,
        gene: Option<String>,
        transcript: Option<String>,
        consequence: Option<String>,
        assembly: Option<String>,
        chrom: Option<String>,
        pos: Option<u64>,
        ref_allele: Option<String>,
        alt_allele: Option<String>,
        source_database: Option<String>,
        source_version: Option<String>,
        record_id: Option<String>,
        population_af: Option<f64>,
        clinical_significance: Option<String>,
        evidence: Option<String>,
    ) -> PyResult<Option<String>> {
        let protein = ProteinRow::new(protein_id, accession, gene, transcript.clone(), sequence);
        self.inner
            .add_variant(
                protein,
                mutant_sequence,
                consequence,
                OriginDraft {
                    fasta_header: fasta_header.to_string(),
                    assembly,
                    chrom,
                    pos,
                    ref_allele,
                    alt_allele,
                    transcript,
                    source_database,
                    source_version,
                    record_id,
                    population_af,
                    clinical_significance,
                    evidence,
                },
            )
            .map_err(map_anyhow)
    }

    #[pyo3(signature = (sample_id, cohort=None, ancestry=None, metadata_json=None))]
    fn add_sample(
        &mut self,
        sample_id: &str,
        cohort: Option<String>,
        ancestry: Option<String>,
        metadata_json: Option<String>,
    ) {
        self.inner.add_sample(SampleRow {
            sample_id: sample_id.to_string(),
            cohort,
            ancestry,
            metadata_json,
        });
    }

    #[pyo3(signature = (alteration_id, sample_id, genotype=None, phase_set=None, haplotype=None))]
    fn add_carrier(
        &mut self,
        alteration_id: &str,
        sample_id: &str,
        genotype: Option<String>,
        phase_set: Option<String>,
        haplotype: Option<u8>,
    ) {
        self.inner.add_carrier(CarrierRow {
            alteration_id: alteration_id.to_string(),
            sample_id: sample_id.to_string(),
            genotype,
            phase_set,
            haplotype,
        });
    }

    #[pyo3(signature = (protein_id, position, modification, source=None, evidence=None))]
    fn add_site(
        &mut self,
        protein_id: &str,
        position: u32,
        modification: &str,
        source: Option<String>,
        evidence: Option<String>,
    ) {
        self.inner.add_site(SiteRow {
            protein_id: protein_id.to_string(),
            position,
            modification: modification.to_string(),
            source,
            evidence,
        });
    }

    #[pyo3(signature = (dir, assembly=None, annotation_release=None, settings_json=None))]
    fn write(
        &self,
        dir: &str,
        assembly: Option<String>,
        annotation_release: Option<String>,
        settings_json: Option<String>,
        py: Python<'_>,
    ) -> PyResult<()> {
        let settings = match settings_json {
            Some(text) => serde_json::from_str(&text)
                .map_err(|e| PyValueError::new_err(format!("invalid settings JSON: {e}")))?,
            None => json!({}),
        };
        py.detach(|| {
            self.inner
                .write(
                    Path::new(dir),
                    GraphMetadata {
                        schema_version: pgatk_graph::SCHEMA_VERSION,
                        pgatk_version: env!("CARGO_PKG_VERSION").to_string(),
                        reference_proteome_md5: String::new(),
                        assembly,
                        annotation_release,
                        settings,
                    },
                )
                .map_err(map_anyhow)
        })
    }

    fn protein_count(&self) -> usize {
        self.inner.protein_count()
    }

    fn alteration_count(&self) -> usize {
        self.inner.alteration_count()
    }

    fn origin_count(&self) -> usize {
        self.inner.origin_count()
    }
}

#[pymodule]
fn pgatk_python(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(run_command, m)?)?;
    m.add_function(wrap_pyfunction!(export_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(graph_info, m)?)?;
    m.add_function(wrap_pyfunction!(translate, m)?)?;
    m.add_function(wrap_pyfunction!(cleave, m)?)?;
    m.add_class::<GraphBuilder>()?;
    Ok(())
}
