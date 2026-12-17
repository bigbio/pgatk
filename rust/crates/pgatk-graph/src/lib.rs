//! Protein variation graph: schema v1, Parquet writer, and flat FASTA export.
//!
//! The graph is a directory of Parquet tables:
//!
//! ```text
//! proteins.parquet    one row per reference protein/backbone
//! alterations.parquet one row per protein edit (bubble)
//! origins.parquet     one row per source record behind an alteration
//! samples.parquet     sample metadata (empty when the source has no samples)
//! carriers.parquet    alteration × sample genotypes (empty likewise)
//! sites.parquet       annotated PTM sites (reserved; empty in v1)
//! metadata.json       schema version, reference md5, settings
//! ```
//!
//! Coordinates in `alterations` are 0-based half-open on the reference
//! protein. Identifiers are content-derived so independent runs merge by union.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use arrow::array::{
    Array, ArrayRef, Float64Array, StringArray, UInt32Array, UInt64Array, UInt8Array,
};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use indexmap::IndexMap;
use md5::{Digest, Md5};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use serde::{Deserialize, Serialize};

pub const SCHEMA_VERSION: u32 = 1;

/// Hard ceiling per protein so variant-dense genes cannot exhaust memory even
/// when the caller asks for `--max-alterations 8`.
const MAX_COMBINATIONS_PER_PROTEIN: usize = 100_000;

fn md5_hex(text: &str) -> String {
    let mut hasher = Md5::new();
    hasher.update(text.as_bytes());
    hex::encode(hasher.finalize())
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ProteinRow {
    pub protein_id: String,
    pub accession: String,
    pub gene: Option<String>,
    pub transcript: Option<String>,
    pub sequence: String,
    pub sequence_md5: String,
}

impl ProteinRow {
    pub fn new(
        protein_id: impl Into<String>,
        accession: impl Into<String>,
        gene: Option<String>,
        transcript: Option<String>,
        sequence: impl Into<String>,
    ) -> Self {
        let sequence = sequence.into();
        let sequence_md5 = md5_hex(&sequence);
        Self {
            protein_id: protein_id.into(),
            accession: accession.into(),
            gene,
            transcript,
            sequence,
            sequence_md5,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlterationRow {
    pub alteration_id: String,
    pub protein_id: String,
    pub start: u32,
    pub end: u32,
    pub ref_aa: String,
    pub alt_aa: String,
    pub kind: String,
    pub consequence: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct OriginDraft {
    pub fasta_header: String,
    pub assembly: Option<String>,
    pub chrom: Option<String>,
    pub pos: Option<u64>,
    pub ref_allele: Option<String>,
    pub alt_allele: Option<String>,
    pub transcript: Option<String>,
    pub source_database: Option<String>,
    pub source_version: Option<String>,
    pub record_id: Option<String>,
    pub population_af: Option<f64>,
    pub clinical_significance: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OriginRow {
    pub alteration_id: String,
    pub ordinal: u64,
    pub fasta_header: String,
    pub assembly: Option<String>,
    pub chrom: Option<String>,
    pub pos: Option<u64>,
    pub ref_allele: Option<String>,
    pub alt_allele: Option<String>,
    pub transcript: Option<String>,
    pub source_database: Option<String>,
    pub source_version: Option<String>,
    pub record_id: Option<String>,
    pub population_af: Option<f64>,
    pub clinical_significance: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleRow {
    pub sample_id: String,
    pub cohort: Option<String>,
    pub ancestry: Option<String>,
    pub metadata_json: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CarrierRow {
    pub alteration_id: String,
    pub sample_id: String,
    pub genotype: Option<String>,
    pub phase_set: Option<String>,
    pub haplotype: Option<u8>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Combination {
    pub protein_id: String,
    pub alteration_ids: Vec<String>,
    pub sequence: String,
    pub sample_ids: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SiteRow {
    pub protein_id: String,
    pub position: u32,
    pub modification: String,
    pub source: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GraphMetadata {
    pub schema_version: u32,
    pub pgatk_version: String,
    pub reference_proteome_md5: String,
    pub assembly: Option<String>,
    pub annotation_release: Option<String>,
    pub settings: serde_json::Value,
}

#[derive(Default)]
pub struct GraphBuilder {
    proteins: IndexMap<String, ProteinRow>,
    alterations: IndexMap<String, AlterationRow>,
    origins: Vec<OriginRow>,
    samples: IndexMap<String, SampleRow>,
    carriers: Vec<CarrierRow>,
    sites: Vec<SiteRow>,
}

fn edit_kind(ref_aa: &str, alt_aa: &str) -> &'static str {
    if ref_aa.is_empty() {
        "insertion"
    } else if alt_aa.is_empty() {
        "deletion"
    } else if alt_aa.contains('*') && !ref_aa.contains('*') {
        "stop_gained"
    } else if ref_aa.contains('*') && !alt_aa.contains('*') {
        "stop_lost"
    } else if ref_aa.len() == 1 && alt_aa.len() == 1 {
        "substitution"
    } else if ref_aa.len() != alt_aa.len() {
        "frameshift_or_inframe"
    } else {
        "complex"
    }
}

/// Minimal protein-level edit between a reference and a mutant sequence.
fn diff_edit(reference: &str, mutant: &str) -> Option<(usize, usize, String, String)> {
    if reference == mutant {
        return None;
    }
    let r = reference.as_bytes();
    let m = mutant.as_bytes();
    let mut prefix = 0usize;
    while prefix < r.len() && prefix < m.len() && r[prefix] == m[prefix] {
        prefix += 1;
    }
    let mut suffix = 0usize;
    while suffix < r.len().saturating_sub(prefix)
        && suffix < m.len().saturating_sub(prefix)
        && r[r.len() - 1 - suffix] == m[m.len() - 1 - suffix]
    {
        suffix += 1;
    }
    let end = r.len() - suffix;
    let ref_aa = &reference[prefix..end];
    let alt_end = m.len() - suffix;
    let alt_aa = &mutant[prefix..alt_end];
    Some((prefix, end, ref_aa.to_string(), alt_aa.to_string()))
}

impl GraphBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_protein(&mut self, protein: ProteinRow) -> Result<()> {
        if let Some(existing) = self.proteins.get(&protein.protein_id) {
            if existing.sequence != protein.sequence {
                bail!(
                    "protein {} has conflicting sequences in one graph",
                    protein.protein_id
                );
            }
            return Ok(());
        }
        self.proteins.insert(protein.protein_id.clone(), protein);
        Ok(())
    }

    /// Add one mutant protein as an alteration plus a source origin.
    ///
    /// Returns the alteration id. A source record whose mutant equals the
    /// reference is kept as an `identity` alteration and also returns `Some`.
    pub fn add_variant(
        &mut self,
        protein: ProteinRow,
        mutant: &str,
        consequence: Option<String>,
        origin: OriginDraft,
    ) -> Result<Option<String>> {
        self.add_protein(protein.clone())?;
        let (start, end, ref_aa, alt_aa, kind) =
            if let Some((start, end, ref_aa, alt_aa)) = diff_edit(&protein.sequence, mutant) {
                let kind = edit_kind(&ref_aa, &alt_aa).to_string();
                (start, end, ref_aa, alt_aa, kind)
            } else {
                // A source record can claim a variant that leaves the protein
                // unchanged. Keep it as an identity alteration so provenance
                // and flat-FASTA export remain complete.
                (
                    0usize,
                    0usize,
                    String::new(),
                    String::new(),
                    "identity".to_string(),
                )
            };
        // Include the backbone: two proteins can share a reference
        // sequence, and the same edit on each must stay a separate
        // alteration so carriers and combination grouping keep their
        // protein.
        let alteration_id = md5_hex(&format!(
            "{}:{}:{}:{}:{}:{}",
            protein.protein_id, protein.sequence_md5, start, end, ref_aa, alt_aa
        ));
        if !self.alterations.contains_key(&alteration_id) {
            self.alterations.insert(
                alteration_id.clone(),
                AlterationRow {
                    alteration_id: alteration_id.clone(),
                    protein_id: protein.protein_id.clone(),
                    start: start as u32,
                    end: end as u32,
                    ref_aa: ref_aa.clone(),
                    alt_aa: alt_aa.clone(),
                    kind,
                    consequence,
                },
            );
        }
        let ordinal = self.origins.len() as u64;
        self.origins.push(OriginRow {
            alteration_id: alteration_id.clone(),
            ordinal,
            fasta_header: origin.fasta_header,
            assembly: origin.assembly,
            chrom: origin.chrom,
            pos: origin.pos,
            ref_allele: origin.ref_allele,
            alt_allele: origin.alt_allele,
            transcript: origin.transcript,
            source_database: origin.source_database,
            source_version: origin.source_version,
            record_id: origin.record_id,
            population_af: origin.population_af,
            clinical_significance: origin.clinical_significance,
            evidence: origin.evidence,
        });
        Ok(Some(alteration_id))
    }

    pub fn add_sample(&mut self, sample: SampleRow) {
        self.samples.insert(sample.sample_id.clone(), sample);
    }

    pub fn add_carrier(&mut self, carrier: CarrierRow) {
        self.carriers.push(carrier);
    }

    pub fn add_site(&mut self, site: SiteRow) {
        self.sites.push(site);
    }

    pub fn protein_count(&self) -> usize {
        self.proteins.len()
    }

    pub fn alteration_count(&self) -> usize {
        self.alterations.len()
    }

    pub fn origin_count(&self) -> usize {
        self.origins.len()
    }

    pub fn origins(&self) -> &[OriginRow] {
        &self.origins
    }

    pub fn write(&self, dir: &Path, mut metadata: GraphMetadata) -> Result<()> {
        std::fs::create_dir_all(dir)?;
        metadata.schema_version = SCHEMA_VERSION;
        if metadata.reference_proteome_md5.is_empty() {
            let mut hashes: Vec<&str> = self
                .proteins
                .values()
                .map(|p| p.sequence_md5.as_str())
                .collect();
            hashes.sort_unstable();
            metadata.reference_proteome_md5 = md5_hex(&hashes.join("\n"));
        }
        write_proteins(dir, &self.proteins)?;
        write_alterations(dir, &self.alterations)?;
        write_origins(dir, &self.origins)?;
        write_samples(dir, &self.samples)?;
        write_carriers(dir, &self.carriers)?;
        write_sites(dir, &self.sites)?;
        let meta_path = dir.join("metadata.json");
        let file = File::create(meta_path)?;
        serde_json::to_writer_pretty(BufWriter::new(file), &metadata)?;
        Ok(())
    }
}

fn write_batch(path: &Path, schema: Arc<Schema>, columns: Vec<ArrayRef>) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut writer = ArrowWriter::try_new(file, schema.clone(), None)?;
    let batch = RecordBatch::try_new(schema, columns)?;
    writer.write(&batch)?;
    writer.close()?;
    Ok(())
}

fn proteins_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("accession", DataType::Utf8, false),
        Field::new("gene", DataType::Utf8, true),
        Field::new("transcript", DataType::Utf8, true),
        Field::new("sequence", DataType::Utf8, false),
        Field::new("sequence_md5", DataType::Utf8, false),
    ]))
}

fn write_proteins(dir: &Path, proteins: &IndexMap<String, ProteinRow>) -> Result<()> {
    let ids: Vec<String> = proteins.keys().cloned().collect();
    let acc: Vec<String> = proteins.values().map(|p| p.accession.clone()).collect();
    let genes: Vec<Option<String>> = proteins.values().map(|p| p.gene.clone()).collect();
    let tx: Vec<Option<String>> = proteins.values().map(|p| p.transcript.clone()).collect();
    let seq: Vec<String> = proteins.values().map(|p| p.sequence.clone()).collect();
    let md5: Vec<String> = proteins.values().map(|p| p.sequence_md5.clone()).collect();
    write_batch(
        &dir.join("proteins.parquet"),
        proteins_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(acc)),
            Arc::new(StringArray::from(genes)),
            Arc::new(StringArray::from(tx)),
            Arc::new(StringArray::from(seq)),
            Arc::new(StringArray::from(md5)),
        ],
    )
}

fn alterations_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("start", DataType::UInt32, false),
        Field::new("end", DataType::UInt32, false),
        Field::new("ref_aa", DataType::Utf8, false),
        Field::new("alt_aa", DataType::Utf8, false),
        Field::new("kind", DataType::Utf8, false),
        Field::new("consequence", DataType::Utf8, true),
    ]))
}

fn write_alterations(dir: &Path, alterations: &IndexMap<String, AlterationRow>) -> Result<()> {
    let ids: Vec<String> = alterations
        .values()
        .map(|a| a.alteration_id.clone())
        .collect();
    let proteins: Vec<String> = alterations.values().map(|a| a.protein_id.clone()).collect();
    let starts: Vec<u32> = alterations.values().map(|a| a.start).collect();
    let ends: Vec<u32> = alterations.values().map(|a| a.end).collect();
    let refs: Vec<String> = alterations.values().map(|a| a.ref_aa.clone()).collect();
    let alts: Vec<String> = alterations.values().map(|a| a.alt_aa.clone()).collect();
    let kinds: Vec<String> = alterations.values().map(|a| a.kind.clone()).collect();
    let consequences: Vec<Option<String>> = alterations
        .values()
        .map(|a| a.consequence.clone())
        .collect();
    write_batch(
        &dir.join("alterations.parquet"),
        alterations_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(proteins)),
            Arc::new(UInt32Array::from(starts)),
            Arc::new(UInt32Array::from(ends)),
            Arc::new(StringArray::from(refs)),
            Arc::new(StringArray::from(alts)),
            Arc::new(StringArray::from(kinds)),
            Arc::new(StringArray::from(consequences)),
        ],
    )
}

fn origins_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("ordinal", DataType::UInt64, false),
        Field::new("fasta_header", DataType::Utf8, false),
        Field::new("assembly", DataType::Utf8, true),
        Field::new("chrom", DataType::Utf8, true),
        Field::new("pos", DataType::UInt64, true),
        Field::new("ref_allele", DataType::Utf8, true),
        Field::new("alt_allele", DataType::Utf8, true),
        Field::new("transcript", DataType::Utf8, true),
        Field::new("source_database", DataType::Utf8, true),
        Field::new("source_version", DataType::Utf8, true),
        Field::new("record_id", DataType::Utf8, true),
        Field::new("population_af", DataType::Float64, true),
        Field::new("clinical_significance", DataType::Utf8, true),
        Field::new("evidence", DataType::Utf8, true),
    ]))
}

fn write_origins(dir: &Path, origins: &[OriginRow]) -> Result<()> {
    let alteration_ids: Vec<String> = origins.iter().map(|o| o.alteration_id.clone()).collect();
    let ordinals: Vec<u64> = origins.iter().map(|o| o.ordinal).collect();
    let headers: Vec<String> = origins.iter().map(|o| o.fasta_header.clone()).collect();
    let assemblies: Vec<Option<String>> = origins.iter().map(|o| o.assembly.clone()).collect();
    let chroms: Vec<Option<String>> = origins.iter().map(|o| o.chrom.clone()).collect();
    let positions: Vec<Option<u64>> = origins.iter().map(|o| o.pos).collect();
    let refs: Vec<Option<String>> = origins.iter().map(|o| o.ref_allele.clone()).collect();
    let alts: Vec<Option<String>> = origins.iter().map(|o| o.alt_allele.clone()).collect();
    let tx: Vec<Option<String>> = origins.iter().map(|o| o.transcript.clone()).collect();
    let dbs: Vec<Option<String>> = origins.iter().map(|o| o.source_database.clone()).collect();
    let versions: Vec<Option<String>> = origins.iter().map(|o| o.source_version.clone()).collect();
    let record_ids: Vec<Option<String>> = origins.iter().map(|o| o.record_id.clone()).collect();
    let afs: Vec<Option<f64>> = origins.iter().map(|o| o.population_af).collect();
    let clin: Vec<Option<String>> = origins
        .iter()
        .map(|o| o.clinical_significance.clone())
        .collect();
    let evidence: Vec<Option<String>> = origins.iter().map(|o| o.evidence.clone()).collect();
    write_batch(
        &dir.join("origins.parquet"),
        origins_schema(),
        vec![
            Arc::new(StringArray::from(alteration_ids)),
            Arc::new(UInt64Array::from(ordinals)),
            Arc::new(StringArray::from(headers)),
            Arc::new(StringArray::from(assemblies)),
            Arc::new(StringArray::from(chroms)),
            Arc::new(UInt64Array::from(positions)),
            Arc::new(StringArray::from(refs)),
            Arc::new(StringArray::from(alts)),
            Arc::new(StringArray::from(tx)),
            Arc::new(StringArray::from(dbs)),
            Arc::new(StringArray::from(versions)),
            Arc::new(StringArray::from(record_ids)),
            Arc::new(Float64Array::from(afs)),
            Arc::new(StringArray::from(clin)),
            Arc::new(StringArray::from(evidence)),
        ],
    )
}

fn samples_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("sample_id", DataType::Utf8, false),
        Field::new("cohort", DataType::Utf8, true),
        Field::new("ancestry", DataType::Utf8, true),
        Field::new("metadata_json", DataType::Utf8, true),
    ]))
}

fn write_samples(dir: &Path, samples: &IndexMap<String, SampleRow>) -> Result<()> {
    let ids: Vec<String> = samples.keys().cloned().collect();
    let cohorts: Vec<Option<String>> = samples.values().map(|s| s.cohort.clone()).collect();
    let ancestry: Vec<Option<String>> = samples.values().map(|s| s.ancestry.clone()).collect();
    let metadata: Vec<Option<String>> = samples.values().map(|s| s.metadata_json.clone()).collect();
    write_batch(
        &dir.join("samples.parquet"),
        samples_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(cohorts)),
            Arc::new(StringArray::from(ancestry)),
            Arc::new(StringArray::from(metadata)),
        ],
    )
}

fn carriers_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("sample_id", DataType::Utf8, false),
        Field::new("genotype", DataType::Utf8, true),
        Field::new("phase_set", DataType::Utf8, true),
        Field::new("haplotype", DataType::UInt8, true),
    ]))
}

fn write_carriers(dir: &Path, carriers: &[CarrierRow]) -> Result<()> {
    let alterations: Vec<String> = carriers.iter().map(|c| c.alteration_id.clone()).collect();
    let samples: Vec<String> = carriers.iter().map(|c| c.sample_id.clone()).collect();
    let genotypes: Vec<Option<String>> = carriers.iter().map(|c| c.genotype.clone()).collect();
    let phase_sets: Vec<Option<String>> = carriers.iter().map(|c| c.phase_set.clone()).collect();
    let haplotypes: Vec<Option<u8>> = carriers.iter().map(|c| c.haplotype).collect();
    write_batch(
        &dir.join("carriers.parquet"),
        carriers_schema(),
        vec![
            Arc::new(StringArray::from(alterations)),
            Arc::new(StringArray::from(samples)),
            Arc::new(StringArray::from(genotypes)),
            Arc::new(StringArray::from(phase_sets)),
            Arc::new(UInt8Array::from(haplotypes)),
        ],
    )
}

fn sites_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("position", DataType::UInt32, false),
        Field::new("modification", DataType::Utf8, false),
        Field::new("source", DataType::Utf8, true),
        Field::new("evidence", DataType::Utf8, true),
    ]))
}

fn write_sites(dir: &Path, sites: &[SiteRow]) -> Result<()> {
    let proteins: Vec<String> = sites.iter().map(|s| s.protein_id.clone()).collect();
    let positions: Vec<u32> = sites.iter().map(|s| s.position).collect();
    let modifications: Vec<String> = sites.iter().map(|s| s.modification.clone()).collect();
    let sources: Vec<Option<String>> = sites.iter().map(|s| s.source.clone()).collect();
    let evidence: Vec<Option<String>> = sites.iter().map(|s| s.evidence.clone()).collect();
    write_batch(
        &dir.join("sites.parquet"),
        sites_schema(),
        vec![
            Arc::new(StringArray::from(proteins)),
            Arc::new(UInt32Array::from(positions)),
            Arc::new(StringArray::from(modifications)),
            Arc::new(StringArray::from(sources)),
            Arc::new(StringArray::from(evidence)),
        ],
    )
}

fn read_table(path: &Path) -> Result<Vec<RecordBatch>> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let reader = builder.build()?;
    let mut batches = Vec::new();
    for batch in reader {
        batches.push(batch?);
    }
    Ok(batches)
}

fn str_at(batch: &RecordBatch, col: usize, row: usize) -> Option<String> {
    batch
        .column(col)
        .as_any()
        .downcast_ref::<StringArray>()
        .map(|a| a.value(row).to_string())
}

fn opt_str_at(batch: &RecordBatch, col: usize, row: usize) -> Option<String> {
    let a = batch.column(col).as_any().downcast_ref::<StringArray>()?;
    if a.is_null(row) {
        None
    } else {
        Some(a.value(row).to_string())
    }
}

pub struct GraphReader {
    pub proteins: IndexMap<String, ProteinRow>,
    pub alterations: IndexMap<String, AlterationRow>,
    pub origins: Vec<OriginRow>,
    pub samples: IndexMap<String, SampleRow>,
    pub carriers: Vec<CarrierRow>,
}

impl GraphReader {
    pub fn open(dir: &Path) -> Result<Self> {
        let mut proteins = IndexMap::new();
        for batch in read_table(&dir.join("proteins.parquet"))? {
            for row in 0..batch.num_rows() {
                let row = ProteinRow {
                    protein_id: str_at(&batch, 0, row).unwrap_or_default(),
                    accession: str_at(&batch, 1, row).unwrap_or_default(),
                    gene: opt_str_at(&batch, 2, row),
                    transcript: opt_str_at(&batch, 3, row),
                    sequence: str_at(&batch, 4, row).unwrap_or_default(),
                    sequence_md5: str_at(&batch, 5, row).unwrap_or_default(),
                };
                proteins.insert(row.protein_id.clone(), row);
            }
        }
        let mut alterations = IndexMap::new();
        for batch in read_table(&dir.join("alterations.parquet"))? {
            for row in 0..batch.num_rows() {
                let alteration = AlterationRow {
                    alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                    protein_id: str_at(&batch, 1, row).unwrap_or_default(),
                    start: batch
                        .column(2)
                        .as_any()
                        .downcast_ref::<UInt32Array>()
                        .map(|a| a.value(row))
                        .unwrap_or(0),
                    end: batch
                        .column(3)
                        .as_any()
                        .downcast_ref::<UInt32Array>()
                        .map(|a| a.value(row))
                        .unwrap_or(0),
                    ref_aa: str_at(&batch, 4, row).unwrap_or_default(),
                    alt_aa: str_at(&batch, 5, row).unwrap_or_default(),
                    kind: str_at(&batch, 6, row).unwrap_or_default(),
                    consequence: opt_str_at(&batch, 7, row),
                };
                alterations.insert(alteration.alteration_id.clone(), alteration);
            }
        }
        let mut origins = Vec::new();
        for batch in read_table(&dir.join("origins.parquet"))? {
            for row in 0..batch.num_rows() {
                origins.push(OriginRow {
                    alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                    ordinal: batch
                        .column(1)
                        .as_any()
                        .downcast_ref::<UInt64Array>()
                        .map(|a| a.value(row))
                        .unwrap_or(0),
                    fasta_header: str_at(&batch, 2, row).unwrap_or_default(),
                    assembly: opt_str_at(&batch, 3, row),
                    chrom: opt_str_at(&batch, 4, row),
                    pos: batch
                        .column(5)
                        .as_any()
                        .downcast_ref::<UInt64Array>()
                        .and_then(|a| {
                            if a.is_null(row) {
                                None
                            } else {
                                Some(a.value(row))
                            }
                        }),
                    ref_allele: opt_str_at(&batch, 6, row),
                    alt_allele: opt_str_at(&batch, 7, row),
                    transcript: opt_str_at(&batch, 8, row),
                    source_database: opt_str_at(&batch, 9, row),
                    source_version: opt_str_at(&batch, 10, row),
                    record_id: opt_str_at(&batch, 11, row),
                    population_af: batch
                        .column(12)
                        .as_any()
                        .downcast_ref::<Float64Array>()
                        .and_then(|a| {
                            if a.is_null(row) {
                                None
                            } else {
                                Some(a.value(row))
                            }
                        }),
                    clinical_significance: opt_str_at(&batch, 13, row),
                    evidence: opt_str_at(&batch, 14, row),
                });
            }
        }
        let mut samples = IndexMap::new();
        for batch in read_table(&dir.join("samples.parquet"))? {
            for row in 0..batch.num_rows() {
                let sample = SampleRow {
                    sample_id: str_at(&batch, 0, row).unwrap_or_default(),
                    cohort: opt_str_at(&batch, 1, row),
                    ancestry: opt_str_at(&batch, 2, row),
                    metadata_json: opt_str_at(&batch, 3, row),
                };
                samples.insert(sample.sample_id.clone(), sample);
            }
        }
        let mut carriers = Vec::new();
        for batch in read_table(&dir.join("carriers.parquet"))? {
            for row in 0..batch.num_rows() {
                carriers.push(CarrierRow {
                    alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                    sample_id: str_at(&batch, 1, row).unwrap_or_default(),
                    genotype: opt_str_at(&batch, 2, row),
                    phase_set: opt_str_at(&batch, 3, row),
                    haplotype: batch
                        .column(4)
                        .as_any()
                        .downcast_ref::<UInt8Array>()
                        .and_then(|a| {
                            if a.is_null(row) {
                                None
                            } else {
                                Some(a.value(row))
                            }
                        }),
                });
            }
        }
        Ok(Self {
            proteins,
            alterations,
            origins,
            samples,
            carriers,
        })
    }

    pub fn mutant_sequence(&self, origin: &OriginRow) -> Result<String> {
        let alteration = self
            .alterations
            .get(&origin.alteration_id)
            .with_context(|| format!("missing alteration {}", origin.alteration_id))?;
        let protein = self
            .proteins
            .get(&alteration.protein_id)
            .with_context(|| format!("missing protein {}", alteration.protein_id))?;
        let start = alteration.start as usize;
        let end = alteration.end as usize;
        if end > protein.sequence.len() || start > end {
            bail!(
                "alteration {} is outside protein {}",
                alteration.alteration_id,
                protein.protein_id
            );
        }
        if protein.sequence[start..end] != alteration.ref_aa {
            bail!(
                "alteration {} ref does not match protein {}",
                alteration.alteration_id,
                protein.protein_id
            );
        }
        let mut out =
            String::with_capacity(protein.sequence.len() - (end - start) + alteration.alt_aa.len());
        out.push_str(&protein.sequence[..start]);
        out.push_str(&alteration.alt_aa);
        out.push_str(&protein.sequence[end..]);
        Ok(out)
    }

    /// Enumerate compatible alterations carried on one sample haplotype.
    ///
    /// Only non-overlapping edits on the same `(sample, phase_set, haplotype)`
    /// are combined. Frameshift/stop-gain/stop-loss alterations end the
    /// haplotype. `max_alterations` is capped at 8 to avoid combinatorial
    /// explosions; pass 1 to disable combinations.
    pub fn enumerate_combinations(&self, max_alterations: usize) -> Result<Vec<Combination>> {
        self.enumerate_combinations_with_limit(max_alterations, MAX_COMBINATIONS_PER_PROTEIN)
    }

    fn enumerate_combinations_with_limit(
        &self,
        max_alterations: usize,
        max_combinations_per_protein: usize,
    ) -> Result<Vec<Combination>> {
        if max_alterations < 2 {
            return Ok(Vec::new());
        }
        if max_alterations > 8 {
            eprintln!(
                "Warning: max_alterations {max_alterations} exceeds the supported maximum of 8; capping at 8."
            );
        }
        let max_alterations = max_alterations.min(8);
        let mut groups: IndexMap<(String, Option<String>, u8), Vec<&CarrierRow>> = IndexMap::new();
        for carrier in &self.carriers {
            if let Some(haplotype) = carrier.haplotype {
                groups
                    .entry((
                        carrier.sample_id.clone(),
                        carrier.phase_set.clone(),
                        haplotype,
                    ))
                    .or_default()
                    .push(carrier);
            }
        }

        let mut combinations: IndexMap<Vec<String>, Combination> = IndexMap::new();
        let mut combination_counts: HashMap<String, usize> = HashMap::new();
        for ((sample_id, _, _), carriers) in groups {
            let mut by_protein: IndexMap<String, Vec<&AlterationRow>> = IndexMap::new();
            for carrier in carriers {
                if let Some(alteration) = self.alterations.get(&carrier.alteration_id) {
                    if alteration.kind == "identity" {
                        continue;
                    }
                    by_protein
                        .entry(alteration.protein_id.clone())
                        .or_default()
                        .push(alteration);
                }
            }
            for (protein_id, mut alterations) in by_protein {
                alterations.sort_by_key(|a| (a.start, a.end, a.alteration_id.clone()));
                alterations.dedup_by_key(|a| a.alteration_id.clone());
                if alterations.len() < 2 {
                    continue;
                }
                let Some(protein) = self.proteins.get(&protein_id) else {
                    continue;
                };
                let mut chosen = Vec::new();
                enumerate_group(
                    &alterations,
                    &protein.sequence,
                    0,
                    max_alterations,
                    &mut chosen,
                    &mut combinations,
                    &mut combination_counts,
                    max_combinations_per_protein,
                    &sample_id,
                )?;
            }
        }

        let mut out: Vec<Combination> = combinations.into_values().collect();
        out.sort_by(|a, b| {
            a.protein_id
                .cmp(&b.protein_id)
                .then_with(|| a.alteration_ids.cmp(&b.alteration_ids))
        });
        Ok(out)
    }

    /// Export one FASTA entry per origin, ordered by the source ordinal, and
    /// optionally append phased multi-alteration combinations.
    pub fn export_fasta_with_combinations(
        &self,
        path: &Path,
        max_alterations: usize,
    ) -> Result<usize> {
        self.export_fasta_with_combinations_limit(
            path,
            max_alterations,
            MAX_COMBINATIONS_PER_PROTEIN,
        )
    }

    fn export_fasta_with_combinations_limit(
        &self,
        path: &Path,
        max_alterations: usize,
        max_combinations_per_protein: usize,
    ) -> Result<usize> {
        // Enumerate before touching the destination so a combination-limit
        // error never leaves a partial FASTA behind.
        let combinations =
            self.enumerate_combinations_with_limit(max_alterations, max_combinations_per_protein)?;
        let mut origins: Vec<&OriginRow> = self.origins.iter().collect();
        origins.sort_by_key(|o| o.ordinal);
        let mut rendered_origins = Vec::with_capacity(origins.len());
        for origin in origins {
            rendered_origins.push((origin.fasta_header.clone(), self.mutant_sequence(origin)?));
        }
        write_fasta_atomic(path, |out| {
            for (header, sequence) in &rendered_origins {
                writeln!(out, ">{header}")?;
                writeln!(out, "{sequence}")?;
            }
            for combination in &combinations {
                let header = format!(
                    "{}:{}",
                    combination.protein_id,
                    combination.alteration_ids.join("+")
                );
                writeln!(out, ">{header}")?;
                writeln!(out, "{}", combination.sequence)?;
            }
            Ok(())
        })?;
        Ok(combinations.len())
    }

    /// Export one FASTA entry per origin, ordered by the source ordinal.
    pub fn export_fasta(&self, path: &Path) -> Result<()> {
        let mut origins: Vec<&OriginRow> = self.origins.iter().collect();
        origins.sort_by_key(|o| o.ordinal);
        let mut rendered = Vec::with_capacity(origins.len());
        for origin in origins {
            rendered.push((origin.fasta_header.clone(), self.mutant_sequence(origin)?));
        }
        write_fasta_atomic(path, |out| {
            for (header, sequence) in &rendered {
                writeln!(out, ">{header}")?;
                writeln!(out, "{sequence}")?;
            }
            Ok(())
        })
    }
}

fn is_terminal_alteration(alteration: &AlterationRow) -> bool {
    if matches!(alteration.kind.as_str(), "stop_gained" | "stop_lost") {
        return true;
    }
    match alteration.consequence.as_deref() {
        Some(c) => {
            let c = c.to_ascii_lowercase();
            c.contains("frameshift") || c.contains("stop_gained") || c.contains("stop_lost")
        }
        None => false,
    }
}

fn apply_edits(protein: &str, edits: &[&AlterationRow]) -> Result<String> {
    let mut out = String::with_capacity(protein.len());
    let mut cursor = 0usize;
    for edit in edits {
        let start = edit.start as usize;
        let end = edit.end as usize;
        if start < cursor || end > protein.len() || start > end {
            bail!(
                "overlapping or out-of-range alteration {}",
                edit.alteration_id
            );
        }
        if protein[start..end] != edit.ref_aa {
            bail!(
                "alteration {} does not match the reference protein",
                edit.alteration_id
            );
        }
        out.push_str(&protein[cursor..start]);
        out.push_str(&edit.alt_aa);
        cursor = end;
    }
    out.push_str(&protein[cursor..]);
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn enumerate_group(
    alterations: &[&AlterationRow],
    protein: &str,
    start_idx: usize,
    max_alterations: usize,
    chosen: &mut Vec<usize>,
    combinations: &mut IndexMap<Vec<String>, Combination>,
    combination_counts: &mut HashMap<String, usize>,
    max_combinations_per_protein: usize,
    sample_id: &str,
) -> Result<()> {
    if chosen.len() >= 2 {
        let edits: Vec<&AlterationRow> = chosen.iter().map(|&i| alterations[i]).collect();
        let sequence = apply_edits(protein, &edits)?;
        let ids: Vec<String> = edits.iter().map(|a| a.alteration_id.clone()).collect();
        let protein_id = &edits[0].protein_id;
        if !combinations.contains_key(&ids) {
            let count = combination_counts.entry(protein_id.clone()).or_insert(0);
            if *count >= max_combinations_per_protein {
                anyhow::bail!(
                    "more than {max_combinations_per_protein} protein combinations for {protein_id}; \
                     lower --max-alterations or split the graph by sample"
                );
            }
            *count += 1;
        }
        combinations
            .entry(ids.clone())
            .and_modify(|c| {
                if !c.sample_ids.iter().any(|s| s == sample_id) {
                    c.sample_ids.push(sample_id.to_string());
                }
            })
            .or_insert_with(|| Combination {
                protein_id: edits[0].protein_id.clone(),
                alteration_ids: ids,
                sequence,
                sample_ids: vec![sample_id.to_string()],
            });
    }
    if chosen.len() == max_alterations {
        return Ok(());
    }
    for i in start_idx..alterations.len() {
        if let Some(&last) = chosen.last() {
            let last_alt = alterations[last];
            if is_terminal_alteration(last_alt) {
                break;
            }
            if last_alt.end > alterations[i].start {
                continue;
            }
            if last_alt.start == last_alt.end
                && alterations[i].start == alterations[i].end
                && last_alt.start == alterations[i].start
            {
                continue;
            }
        }
        chosen.push(i);
        enumerate_group(
            alterations,
            protein,
            i + 1,
            max_alterations,
            chosen,
            combinations,
            combination_counts,
            max_combinations_per_protein,
            sample_id,
        )?;
        chosen.pop();
    }
    Ok(())
}

fn write_fasta_atomic<F>(path: &Path, write: F) -> Result<()>
where
    F: FnOnce(&mut BufWriter<File>) -> Result<()>,
{
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let file_name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "output".to_string());
    let temp = parent.join(format!(
        ".{}.{}.{}.tmp",
        file_name,
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    let file = File::create(&temp)?;
    let result = (|| -> Result<()> {
        let mut out = BufWriter::new(file);
        write(&mut out)?;
        out.flush()?;
        Ok(())
    })();
    if let Err(err) = result {
        let _ = std::fs::remove_file(&temp);
        return Err(err);
    }
    if let Err(err) = std::fs::rename(&temp, path) {
        let _ = std::fs::remove_file(&temp);
        return Err(err.into());
    }
    Ok(())
}

pub fn graph_dir(path: &Path) -> PathBuf {
    path.to_path_buf()
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn diff_and_roundtrip() {
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        builder
            .add_variant(
                protein.clone(),
                "MPEPTIDQK",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "var_1.10.A.C_P1".to_string(),
                    chrom: Some("1".to_string()),
                    pos: Some(10),
                    ..Default::default()
                },
            )
            .unwrap();
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: Some("GRCh38".to_string()),
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        let reader = GraphReader::open(dir.path()).unwrap();
        assert_eq!(reader.proteins.len(), 1);
        assert_eq!(reader.alterations.len(), 1);
        let alteration = reader.alterations.values().next().unwrap();
        assert_eq!(alteration.kind, "substitution");
        let out = dir.path().join("out.fa");
        reader.export_fasta(&out).unwrap();
        let text = std::fs::read_to_string(out).unwrap();
        assert_eq!(text, ">var_1.10.A.C_P1\nMPEPTIDQK\n");
    }

    #[test]
    fn single_aa_stops_are_classified_as_stop_edits() {
        assert_eq!(edit_kind("Q", "*"), "stop_gained");
        assert_eq!(edit_kind("*", "Q"), "stop_lost");
        assert_eq!(edit_kind("Q", "R"), "substitution");
    }

    #[test]
    fn phased_combinations_are_enumerated() {
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        let first = builder
            .add_variant(
                protein.clone(),
                "APEPTIDEK",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v1".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        let second = builder
            .add_variant(
                protein,
                "MPEPTIDER",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v2".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        builder.add_sample(SampleRow {
            sample_id: "S1".to_string(),
            cohort: None,
            ancestry: None,
            metadata_json: None,
        });
        for alteration_id in [first, second] {
            builder.add_carrier(CarrierRow {
                alteration_id,
                sample_id: "S1".to_string(),
                genotype: Some("1|1".to_string()),
                phase_set: Some("ps1".to_string()),
                haplotype: Some(0),
            });
        }
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        let reader = GraphReader::open(dir.path()).unwrap();
        assert_eq!(reader.enumerate_combinations(1).unwrap().len(), 0);
        let combinations = reader.enumerate_combinations(2).unwrap();
        assert_eq!(combinations.len(), 1);
        assert_eq!(combinations[0].sequence, "APEPTIDER");
        assert_eq!(combinations[0].sample_ids, vec!["S1".to_string()]);
    }

    fn graph_with_two_multi_variant_proteins() -> GraphReader {
        let mut builder = GraphBuilder::new();
        for (protein_id, sequence) in [("P1", "MPEPTIDEK"), ("P2", "MKVTAAGQR")] {
            let protein = ProteinRow::new(protein_id, protein_id, None, None, sequence);
            let mutants: Vec<String> = (0..3)
                .map(|i| {
                    let mut chars: Vec<char> = sequence.chars().collect();
                    chars[i] = if chars[i] == 'A' { 'G' } else { 'A' };
                    chars.into_iter().collect()
                })
                .collect();
            for (i, mutant) in mutants.into_iter().enumerate() {
                let id = builder
                    .add_variant(
                        protein.clone(),
                        &mutant,
                        None,
                        OriginDraft {
                            fasta_header: format!("v_{protein_id}_{i}"),
                            ..Default::default()
                        },
                    )
                    .unwrap()
                    .unwrap();
                builder.add_carrier(CarrierRow {
                    alteration_id: id,
                    sample_id: "S1".to_string(),
                    genotype: None,
                    phase_set: None,
                    haplotype: Some(0),
                });
            }
        }
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        GraphReader::open(dir.path()).unwrap()
    }

    #[test]
    fn combination_limit_is_per_protein() {
        let reader = graph_with_two_multi_variant_proteins();
        // Three pair combinations per protein: a global limit of three would
        // fail on the second protein, while the per-protein limit allows both.
        let combinations = reader.enumerate_combinations_with_limit(2, 3).unwrap();
        assert_eq!(combinations.len(), 6);
        assert_eq!(
            combinations.iter().filter(|c| c.protein_id == "P1").count(),
            3
        );
        assert_eq!(
            combinations.iter().filter(|c| c.protein_id == "P2").count(),
            3
        );
    }

    #[test]
    fn failed_combination_export_does_not_touch_destination() {
        let reader = graph_with_two_multi_variant_proteins();
        let dir = tempdir().unwrap();
        let existing = dir.path().join("existing.fa");
        std::fs::write(&existing, "old contents\n").unwrap();
        let err = reader
            .export_fasta_with_combinations_limit(&existing, 2, 2)
            .unwrap_err();
        assert!(err.to_string().contains("protein combinations"));
        assert_eq!(
            std::fs::read_to_string(&existing).unwrap(),
            "old contents\n"
        );
        let fresh = dir.path().join("fresh.fa");
        let err = reader
            .export_fasta_with_combinations_limit(&fresh, 2, 2)
            .unwrap_err();
        assert!(err.to_string().contains("protein combinations"));
        assert!(!fresh.exists());
        let leftovers: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .filter(|n| n.to_string_lossy().ends_with(".tmp"))
            .collect();
        assert!(leftovers.is_empty());
    }
}
