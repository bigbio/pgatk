//! GTF/GFF3 feature index backed by SQLite.
//!
//! The Python implementation uses `gffutils`, which builds a SQLite database
//! next to the annotation file. We keep the same query semantics but use our
//! own cache file (`<annotation>.pgatk.db`) so the two implementations can
//! coexist without overwriting each other's caches.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use flate2::read::MultiGzDecoder;
use rusqlite::{params, Connection, OptionalExtension};

use crate::error::{PgatkError, Result};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FeatureRegion {
    pub start: i64,
    pub end: i64,
    pub featuretype: String,
    /// GTF/GFF phase; '.' is stored as 0.
    pub phase: i64,
}

#[derive(Clone, Debug)]
pub struct GffFeature {
    pub id: String,
    pub seqid: String,
    pub source: String,
    pub featuretype: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub phase: String,
    pub attributes: HashMap<String, Vec<String>>,
}

impl GffFeature {
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attributes
            .get(key)
            .and_then(|v| v.first())
            .map(String::as_str)
    }
}

fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    let name = path.to_string_lossy();
    if name.ends_with(".gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

/// Whether the attribute column is GFF3 (`key=value;...`) rather than GTF
/// (`key "value"; ...`). Detect on the first token so a `=` inside a quoted GTF
/// value (`note "a=b";`) does not flip the dialect.
fn is_gff3_attributes(raw: &str) -> bool {
    let first = raw
        .split(';')
        .map(str::trim)
        .find(|s| !s.is_empty())
        .unwrap_or("");
    match (first.find('='), first.find(char::is_whitespace)) {
        (Some(eq), Some(ws)) => eq < ws,
        (Some(_), None) => true,
        _ => false,
    }
}

/// Parse a GTF or GFF3 attribute column into a multimap.
///
/// GTF: `key "value"; key2 "value2";`
/// GFF3: `key=value;key2=value2`
pub fn parse_attributes(raw: &str) -> HashMap<String, Vec<String>> {
    let mut out: HashMap<String, Vec<String>> = HashMap::new();
    let gff3 = is_gff3_attributes(raw);
    for part in raw.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        if gff3 {
            if let Some(eq) = part.find('=') {
                let key = part[..eq].trim();
                let value = part[eq + 1..].trim().trim_matches('"');
                if !key.is_empty() {
                    out.entry(key.to_string())
                        .or_default()
                        .push(value.to_string());
                }
            } else if !part.is_empty() {
                out.entry(part.to_string()).or_default().push(String::new());
            }
        } else {
            // GTF: key "value" or key value; '=' is part of the value.
            let mut split = part.splitn(2, char::is_whitespace);
            let key = split.next().unwrap_or("").trim();
            let value = split.next().unwrap_or("").trim().trim_matches('"');
            if !key.is_empty() {
                out.entry(key.to_string())
                    .or_default()
                    .push(value.to_string());
            }
        }
    }
    out
}

fn gtf_parent_and_id(
    featuretype: &str,
    attrs: &HashMap<String, Vec<String>>,
) -> (Option<String>, Vec<String>) {
    let get = |k: &str| attrs.get(k).and_then(|v| v.first()).cloned();
    let id = get("transcript_id")
        .or_else(|| get("gene_id"))
        .or_else(|| get("exon_id"));
    let mut parents = Vec::new();
    if featuretype == "transcript" || featuretype == "mRNA" {
        if let Some(gene) = get("gene_id") {
            parents.push(gene);
        }
    } else if let Some(tx) = get("transcript_id") {
        parents.push(tx);
    } else if let Some(gene) = get("gene_id") {
        parents.push(gene);
    }
    (id, parents)
}

fn gff3_parent_and_id(attrs: &HashMap<String, Vec<String>>) -> (Option<String>, Vec<String>) {
    let id = attrs.get("ID").and_then(|v| v.first()).cloned();
    let parents = attrs
        .get("Parent")
        .map(|v| {
            v.iter()
                .flat_map(|s| s.split(','))
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect()
        })
        .unwrap_or_default();
    (id, parents)
}

pub struct GffDb {
    conn: Connection,
    cache_path: Option<PathBuf>,
}

fn is_read_only(err: &PgatkError) -> bool {
    let text = err.to_string().to_ascii_lowercase();
    text.contains("read-only") || text.contains("read only") || text.contains("permission denied")
}

impl GffDb {
    /// Open (and if needed build) a cached index for `path`.
    pub fn open(path: &Path) -> Result<Self> {
        let cache = PathBuf::from(format!("{}.pgatk.db", path.display()));
        let source_mtime = std::fs::metadata(path)
            .and_then(|m| m.modified())
            .unwrap_or(SystemTime::UNIX_EPOCH);
        let cache_ok = std::fs::metadata(&cache)
            .and_then(|m| m.modified())
            .map(|mtime| mtime >= source_mtime)
            .unwrap_or(false);
        if cache_ok {
            let conn = Connection::open(&cache)
                .map_err(|e| PgatkError::Message(format!("open {}: {e}", cache.display())))?;
            let version: Option<String> = conn
                .query_row("SELECT value FROM meta WHERE key='schema'", [], |r| {
                    r.get(0)
                })
                .optional()
                .unwrap_or(None);
            if version.as_deref() == Some("2") {
                return Ok(Self {
                    conn,
                    cache_path: Some(cache),
                });
            }
        }

        match Self::build_cache(path, &cache) {
            Ok(db) => Ok(db),
            // Reference annotations are often mounted read-only; fall back to an
            // in-memory index rather than failing the run.
            Err(err) if is_read_only(&err) => {
                let reader = open_maybe_gzip(path)?;
                Self::build(reader, Path::new(":memory:"))
            }
            Err(err) => Err(err),
        }
    }

    fn build_cache(path: &Path, cache: &Path) -> Result<Self> {
        let parent = cache.parent().unwrap_or_else(|| Path::new("."));
        // A unique temporary file in the cache directory avoids the `<cache>.tmp`
        // race between concurrent workers and lets rename publish atomically.
        let tmp = tempfile::Builder::new()
            .prefix(".pgatk-gff-")
            .suffix(".db.tmp")
            .tempfile_in(parent)
            .map_err(|e| {
                PgatkError::Message(format!(
                    "create temporary index next to {}: {e}",
                    cache.display()
                ))
            })?;
        {
            let db = Self::from_path_inner(path, tmp.path())?;
            drop(db);
        }
        tmp.persist(cache).map_err(|e| {
            PgatkError::Message(format!("rename cache {}: {}", cache.display(), e.error))
        })?;
        let conn = Connection::open(cache)?;
        Ok(Self {
            conn,
            cache_path: Some(cache.to_path_buf()),
        })
    }

    fn from_path_inner(path: &Path, db_path: &Path) -> Result<Self> {
        let reader = open_maybe_gzip(path)?;
        Self::build(reader, db_path)
    }

    /// Build an in-memory index (used by unit tests).
    pub fn from_reader<R: Read>(reader: R) -> Result<Self> {
        Self::build(BufReader::new(reader), Path::new(":memory:"))
    }

    fn build<R: BufRead>(reader: R, db_path: &Path) -> Result<Self> {
        let mut conn = Connection::open(db_path)?;
        conn.execute_batch(
            "PRAGMA journal_mode=OFF;
             PRAGMA synchronous=OFF;
             PRAGMA temp_store=MEMORY;
             CREATE TABLE features (
                 idx INTEGER PRIMARY KEY,
                 id TEXT NOT NULL,
                 base_id TEXT NOT NULL,
                 seqid TEXT NOT NULL,
                 source TEXT NOT NULL,
                 featuretype TEXT NOT NULL,
                 start INTEGER NOT NULL,
                 end INTEGER NOT NULL,
                 strand TEXT NOT NULL,
                 phase TEXT NOT NULL,
                 attrs TEXT NOT NULL
             );
             CREATE TABLE parents (
                 parent TEXT NOT NULL,
                 child INTEGER NOT NULL
             );
             CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
             INSERT INTO meta(key,value) VALUES('schema','2');",
        )?;
        let tx = conn.transaction()?;
        {
            let mut insert_feature = tx.prepare(
                "INSERT INTO features(id,base_id,seqid,source,featuretype,start,end,strand,phase,attrs)
                 VALUES(?1,?2,?3,?4,?5,?6,?7,?8,?9,?10)",
            )?;
            let mut insert_parent =
                tx.prepare("INSERT INTO parents(parent,child) VALUES(?1,?2)")?;
            let mut used_ids: HashMap<String, u32> = HashMap::new();
            let mut idx: i64 = 0;

            for line in reader.lines() {
                let line = line?;
                if line.trim().is_empty() || line.starts_with('#') {
                    continue;
                }
                let fields: Vec<&str> = line.split('\t').collect();
                if fields.len() < 9 {
                    continue;
                }
                let featuretype = fields[2];
                let attrs = parse_attributes(fields[8]);
                let (raw_id, parents) = if is_gff3_attributes(fields[8]) {
                    gff3_parent_and_id(&attrs)
                } else {
                    gtf_parent_and_id(featuretype, &attrs)
                };
                let raw_id = raw_id.unwrap_or_else(|| format!("auto_{idx}"));

                // gffutils merge_strategy="create_unique": duplicate IDs get
                // a numeric suffix; the first occurrence keeps the bare ID.
                let count = used_ids.entry(raw_id.clone()).or_insert(0);
                let id = if *count == 0 {
                    raw_id.clone()
                } else {
                    format!("{}_{}", raw_id, count)
                };
                *count += 1;
                let stripped = id.strip_prefix("rna-").unwrap_or(&id);
                let base_id = stripped.split('.').next().unwrap_or(stripped);

                insert_feature.execute(params![
                    id,
                    base_id,
                    fields[0],
                    fields[1],
                    featuretype,
                    fields[3].parse::<i64>().unwrap_or(0),
                    fields[4].parse::<i64>().unwrap_or(0),
                    fields[6],
                    fields[7],
                    fields[8]
                ])?;
                let rowid = tx.last_insert_rowid();
                for parent in parents {
                    insert_parent.execute(params![parent, rowid])?;
                }
                idx += 1;
            }
        }
        tx.execute_batch(
            "CREATE INDEX idx_features_id ON features(id);
             CREATE INDEX idx_features_base ON features(featuretype, base_id);
             CREATE INDEX idx_parents_parent ON parents(parent);
             CREATE INDEX idx_features_type ON features(featuretype);",
        )?;
        tx.commit()?;
        Ok(Self {
            conn,
            cache_path: None,
        })
    }

    pub fn cache_path(&self) -> Option<&Path> {
        self.cache_path.as_deref()
    }

    fn row_to_feature(row: &rusqlite::Row<'_>) -> rusqlite::Result<GffFeature> {
        let attrs_raw: String = row.get(8)?;
        Ok(GffFeature {
            id: row.get(0)?,
            seqid: row.get(1)?,
            source: row.get(2)?,
            featuretype: row.get(3)?,
            start: row.get(4)?,
            end: row.get(5)?,
            strand: row.get(6)?,
            phase: row.get(7)?,
            attributes: parse_attributes(&attrs_raw),
        })
    }

    pub fn get(&self, id: &str) -> Option<GffFeature> {
        self.conn
            .query_row(
                "SELECT id,seqid,source,featuretype,start,end,strand,phase,attrs
                 FROM features WHERE id=?1 ORDER BY idx LIMIT 1",
                params![id],
                Self::row_to_feature,
            )
            .optional()
            .ok()
            .flatten()
    }

    /// Lookup order used by the Ensembl and ClinVar services.
    pub fn get_with_fallback(&self, id: &str) -> Option<GffFeature> {
        if let Some(f) = self.get(id) {
            return Some(f);
        }
        let bare = id.split('.').next().unwrap_or(id);
        if bare != id {
            if let Some(f) = self.get(bare) {
                return Some(f);
            }
        }
        let rna = format!("rna-{id}");
        if let Some(f) = self.get(&rna) {
            return Some(f);
        }
        let rna_bare = format!("rna-{bare}");
        self.get(&rna_bare)
    }

    /// Children of `parent` filtered by feature types, ordered by `end`
    /// (gffutils' `order_by="end"`, stable within equal ends).
    pub fn children(&self, parent: &str, types: &[&str]) -> Vec<FeatureRegion> {
        if types.is_empty() {
            return Vec::new();
        }
        let placeholders = std::iter::repeat_n("?", types.len())
            .collect::<Vec<_>>()
            .join(",");
        let sql = format!(
            "SELECT f.start, f.end, f.featuretype, f.phase
             FROM features f JOIN parents p ON p.child=f.idx
             WHERE p.parent=?1 AND f.featuretype IN ({placeholders})
             ORDER BY f.end ASC, f.idx ASC"
        );
        let mut stmt = match self.conn.prepare(&sql) {
            Ok(s) => s,
            Err(_) => return Vec::new(),
        };
        let mut params: Vec<&dyn rusqlite::ToSql> = Vec::with_capacity(types.len() + 1);
        params.push(&parent);
        for t in types {
            params.push(t);
        }
        let rows = stmt.query_map(params.as_slice(), |row| {
            let phase: String = row.get(3)?;
            Ok(FeatureRegion {
                start: row.get(0)?,
                end: row.get(1)?,
                featuretype: row.get(2)?,
                phase: phase.parse::<i64>().unwrap_or(0),
            })
        });
        match rows {
            Ok(rows) => rows.filter_map(|r| r.ok()).collect(),
            Err(_) => Vec::new(),
        }
    }

    pub fn parents(&self, child_id: &str, type_filter: Option<&str>) -> Vec<GffFeature> {
        let sql = if type_filter.is_some() {
            "SELECT f.id,f.seqid,f.source,f.featuretype,f.start,f.end,f.strand,f.phase,f.attrs
             FROM features f
             JOIN parents p ON p.parent=f.id
             JOIN features c ON c.idx=p.child
             WHERE c.id=?1 AND f.featuretype=?2
             ORDER BY f.idx"
        } else {
            "SELECT f.id,f.seqid,f.source,f.featuretype,f.start,f.end,f.strand,f.phase,f.attrs
             FROM features f
             JOIN parents p ON p.parent=f.id
             JOIN features c ON c.idx=p.child
             WHERE c.id=?1
             ORDER BY f.idx"
        };
        let mut stmt = match self.conn.prepare(sql) {
            Ok(s) => s,
            Err(_) => return Vec::new(),
        };
        let iter = match type_filter {
            Some(t) => stmt.query_map(params![child_id, t], Self::row_to_feature),
            None => stmt.query_map(params![child_id], Self::row_to_feature),
        };
        match iter {
            Ok(rows) => rows.filter_map(|r| r.ok()).collect(),
            Err(_) => Vec::new(),
        }
    }

    /// `_get_transcript_biotype`: transcript `gene_biotype`, falling back to
    /// the parent gene, with the same accessions fallbacks as gffutils.
    pub fn transcript_biotype(&self, transcript_id: &str) -> String {
        let feature = self.get_with_fallback(transcript_id).or_else(|| {
            let base = transcript_id.split('.').next().unwrap_or(transcript_id);
            self.find_by_stripped_id(base, &["transcript", "mRNA"])
        });
        let Some(feature) = feature else {
            return String::new();
        };
        if let Some(v) = feature.attr("gene_biotype") {
            if !v.is_empty() {
                return v.to_string();
            }
        }
        for parent in self.parents(&feature.id, Some("gene")) {
            if let Some(v) = parent.attr("gene_biotype") {
                if !v.is_empty() {
                    return v.to_string();
                }
            }
        }
        String::new()
    }

    /// cBio's `LIKE 'rna-<bare>.%'` fallback.
    pub fn find_by_stripped_id(&self, base: &str, types: &[&str]) -> Option<GffFeature> {
        if types.is_empty() {
            return None;
        }
        let placeholders = std::iter::repeat_n("?", types.len())
            .collect::<Vec<_>>()
            .join(",");
        let sql = format!(
            "SELECT id,seqid,source,featuretype,start,end,strand,phase,attrs
             FROM features WHERE featuretype IN ({placeholders}) AND base_id = ?
             ORDER BY idx LIMIT 1"
        );
        let mut stmt = self.conn.prepare(&sql).ok()?;
        let mut params: Vec<&dyn rusqlite::ToSql> = Vec::with_capacity(types.len() + 1);
        for t in types {
            params.push(t);
        }
        params.push(&base);
        stmt.query_row(params.as_slice(), Self::row_to_feature)
            .optional()
            .ok()
            .flatten()
    }
}

/// In-memory transcript/exon/CDS index for the translation hot loop.
///
/// `GffDb` is a SQLite index; looking up one transcript per variant through it
/// dominates large ClinVar/VCF runs. This struct keeps only the transcript
/// metadata, exons and CDS regions, and can be shared by worker threads.
#[derive(Clone, Debug, Default)]
pub struct TranscriptFeatures {
    pub id: String,
    pub seqid: String,
    pub strand: String,
    pub exons: Vec<FeatureRegion>,
    pub cds: Vec<FeatureRegion>,
    pub biotype: String,
}

pub struct FeatureIndex {
    transcripts: Vec<TranscriptFeatures>,
    by_id: HashMap<String, usize>,
    /// Versionless ID (without `rna-`) to the first transcript, mirroring
    /// cBioPortal's `LIKE 'rna-<bare>.%'` fallback.
    by_base: HashMap<String, usize>,
}

fn attr_first(attrs: &HashMap<String, Vec<String>>, key: &str) -> Option<String> {
    attrs.get(key).and_then(|v| v.first()).cloned()
}

/// The first parent of a GTF/GFF3 row without building the attribute map.
fn first_parent(raw: &str, is_gff3: bool) -> Option<String> {
    if is_gff3 {
        for part in raw.split(';') {
            if let Some(value) = part.trim().strip_prefix("Parent=") {
                return value
                    .split(',')
                    .next()
                    .map(|v| v.trim().to_string())
                    .filter(|v| !v.is_empty());
            }
        }
        None
    } else {
        for part in raw.split(';') {
            let part = part.trim();
            if let Some(rest) = part.strip_prefix("transcript_id") {
                return Some(rest.trim().trim_matches('"').to_string());
            }
        }
        None
    }
}

impl FeatureIndex {
    pub fn from_path(path: &Path) -> Result<Self> {
        Self::from_path_filtered(path, None)
    }

    /// Build an index in one GTF/GFF3 pass.
    ///
    /// With a filter, only transcripts whose versionless ID is in `needed` are
    /// kept; annotated VCFs only reference a small subset of a GENCODE GTF.
    pub fn from_path_filtered(path: &Path, needed: Option<&HashSet<String>>) -> Result<Self> {
        use std::io::BufRead;
        let needed_bases: Option<HashSet<String>> = needed.map(|ids| {
            ids.iter()
                .map(|id| {
                    let bare = id.strip_prefix("rna-").unwrap_or(id);
                    bare.split('.').next().unwrap_or(bare).to_string()
                })
                .collect()
        });
        let wanted = |raw_id: &str| -> bool {
            let Some(bases) = needed_bases.as_ref() else {
                return true;
            };
            let bare = raw_id.strip_prefix("rna-").unwrap_or(raw_id);
            let base = bare.split('.').next().unwrap_or(bare);
            bases.contains(base)
        };

        let mut transcripts: Vec<TranscriptFeatures> = Vec::new();
        let mut by_id: HashMap<String, usize> = HashMap::new();
        let mut gene_biotype: HashMap<String, String> = HashMap::new();
        let mut gene_of: Vec<Option<String>> = Vec::new();
        let mut used_ids: HashMap<String, u32> = HashMap::new();
        // Children may precede their parent in GFF3; keep only wanted ones.
        let mut deferred: HashMap<String, (Vec<FeatureRegion>, Vec<FeatureRegion>)> =
            HashMap::new();

        let mut reader = open_maybe_gzip(path)?;
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let text = line.trim_end_matches(['\n', '\r']);
            if text.trim().is_empty() || text.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = text.split('\t').collect();
            if fields.len() < 9 {
                continue;
            }
            let ftype = fields[2];
            if ftype == "exon" || ftype == "CDS" || ftype == "stop_codon" {
                let Some(parent) = first_parent(fields[8], is_gff3_attributes(fields[8])) else {
                    continue;
                };
                let region = FeatureRegion {
                    start: fields[3].parse().unwrap_or(0),
                    end: fields[4].parse().unwrap_or(0),
                    featuretype: ftype.to_string(),
                    phase: fields[7].parse().unwrap_or(0),
                };
                if let Some(&ti) = by_id.get(&parent) {
                    if ftype == "exon" {
                        transcripts[ti].exons.push(region);
                    } else {
                        transcripts[ti].cds.push(region);
                    }
                } else if wanted(&parent) {
                    let entry = deferred.entry(parent).or_default();
                    if ftype == "exon" {
                        entry.0.push(region);
                    } else {
                        entry.1.push(region);
                    }
                }
                continue;
            }
            if ftype != "transcript"
                && ftype != "mRNA"
                && ftype != "primary_transcript"
                && ftype != "gene"
            {
                continue;
            }
            let attrs = parse_attributes(fields[8]);
            let gff3 = is_gff3_attributes(fields[8]);
            let (raw_id, parents) = if gff3 {
                gff3_parent_and_id(&attrs)
            } else {
                gtf_parent_and_id(ftype, &attrs)
            };
            let raw_id = raw_id.unwrap_or_else(|| format!("auto_{}", transcripts.len()));
            if ftype == "gene" {
                let count = used_ids.entry(raw_id.clone()).or_insert(0);
                let id = if *count == 0 {
                    raw_id
                } else {
                    format!("{raw_id}_{count}")
                };
                *count += 1;
                if let Some(b) = attr_first(&attrs, "gene_biotype") {
                    gene_biotype.insert(id, b);
                }
                continue;
            }
            if !wanted(&raw_id) {
                continue;
            }
            let count = used_ids.entry(raw_id.clone()).or_insert(0);
            let id = if *count == 0 {
                raw_id
            } else {
                format!("{raw_id}_{count}")
            };
            *count += 1;
            let biotype = attr_first(&attrs, "gene_biotype").unwrap_or_default();
            by_id.insert(id.clone(), transcripts.len());
            gene_of.push(parents.into_iter().next());
            transcripts.push(TranscriptFeatures {
                id,
                seqid: fields[0].to_string(),
                strand: fields[6].to_string(),
                exons: Vec::new(),
                cds: Vec::new(),
                biotype,
            });
        }
        for (parent, (exons, cds)) in deferred {
            if let Some(&ti) = by_id.get(&parent) {
                transcripts[ti].exons.extend(exons);
                transcripts[ti].cds.extend(cds);
            }
        }
        for (i, transcript) in transcripts.iter_mut().enumerate() {
            transcript.exons.sort_by_key(|f| f.end);
            transcript.cds.sort_by_key(|f| f.end);
            if transcript.biotype.is_empty() {
                if let Some(gene) = gene_of[i].as_ref() {
                    if let Some(b) = gene_biotype.get(gene) {
                        transcript.biotype = b.clone();
                    }
                }
            }
        }

        let mut index_by_id = HashMap::with_capacity(transcripts.len());
        let mut index_by_base = HashMap::with_capacity(transcripts.len());
        for (i, transcript) in transcripts.iter().enumerate() {
            index_by_id.insert(transcript.id.clone(), i);
            let bare = transcript.id.strip_prefix("rna-").unwrap_or(&transcript.id);
            let base = bare.split('.').next().unwrap_or(bare);
            index_by_base.entry(base.to_string()).or_insert(i);
        }
        Ok(Self {
            transcripts,
            by_id: index_by_id,
            by_base: index_by_base,
        })
    }

    pub fn get(&self, id: &str) -> Option<&TranscriptFeatures> {
        // Same fallback order as `GffDb::get_with_fallback`: exact id, bare
        // versionless id, then the `rna-`-prefixed forms used by GFF3.
        if let Some(&i) = self.by_id.get(id) {
            return Some(&self.transcripts[i]);
        }
        let bare = id.split('.').next().unwrap_or(id);
        if bare != id {
            if let Some(&i) = self.by_id.get(bare) {
                return Some(&self.transcripts[i]);
            }
        }
        if let Some(&i) = self.by_id.get(&format!("rna-{id}")) {
            return Some(&self.transcripts[i]);
        }
        self.by_id
            .get(&format!("rna-{bare}"))
            .map(|&i| &self.transcripts[i])
    }

    /// cBioPortal's versionless `rna-<bare>.%` fallback.
    pub fn find_by_stripped_id(&self, id: &str) -> Option<&TranscriptFeatures> {
        let bare = id.strip_prefix("rna-").unwrap_or(id);
        let base = bare.split('.').next().unwrap_or(bare);
        self.by_base.get(base).map(|&i| &self.transcripts[i])
    }

    pub fn transcript_biotype(&self, id: &str) -> String {
        self.get(id).map(|t| t.biotype.clone()).unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const GTF: &str = "\
22\tensembl\tgene\t100\t200\t.\t+\t.\tgene_id \"G1\"; gene_biotype \"protein_coding\";
22\tensembl\ttranscript\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; transcript_biotype \"protein_coding\";
22\tensembl\texon\t100\t120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
22\tensembl\texon\t180\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
22\tensembl\tCDS\t110\t200\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";
";

    const GFF3: &str = "\
NC_1\tsrc\tgene\t10\t100\t.\t+\t.\tID=gene-G;gene_biotype=protein_coding
NC_1\tsrc\tmRNA\t10\t100\t.\t+\t.\tID=rna-T.1;Parent=gene-G
NC_1\tsrc\tCDS\t15\t90\t.\t+\t0\tID=cds-P;Parent=rna-T.1
";

    #[test]
    fn gtf_index_children_and_biotype() {
        let db = GffDb::from_reader(Cursor::new(GTF.as_bytes())).unwrap();
        let tx = db.get_with_fallback("T1").unwrap();
        assert_eq!(tx.seqid, "22");
        assert_eq!(tx.strand, "+");
        assert_eq!(db.transcript_biotype("T1"), "protein_coding");
        let exons = db.children("T1", &["exon"]);
        assert_eq!(exons.len(), 2);
        assert_eq!(exons[0].start, 100);
        let cds = db.children("T1", &["CDS", "stop_codon"]);
        assert_eq!(cds.len(), 1);
        assert_eq!(cds[0].start, 110);
    }

    #[test]
    fn gff3_fallback_and_biotype_from_gene() {
        let db = GffDb::from_reader(Cursor::new(GFF3.as_bytes())).unwrap();
        assert!(db.get("T.1").is_none());
        assert!(db.get("rna-T.1").is_some());
        assert_eq!(db.transcript_biotype("T.1"), "protein_coding");
        let cds = db.children("rna-T.1", &["CDS"]);
        assert_eq!(cds.len(), 1);
        assert_eq!(cds[0].start, 15);
    }

    #[test]
    fn gtf_with_equals_in_value_is_still_gtf() {
        let gtf = "22\ts\tmRNA\t1\t9\t.\t+\t.\t\
                   gene_id \"G\"; transcript_id \"T\"; note \"a=b\"; \
                   gene_biotype \"protein_coding\";\n";
        let db = GffDb::from_reader(Cursor::new(gtf.as_bytes())).unwrap();
        assert!(db.get("T").is_some());
        assert_eq!(db.transcript_biotype("T"), "protein_coding");
    }

    #[test]
    fn duplicate_ids_are_suffixed() {
        let gtf = "1\ts\tCDS\t1\t9\t.\t+\t0\tgene_id \"G\"; transcript_id \"T\";\n\
                   1\ts\tCDS\t20\t29\t.\t+\t0\tgene_id \"G\"; transcript_id \"T\";\n";
        let db = GffDb::from_reader(Cursor::new(gtf.as_bytes())).unwrap();
        assert!(db.get("T").is_some());
        assert!(db.get("T_1").is_some());
    }

    #[test]
    fn matches_gffutils_on_testdata_gtf() {
        let src =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../rust/parity/testdata/test.gtf");
        let dir = tempfile::tempdir().unwrap();
        let copy = dir.path().join("test.gtf");
        std::fs::copy(&src, &copy).unwrap();
        let db = GffDb::open(&copy).unwrap();

        let tx = db.get_with_fallback("ENST00000252835").unwrap();
        assert_eq!(tx.seqid, "22");
        assert_eq!(tx.strand, "+");
        assert_eq!(tx.start, 15528159);
        assert_eq!(tx.end, 15529139);
        assert_eq!(db.transcript_biotype("ENST00000252835"), "protein_coding");
        assert_eq!(
            db.children("ENST00000252835", &["exon"]),
            vec![FeatureRegion {
                start: 15528159,
                end: 15529139,
                featuretype: "exon".to_string(),
                phase: 0,
            }]
        );
        assert_eq!(
            db.children("ENST00000252835", &["CDS", "stop_codon"]),
            vec![
                FeatureRegion {
                    start: 15528159,
                    end: 15529136,
                    featuretype: "CDS".to_string(),
                    phase: 0,
                },
                FeatureRegion {
                    start: 15529137,
                    end: 15529139,
                    featuretype: "stop_codon".to_string(),
                    phase: 0,
                }
            ]
        );

        let neg = db.get_with_fallback("ENST00000317361").unwrap();
        assert_eq!(neg.strand, "-");
        let cds = db.children("ENST00000317361", &["CDS", "stop_codon"]);
        assert_eq!(cds.len(), 7);
        assert_eq!(
            (cds[0].start, cds[0].end, cds[0].featuretype.as_str()),
            (17735580, 17735582, "stop_codon")
        );
    }

    #[test]
    fn feature_index_matches_gffdb() {
        let dir = tempfile::tempdir().unwrap();
        let gtf = dir.path().join("x.gtf");
        std::fs::write(&gtf, GTF).unwrap();
        let db = GffDb::open(&gtf).unwrap();
        let index = FeatureIndex::from_path(&gtf).unwrap();
        let tx = index.get("T1").unwrap();
        assert_eq!(tx.seqid, db.get("T1").unwrap().seqid);
        assert_eq!(tx.exons.len(), db.children("T1", &["exon"]).len());
        assert_eq!(
            tx.cds.len(),
            db.children("T1", &["CDS", "stop_codon"]).len()
        );
        assert_eq!(index.transcript_biotype("T1"), db.transcript_biotype("T1"));

        let gff3 = dir.path().join("x.gff3");
        std::fs::write(&gff3, GFF3).unwrap();
        let db = GffDb::open(&gff3).unwrap();
        let index = FeatureIndex::from_path(&gff3).unwrap();
        let tx = index.get("T.1").unwrap();
        assert_eq!(tx.seqid, "NC_1");
        assert_eq!(tx.cds.len(), db.children("rna-T.1", &["CDS"]).len());
        assert_eq!(index.transcript_biotype("T.1"), "protein_coding");

        let mut needed = HashSet::new();
        needed.insert("T1".to_string());
        let filtered = FeatureIndex::from_path_filtered(&gtf, Some(&needed)).unwrap();
        let full_index = FeatureIndex::from_path(&gtf).unwrap();
        let full = full_index.get("T1").unwrap();
        let only = filtered.get("T1").unwrap();
        assert_eq!(only.exons.len(), full.exons.len());
        assert_eq!(only.cds.len(), full.cds.len());
        assert_eq!(only.seqid, full.seqid);

        let mut absent = HashSet::new();
        absent.insert("T_MISSING".to_string());
        assert!(FeatureIndex::from_path_filtered(&gtf, Some(&absent))
            .unwrap()
            .get("T1")
            .is_none());
    }
}
