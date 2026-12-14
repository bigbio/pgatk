# Protein variation graph — schema v1

A graph is a directory of Parquet tables plus `metadata.json`. Coordinates in
`alterations` are **0-based half-open on the reference protein**. All identifiers
are stable across runs and cohorts.

## Tables

### `proteins.parquet`

| column | type | nullable | meaning |
|---|---|---|---|
| `protein_id` | UTF8 | no | graph-local backbone id |
| `accession` | UTF8 | no | source accession / transcript id |
| `gene` | UTF8 | yes | gene symbol/id when known |
| `transcript` | UTF8 | yes | transcript accession when known |
| `sequence` | UTF8 | no | reference protein sequence |
| `sequence_md5` | UTF8 | no | MD5 of `sequence` (hex) |

### `alterations.parquet`

| column | type | nullable | meaning |
|---|---|---|---|
| `alteration_id` | UTF8 | no | `md5(protein_id:sequence_md5:start:end:ref_aa:alt_aa)` |
| `protein_id` | UTF8 | no | backbone |
| `start` | UINT32 | no | 0-based inclusive start |
| `end` | UINT32 | no | 0-based exclusive end |
| `ref_aa` | UTF8 | no | reference amino acids in `[start,end)` |
| `alt_aa` | UTF8 | no | replacement amino acids |
| `kind` | UTF8 | no | `substitution`, `insertion`, `deletion`, `stop_gained`, `stop_lost`, `frameshift_or_inframe`, `complex`, `identity` (source claim leaves the protein unchanged) |
| `consequence` | UTF8 | yes | source consequence (CSQ/MC/…) |

### `origins.parquet` — one row per source record behind an alteration

| column | type | nullable |
|---|---|---|
| `alteration_id` | UTF8 | no |
| `ordinal` | UINT64 | no (source order; used by FASTA export) |
| `fasta_header` | UTF8 | no (full text after `>`, including description) |
| `assembly` | UTF8 | yes |
| `chrom` | UTF8 | yes |
| `pos` | UINT64 | yes |
| `ref_allele` | UTF8 | yes |
| `alt_allele` | UTF8 | yes |
| `transcript` | UTF8 | yes |
| `source_database` | UTF8 | yes (`ENSEMBL`, `gnomAD`, `ClinVar`, `COSMIC`, `cBioPortal`, `VCF`) |
| `source_version` | UTF8 | yes |
| `record_id` | UTF8 | yes (rsID / ClinVar / COSMIC / sample record) |
| `population_af` | FLOAT64 | yes |
| `clinical_significance` | UTF8 | yes |
| `evidence` | UTF8 | yes |

Many-to-one provenance is intentional: one alteration can have many origins.

### `samples.parquet`

| column | type | nullable |
|---|---|---|
| `sample_id` | UTF8 | no |
| `cohort` | UTF8 | yes |
| `ancestry` | UTF8 | yes |
| `metadata_json` | UTF8 | yes |

### `carriers.parquet`

| column | type | nullable | meaning |
|---|---|---|---|
| `alteration_id` | UTF8 | no | |
| `sample_id` | UTF8 | no | |
| `genotype` | UTF8 | yes | raw GT, e.g. `0|1` |
| `phase_set` | UTF8 | yes | VCF `PS` |
| `haplotype` | UINT8 | yes | 0/1/… when phased; null when unphased |

### `sites.parquet` — reserved for PTM sites (empty in v1)

| column | type | nullable |
|---|---|---|
| `protein_id` | UTF8 | no |
| `position` | UINT32 | no |
| `modification` | UTF8 | no |
| `source` | UTF8 | yes |
| `evidence` | UTF8 | yes |

## `metadata.json`

```json
{
  "schema_version": 1,
  "pgatk_version": "0.0.27",
  "reference_proteome_md5": "<md5 of sorted protein sequence md5s>",
  "assembly": "GRCh38",
  "annotation_release": "110",
  "settings": { }
}
```

## v1 scope

- One alteration per variant protein; combinations are not materialised in the
  graph.
- `carriers` is populated from VCF FORMAT/sample columns when present.
- `export-fasta` writes one entry per origin, ordered by `ordinal`, and
  reproduces the flat pgatk FASTA for the current test corpus.
- `export-fasta --max-alterations N` enumerates phased combinations from
  `carriers`; only non-overlapping edits on the same `(sample, phase_set,
  haplotype)` combine, and frameshift/stop-gain/stop-loss edits terminate the
  haplotype. `N` is capped at 8.
- `--report_ref_seq` is not yet compatible with `--graph-out`.
