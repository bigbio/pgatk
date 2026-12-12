use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::read_fasta;
use pgatk_core::logging;
use pgatk_core::translate::translate;
use serde_yaml::Value;

use crate::cli::ThreeframeTranslationArgs;
use crate::commands::ensembl_common::EnsemblParams;

pub fn run(args: ThreeframeTranslationArgs) -> Result<()> {
    let mut pipeline = HashMap::new();
    if let Some(t) = args.translation_table {
        pipeline.insert("translation_table".to_string(), Value::from(t));
    }
    if let Some(o) = args.output {
        pipeline.insert("proteindb_output_file".to_string(), Value::from(o));
    }
    let params = EnsemblParams::new(args.config_file.as_deref(), pipeline)?;
    let table = params.translation_table();
    let out_path = params.output();

    let records = read_fasta(Path::new(&args.input_fasta))?;
    let mut out = BufWriter::new(File::create(&out_path)?);
    for record in records {
        if record.id.is_empty() {
            logging::warning(&format!("skip entries without id {}", record.description));
            continue;
        }
        let rf1 = translate(&record.sequence, table, false)?;
        let start2 = record.sequence.len().min(1);
        let rf2 = translate(&record.sequence[start2..], table, false)?;
        let start3 = record.sequence.len().min(2);
        let rf3 = translate(&record.sequence[start3..], table, false)?;
        writeln!(out, ">{}_RF1\n{}", record.id, rf1)?;
        writeln!(out, ">{}_RF2\n{}", record.id, rf2)?;
        writeln!(out, ">{}_RF3\n{}", record.id, rf3)?;
    }
    out.flush()?;
    Ok(())
}
