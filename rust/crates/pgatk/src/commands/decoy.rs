use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{bail, Result};
use indexmap::{IndexMap, IndexSet};
use pgatk_core::config::{self, as_bool, as_i64, as_string, Params};
use pgatk_core::fasta::{read_fasta, read_simple_fasta};
use pgatk_core::logging;
use pgatk_core::proteomics::{cleave, enzyme, revswitch};
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::SeedableRng;
use serde_yaml::Value;

use crate::cli::{DecoyMethod, GenerateDecoyArgs};

struct DecoyConfig {
    output: String,
    decoy_prefix: String,
    enzyme: String,
    min_peptide_length: usize,
    max_missed_cleavages: usize,
    max_iterations: usize,
    do_not_shuffle: bool,
    do_not_switch: bool,
    no_isobaric: bool,
    keep_target_hits: bool,
    memory_save: bool,
    temp_file: String,
}

fn shuffle_peptide(peptide: &str, rng: &mut StdRng) -> String {
    let chars: Vec<char> = peptide.chars().collect();
    if chars.is_empty() {
        return String::new();
    }
    let last = *chars.last().unwrap();
    let mut body: Vec<char> = chars[..chars.len() - 1].to_vec();
    body.shuffle(rng);
    let mut out: String = body.into_iter().collect();
    out.push(last);
    out
}

fn with_suffix_empty(path: &str) -> String {
    let p = Path::new(path);
    let Some(name) = p.file_name().and_then(|s| s.to_str()) else {
        return path.to_string();
    };
    let stem = match name.rfind('.') {
        Some(i) if i > 0 => &name[..i],
        _ => name,
    };
    match p.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => {
            parent.join(stem).to_string_lossy().into_owned()
        }
        _ => stem.to_string(),
    }
}

pub fn run(args: GenerateDecoyArgs) -> Result<()> {
    let yaml = config::load_config("protein_decoy", args.config_file.as_deref().map(Path::new))?;
    let mut pipeline = HashMap::new();
    if let Some(v) = args.output_database {
        pipeline.insert("output".to_string(), Value::from(v));
    }
    if let Some(v) = args.decoy_prefix {
        pipeline.insert("decoy_prefix".to_string(), Value::from(v));
    }
    if let Some(v) = args.max_missed_cleavages {
        pipeline.insert("max_missed_cleavages".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.min_peptide_length {
        pipeline.insert("min_peptide_length".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.max_peptide_length {
        pipeline.insert("max_peptide_length".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.max_iterations {
        pipeline.insert("max_iterations".to_string(), Value::from(v as i64));
    }
    if let Some(v) = args.temp_file {
        pipeline.insert("temp_file".to_string(), Value::from(v));
    }
    pipeline.insert("enzyme".to_string(), Value::from(args.enzyme.clone()));
    pipeline.insert(
        "cleavage_position".to_string(),
        Value::from(args.cleavage_position.clone()),
    );
    pipeline.insert(
        "do_not_shuffle".to_string(),
        Value::from(args.do_not_shuffle),
    );
    pipeline.insert("do_not_switch".to_string(), Value::from(args.do_not_switch));
    pipeline.insert("no_isobaric".to_string(), Value::from(args.no_isobaric));
    pipeline.insert(
        "keep_target_hits".to_string(),
        Value::from(args.keep_target_hits),
    );
    pipeline.insert("memory_save".to_string(), Value::from(args.memory_save));

    let params = Params::new("proteindb_decoy", yaml, pipeline);
    let cfg = DecoyConfig {
        output: as_string(&params.get_value("output", Value::from("protein-decoy.fa")))
            .unwrap_or_else(|| "protein-decoy.fa".to_string()),
        decoy_prefix: as_string(&params.get_value("decoy_prefix", Value::from("DECOY_")))
            .unwrap_or_else(|| "DECOY_".to_string()),
        enzyme: as_string(&params.get_value("enzyme", Value::from("Trypsin")))
            .unwrap_or_else(|| "Trypsin".to_string()),
        min_peptide_length: as_i64(&params.get_value("min_peptide_length", Value::from(6)))
            .unwrap_or(6)
            .max(0) as usize,
        max_missed_cleavages: as_i64(&params.get_value("max_missed_cleavages", Value::from(0)))
            .unwrap_or(0)
            .max(0) as usize,
        max_iterations: as_i64(&params.get_value("max_iterations", Value::from(100)))
            .unwrap_or(100)
            .max(0) as usize,
        do_not_shuffle: as_bool(&params.get_value("do_not_shuffle", Value::from(false)))
            .unwrap_or(false),
        do_not_switch: as_bool(&params.get_value("do_not_switch", Value::from(false)))
            .unwrap_or(false),
        no_isobaric: as_bool(&params.get_value("no_isobaric", Value::from(false))).unwrap_or(false),
        keep_target_hits: as_bool(&params.get_value("keep_target_hits", Value::from(false)))
            .unwrap_or(false),
        memory_save: as_bool(&params.get_value("memory_save", Value::from(false))).unwrap_or(false),
        temp_file: as_string(&params.get_value("temp_file", Value::from("tmp.fa")))
            .unwrap_or_else(|| "tmp.fa".to_string()),
    };

    let method = match args.method {
        Some(DecoyMethod::ProteinReverse) => "protein-reverse",
        Some(DecoyMethod::ProteinShuffle) => "protein-shuffle",
        Some(DecoyMethod::Decoypyrat) => "decoypyrat",
        Some(DecoyMethod::Pgdbdeep) => "pgdbdeep",
        None => {
            let configured = as_string(&params.get_value("method", Value::from("decoypyrat")))
                .unwrap_or_else(|| "decoypyrat".to_string());
            match configured.as_str() {
                "protein-reverse" => "protein-reverse",
                "protein-shuffle" => "protein-shuffle",
                "decoypyrat" => "decoypyrat",
                "pgdbdeep" => "pgdbdeep",
                other => bail!("The following method {other} is not supported by the library"),
            }
        }
    };

    let mut rng = match args.seed {
        Some(seed) => StdRng::seed_from_u64(seed),
        None => StdRng::from_entropy(),
    };

    match method {
        "protein-reverse" => protein_reverse(&args.input_database, &cfg),
        "protein-shuffle" => protein_shuffle(&args.input_database, &cfg, &mut rng),
        "decoypyrat" => generate_decoypyrat(&args.input_database, &cfg, &mut rng),
        "pgdbdeep" => generate_pgdbdeep(&args.input_database, &cfg, &mut rng),
        _ => unreachable!(),
    }
}

fn protein_reverse(input: &str, cfg: &DecoyConfig) -> Result<()> {
    let records = read_fasta(Path::new(input))?;
    let mut out = BufWriter::new(File::create(&cfg.output)?);
    for record in &records {
        let seq = String::from_utf8_lossy(&record.sequence);
        writeln!(out, ">{} {}", record.id, record.description)?;
        writeln!(out, "{seq}")?;
        writeln!(out, ">{}{}", cfg.decoy_prefix, record.id)?;
        let decoy: String = seq.chars().rev().collect();
        writeln!(out, "{decoy}")?;
    }
    out.flush()?;
    logging::info(&format!("proteins: {}", records.len()));
    Ok(())
}

fn protein_shuffle(input: &str, cfg: &DecoyConfig, rng: &mut StdRng) -> Result<()> {
    let records = read_fasta(Path::new(input))?;
    let mut out = BufWriter::new(File::create(&cfg.output)?);
    for record in &records {
        let seq = String::from_utf8_lossy(&record.sequence).into_owned();
        writeln!(out, ">{} {}", record.id, record.description)?;
        writeln!(out, "{seq}")?;
        writeln!(out, ">{}{}", cfg.decoy_prefix, record.id)?;
        let mut chars: Vec<char> = seq.chars().collect();
        chars.shuffle(rng);
        let decoy: String = chars.into_iter().collect();
        writeln!(out, "{decoy}")?;
    }
    out.flush()?;
    Ok(())
}

fn generate_decoypyrat(input: &str, cfg: &DecoyConfig, rng: &mut StdRng) -> Result<()> {
    let (_, sites) =
        enzyme(&cfg.enzyme).ok_or_else(|| anyhow::anyhow!("unsupported enzyme: {}", cfg.enzyme))?;
    let mut upeps: IndexSet<String> = IndexSet::new();
    let mut dpeps: IndexSet<String> = IndexSet::new();
    let mut dcount = 0usize;

    let records = read_simple_fasta(Path::new(input))?;
    {
        let mut out = BufWriter::new(File::create(&cfg.temp_file)?);
        for (description, raw_seq) in &records {
            dcount += 1;
            let mut seq = raw_seq.clone();
            if !cfg.no_isobaric {
                seq = seq.replace('I', "L");
            }
            for p in cleave(&seq, &cfg.enzyme, 0, cfg.min_peptide_length)? {
                upeps.insert(p);
            }
            let decoyseq = revswitch(&seq, cfg.do_not_switch, sites);
            if !cfg.memory_save {
                for p in cleave(&decoyseq, &cfg.enzyme, 0, cfg.min_peptide_length)? {
                    dpeps.insert(p);
                }
            }
            writeln!(out, ">{}{}", cfg.decoy_prefix, description)?;
            writeln!(out, "{decoyseq}")?;
        }
        out.flush()?;
    }

    let non_decoys: IndexSet<String> = if cfg.memory_save {
        let text = std::fs::read_to_string(&cfg.temp_file)?;
        let mut set = IndexSet::new();
        for line in text.lines() {
            if line.starts_with('>') {
                continue;
            }
            for p in cleave(line, &cfg.enzyme, 0, cfg.min_peptide_length)? {
                if upeps.contains(&p) {
                    set.insert(p);
                }
            }
        }
        set
    } else {
        upeps.intersection(&dpeps).cloned().collect()
    };
    logging::info(&format!("proteins: {dcount}"));
    logging::info(&format!("target peptides: {}", upeps.len()));
    logging::info(&format!("#intersection: {}", non_decoys.len()));

    if !non_decoys.is_empty() && !cfg.do_not_shuffle {
        let mut alternatives: IndexMap<String, String> = IndexMap::new();
        let mut no_alternative: Vec<String> = Vec::new();
        for dpep in &non_decoys {
            let mut i = 0usize;
            let mut a_pep = dpep.clone();
            while upeps.contains(&a_pep) && i < cfg.max_iterations {
                i += 1;
                a_pep = shuffle_peptide(dpep, rng);
                if &a_pep == dpep {
                    i = cfg.max_iterations;
                }
            }
            if i == cfg.max_iterations {
                no_alternative.push(dpep.clone());
            } else {
                alternatives.insert(dpep.clone(), a_pep);
            }
        }
        logging::info(&format!(
            "{} have no alternative peptide",
            no_alternative.len()
        ));

        let mut out = BufWriter::new(File::create(&cfg.output)?);
        for (description, seq) in &records {
            writeln!(out, ">{description}")?;
            writeln!(out, "{seq}")?;
        }
        let temp_text = std::fs::read_to_string(&cfg.temp_file)?;
        for raw in temp_text.lines() {
            let mut line = raw.to_string();
            if !line.starts_with('>') {
                let peps: Vec<String> = cleave(&line, &cfg.enzyme, 0, cfg.min_peptide_length)?
                    .into_iter()
                    .collect();
                for p in peps {
                    if let Some(alt) = alternatives.get(&p) {
                        line = line.replace(&p, alt);
                    }
                }
            }
            writeln!(out, "{line}")?;
        }
        out.flush()?;
        std::fs::remove_file(&cfg.temp_file).ok();
    } else {
        std::fs::rename(&cfg.temp_file, &cfg.output)?;
    }
    Ok(())
}

fn generate_pgdbdeep(input: &str, cfg: &DecoyConfig, rng: &mut StdRng) -> Result<()> {
    let (_, sites) =
        enzyme(&cfg.enzyme).ok_or_else(|| anyhow::anyhow!("unsupported enzyme: {}", cfg.enzyme))?;

    let records = read_fasta(Path::new(input))?;
    let mut upeps: IndexSet<String> = IndexSet::new();
    for record in &records {
        let seq = String::from_utf8_lossy(&record.sequence);
        if !cfg.no_isobaric {
            let seq = seq.replace('I', "L");
            for p in cleave(
                &seq,
                &cfg.enzyme,
                cfg.max_missed_cleavages,
                cfg.min_peptide_length,
            )? {
                upeps.insert(p);
            }
        }
    }

    let mut out = BufWriter::new(File::create(&cfg.output)?);
    let mut decoys: Vec<String> = Vec::new();
    let mut no_alternative: IndexSet<String> = IndexSet::new();
    let mut targets: Vec<String> = Vec::new();

    for record in &records {
        let protseq = String::from_utf8_lossy(&record.sequence).into_owned();
        targets.push(protseq.clone());
        writeln!(out, ">{} {}", record.id, record.description)?;
        writeln!(out, "{protseq}")?;

        let mut revprotseq: Vec<String> = Vec::new();
        for segment in protseq.split('*') {
            if segment.is_empty() {
                continue;
            }
            let mut segment = segment.to_string();
            if !cfg.no_isobaric {
                segment = segment.replace('I', "L");
            }
            let decoyseq = revswitch(&segment, cfg.do_not_switch, sites);
            let decoy_peps = cleave(&decoyseq, &cfg.enzyme, 0, 0)?;
            let mut checked: Vec<String> = Vec::new();
            for decoy_pep in &decoy_peps {
                if decoy_pep.len() < cfg.min_peptide_length {
                    checked.push(decoy_pep.clone());
                    continue;
                }
                if !upeps.contains(decoy_pep) {
                    checked.push(decoy_pep.clone());
                    continue;
                }
                let mut a_pep = String::new();
                if !cfg.do_not_shuffle && !no_alternative.contains(decoy_pep) {
                    a_pep = decoy_pep.clone();
                    let mut i = 0usize;
                    while upeps.contains(&a_pep) && i < cfg.max_iterations {
                        i += 1;
                        a_pep = shuffle_peptide(&a_pep, rng);
                        if a_pep == *decoy_pep {
                            i = cfg.max_iterations;
                        }
                        if i == cfg.max_iterations {
                            no_alternative.insert(decoy_pep.clone());
                            a_pep.clear();
                        }
                    }
                }
                if !a_pep.is_empty() {
                    checked.push(a_pep);
                } else if cfg.keep_target_hits {
                    checked.push(decoy_pep.clone());
                }
            }
            if !checked.is_empty() {
                revprotseq.push(checked.concat());
            }
        }
        let decoy_seq = revprotseq.join("*");
        writeln!(
            out,
            ">{}{} {}",
            cfg.decoy_prefix, record.id, record.description
        )?;
        writeln!(out, "{decoy_seq}")?;
        decoys.push(decoy_seq);
    }
    out.flush()?;

    let output_base = with_suffix_empty(&cfg.output);
    let mut noalt = BufWriter::new(File::create(format!("{output_base}_noAlternative.fa"))?);
    let joined: Vec<&str> = no_alternative.iter().map(String::as_str).collect();
    writeln!(noalt, "{}", joined.join("\n"))?;
    noalt.flush()?;

    logging::info(&format!(
        "Number of skipped tryptic peptides in decoy db (no alternatives): {}",
        no_alternative.len()
    ));
    logging::info(&format!(
        "Total number of amino acids in target and decoy databases: {} {}",
        targets.concat().len(),
        decoys.concat().len()
    ));
    Ok(())
}
