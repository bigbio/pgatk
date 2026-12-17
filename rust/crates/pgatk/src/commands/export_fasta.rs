use std::path::Path;

use anyhow::Result;
use pgatk_graph::GraphReader;

use crate::cli::ExportFastaArgs;

pub fn run(args: ExportFastaArgs) -> Result<()> {
    let reader = GraphReader::open(Path::new(&args.graph))?;
    let combinations =
        reader.export_fasta_with_combinations(Path::new(&args.output), args.max_alterations)?;
    println!(
        "Exported {} FASTA entries from {} proteins / {} alterations / {} carriers / {} combinations",
        reader.origins.len() + combinations,
        reader.proteins.len(),
        reader.alterations.len(),
        reader.carriers.len(),
        combinations
    );
    Ok(())
}
