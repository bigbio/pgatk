#!/usr/bin/env python3

"""
This is the main tool that give access to all commands and options provided by the pgatk

@author ypriverol

"""
import os
import sys

import click
from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("pgatk")
except PackageNotFoundError:
    __version__ = "dev"

from pgatk.commands import ensembl_downloader as ensembl_downloader_cmd
from pgatk.commands import ensembl_database as ensembl_database_cmd
from pgatk.commands import cosmic_downloader as cosmic_downloader_cmd
from pgatk.commands import cbioportal_downloader as cbioportal_downloader_cmd
from pgatk.commands import cosmic_to_proteindb as cosmic_to_proteindb_cmd
from pgatk.commands import cbioportal_to_proteindb as cbioportal_to_proteindb_cmd
from pgatk.commands import threeframe_translation as threeframe_translation_cmd
from pgatk.commands import vcf_to_proteindb as vcf_to_proteindb_cmd
from pgatk.commands import dnaseq_to_proteindb as dnase_to_proteindb_cmd
from pgatk.commands import proteindb_decoy as proteindb_decoy_cmd
from pgatk.commands import validate_peptides as validate_peptides_cmd
from pgatk.commands import blast_get_position as blast_get_position_cmd
from pgatk.commands import digest_mutant_protein as digest_mutant_protein_cmd
from pgatk.commands import map_peptide2genome as map_peptide2genome_cmd
from pgatk.commands import clinvar_to_proteindb as clinvar_to_proteindb_cmd
from pgatk.commands import ncbi_downloader as ncbi_downloader_cmd
from pgatk.commands import gencode_downloader as gencode_downloader_cmd
from pgatk.commands import gnomad_vcf_downloader as gnomad_vcf_downloader_cmd
CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])


# Cli returns command line requests
@click.group(context_settings=CONTEXT_SETTINGS)
@click.version_option(version=__version__)
def cli():
    """
  This is the main tool that give access to all commands and options provided by the pgatk
  """


cli.add_command(ensembl_downloader_cmd.ensembl_downloader)
cli.add_command(ensembl_database_cmd.ensembl_check)
cli.add_command(cbioportal_downloader_cmd.cbioportal_downloader)
cli.add_command(cosmic_downloader_cmd.cosmic_downloader)
cli.add_command(cosmic_to_proteindb_cmd.cosmic_to_proteindb)
cli.add_command(cbioportal_to_proteindb_cmd.cbioportal_to_proteindb)
cli.add_command(threeframe_translation_cmd.threeframe_translation)
cli.add_command(vcf_to_proteindb_cmd.vcf_to_proteindb)
cli.add_command(dnase_to_proteindb_cmd.dnaseq_to_proteindb)
cli.add_command(proteindb_decoy_cmd.generate_database)
cli.add_command(validate_peptides_cmd.spectrumai)
cli.add_command(blast_get_position_cmd.blast_get_position)
cli.add_command(digest_mutant_protein_cmd.digest_mutant_protein)
cli.add_command(map_peptide2genome_cmd.map_peptide2genome)
cli.add_command(clinvar_to_proteindb_cmd.clinvar_to_proteindb)
cli.add_command(ncbi_downloader_cmd.ncbi_downloader)
cli.add_command(gencode_downloader_cmd.gencode_downloader)
cli.add_command(gnomad_vcf_downloader_cmd.gnomad_vcf_downloader)


_RUST_COMMANDS = {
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
}


def main():
    """Entry point.

    Data-generation commands are dispatched to the Rust core through the
    ``pgatk_python`` PyO3 extension. Network downloaders and ``spectrumai``
    stay on the Python implementation.

    ``PGATK_USE_PYTHON=1`` forces the legacy Python path; the parity harness
    uses it to generate golden outputs from the Python oracle.
    """
    if len(sys.argv) > 1 and sys.argv[1] in _RUST_COMMANDS:
        if os.environ.get("PGATK_USE_PYTHON") == "1":
            cli()
            return
        try:
            import pgatk_python
        except ImportError as exc:
            print(
                "Error: the pgatk_python Rust extension is required for "
                "generation commands. Install it with "
                "`maturin develop --release` (or build the pgatk-python wheel), "
                "or set PGATK_USE_PYTHON=1 for the legacy Python implementation.",
                file=sys.stderr,
            )
            raise SystemExit(1) from exc
        try:
            pgatk_python.run_command(sys.argv[1:])
            return
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            raise SystemExit(2) from exc
        except Exception as exc:  # noqa: BLE001 - surface Rust errors
            print(f"Error: {exc}", file=sys.stderr)
            raise SystemExit(1) from exc
    cli()


if __name__ == "__main__":
    main()

