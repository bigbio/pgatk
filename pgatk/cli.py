#!/usr/bin/env python3

"""
This is the main tool that gives access to all commands and options provided by pgatk.

Generation and translation commands are implemented in Rust and dispatched
through the ``pgatk_python`` extension. Network downloaders and ``spectrumai``
remain Python.
"""
import sys
from importlib.metadata import version, PackageNotFoundError

import click

try:
    __version__ = version("pgatk")
except PackageNotFoundError:
    __version__ = "dev"

from pgatk.commands import cbioportal_downloader as cbioportal_downloader_cmd
from pgatk.commands import cosmic_downloader as cosmic_downloader_cmd
from pgatk.commands import ensembl_downloader as ensembl_downloader_cmd
from pgatk.commands import gencode_downloader as gencode_downloader_cmd
from pgatk.commands import gnomad_vcf_downloader as gnomad_vcf_downloader_cmd
from pgatk.commands import ncbi_downloader as ncbi_downloader_cmd
from pgatk.commands import validate_peptides as validate_peptides_cmd

CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])

# Commands implemented by the Rust core. They are listed in Click help and
# forwarded directly when `pgatk.cli:cli` is invoked programmatically; the
# console entry point dispatches them before Click sees the arguments.
_RUST_COMMAND_HELP = {
    "blast_get_position": "Blast peptides against a reference protein database to find variation sites.",
    "cbioportal-to-proteindb": "Translate cBioPortal mutation data into a protein database.",
    "clinvar-to-proteindb": "Generate a protein database from ClinVar VCF and RefSeq GFF3.",
    "cosmic-to-proteindb": "Translate COSMIC mutation data into a protein database.",
    "digest-mutant-protein": "Digest mutant proteins and filter against the canonical proteome.",
    "dnaseq-to-proteindb": "Generate peptides from DNA sequences.",
    "ensembl-check": "Check an ENSEMBL protein database for stop codons and gaps.",
    "export-fasta": "Export a FASTA database from a protein variation graph.",
    "generate-decoy": "Create decoy protein sequences.",
    "map-peptide2genome": "Map peptides to genomic coordinates (GFF3 output).",
    "threeframe-translation": "Perform three-frame translation.",
    "vcf-to-proteindb": "Generate peptides from DNA variants in VCF files.",
}
_RUST_COMMANDS = set(_RUST_COMMAND_HELP)


class _RustCommand(click.Command):
    """A Click command that forwards its arguments to the Rust CLI."""

    def __init__(self, name: str, help_text: str) -> None:
        super().__init__(
            name,
            help=help_text,
            add_help_option=False,
            context_settings={
                "ignore_unknown_options": True,
                "allow_extra_args": True,
            },
        )

    def invoke(self, ctx):
        argv = [self.name, *ctx.args]
        try:
            import pgatk_python
        except ImportError as exc:
            raise click.ClickException(
                "generation commands require the Rust extension. "
                "Install a pgatk-python wheel or run `maturin develop --release` "
                "in rust/crates/pgatk-python."
            ) from exc
        try:
            pgatk_python.run_command(argv)
        except ValueError as exc:
            # Rust prints help/version text and returns success itself; a
            # ValueError here is a real parse error.
            raise click.ClickException(str(exc)) from exc


@click.group(context_settings=CONTEXT_SETTINGS)
@click.version_option(version=__version__)
def cli():
    """ProteoGenomics Analysis Toolkit.

    Data-generation commands run through the Rust core; downloaders and
    spectrumai are implemented in Python. Run `pgatk COMMAND -h` for
    command-specific options.
    """


# Python implementation: downloaders + spectrumai.
cli.add_command(cbioportal_downloader_cmd.cbioportal_downloader)
cli.add_command(cosmic_downloader_cmd.cosmic_downloader)
cli.add_command(ensembl_downloader_cmd.ensembl_downloader)
cli.add_command(gencode_downloader_cmd.gencode_downloader)
cli.add_command(gnomad_vcf_downloader_cmd.gnomad_vcf_downloader)
cli.add_command(ncbi_downloader_cmd.ncbi_downloader)
cli.add_command(validate_peptides_cmd.spectrumai)

# Rust implementation: generation, translation, post-processing.
for _name, _help in _RUST_COMMAND_HELP.items():
    cli.add_command(_RustCommand(_name, _help))


def main():
    """Console entry point.

    Data-generation commands are dispatched to the Rust core through the
    ``pgatk_python`` PyO3 extension before Click parses the arguments.
    Network downloaders and ``spectrumai`` use the Python implementations.
    """
    if len(sys.argv) > 1 and sys.argv[1] in _RUST_COMMANDS:
        try:
            import pgatk_python
        except ImportError as exc:
            print(
                "Error: generation commands require the Rust extension. "
                "Install a pgatk-python wheel or run `maturin develop --release` "
                "in rust/crates/pgatk-python.",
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
