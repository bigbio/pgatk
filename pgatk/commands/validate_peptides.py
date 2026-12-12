import logging

import click

log = logging.getLogger(__name__)


@click.command('spectrumai',
               short_help='Command to inspect MS2 spectra of single-subsititution peptide identifications')
@click.option('-c', '--config_file', help='Configuration file for the validate peptides pipeline')
@click.option('-p', '--mzml_path', help='The mzml file path.You only need to use either mzml_path or mzml_files')
@click.option('-f', '--mzml_files', help='The mzml files. Different files are separated by ","')
@click.option('-i', '--infile_name', help='Variant peptide PSMs table', required=True)
@click.option('-o', '--outfile_name', help='Output file for the results', required=True)
@click.option('-ion', '--ions_tolerance', help='MS2 fragment ions mass accuracy')
@click.option('-n', '--number_of_processes', help='Used to specify the number of processes. Default is 40.')
@click.option('-r', '--relative', help='When using ppm as ions_tolerance (not Da), it needs to be turned on',
              is_flag=True)
@click.option('-m', '--mztab',
              help='If the tsv was obtained from mzTab, please enable this option. Default to tsv obtained from parquet',
              is_flag=True)
@click.pass_context
def spectrumai(ctx, config_file, mzml_path, mzml_files, infile_name, outfile_name, ions_tolerance,
               number_of_processes, relative, mztab):
    from pgatk.config.registry import load_config
    from pgatk.proteogenomics.spectrumai import SpectrumAIService

    config_data = load_config("ensembl_config", config_file)

    if not (mzml_path or mzml_files):
        raise click.UsageError("Either --mzml_path or --mzml_files is required.")

    pipeline_arguments = {}

    if mzml_path is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_MZML_PATH] = mzml_path
    if mzml_files is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_MZML_FILES] = mzml_files
    if ions_tolerance is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_IONS_TOLERANCE] = ions_tolerance
    if number_of_processes is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_NUMBER_OF_PROCESSES] = number_of_processes
    if relative is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_RELATIVE] = relative
    if mztab is not None:
        pipeline_arguments[SpectrumAIService.CONFIG_MZTAB] = mztab

    validate_peptides_service = SpectrumAIService(config_data, pipeline_arguments)
    validate_peptides_service.validate(infile_name, outfile_name)
