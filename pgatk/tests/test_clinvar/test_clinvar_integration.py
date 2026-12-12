"""CLI smoke tests for the retained Python downloader commands."""

from click.testing import CliRunner

from pgatk.cli import cli


def test_ncbi_downloader_help():
    runner = CliRunner()
    result = runner.invoke(cli, ["ncbi-downloader", "--help"])
    assert result.exit_code == 0
    assert "--output-dir" in result.output
    assert "--force" in result.output
