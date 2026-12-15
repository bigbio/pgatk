import os
import shutil
from pathlib import Path

import pgatk_python as pg


ROOT = Path(__file__).resolve().parents[4]
TESTDATA = ROOT / "pgatk" / "testdata"
CONFIG = ROOT / "pgatk" / "config"


def test_translate_and_cleave():
    assert pg.translate("ATGAAATTT", 1, False) == "MKF"
    assert sorted(pg.cleave("AKAKBK", "Trypsin", 0, 0)) == ["AK", "BK"]


def test_graph_builder_roundtrip(tmp_path):
    builder = pg.GraphBuilder()
    first = builder.add_variant(
        "P1", "P1", "MPEPTIDEK", "APEPTIDEK", "v1", consequence="missense_variant"
    )
    second = builder.add_variant(
        "P1", "P1", "MPEPTIDEK", "MPEPTIDER", "v2", consequence="missense_variant"
    )
    builder.add_sample("S1")
    builder.add_carrier(first, "S1", "1|1", "ps1", 0)
    builder.add_carrier(second, "S1", "1|1", "ps1", 0)
    graph = tmp_path / "graph"
    builder.write(str(graph), settings_json='{"command": "test"}')

    info = pg.graph_info(str(graph), 2)
    assert info["proteins"] == 1
    assert info["alterations"] == 2
    assert info["carriers"] == 2
    assert info["combinations"] == 1

    output = tmp_path / "out.fa"
    assert pg.export_fasta(str(graph), str(output), 2) == 1
    text = output.read_text()
    assert text.count(">") == 3
    assert "APEPTIDER" in text


def test_run_command_vcf(tmp_path):
    for name in ("test.vcf", "test.fa", "test.gtf"):
        shutil.copy(TESTDATA / name, tmp_path / name)
    shutil.copy(CONFIG / "ensembl_config.yaml", tmp_path / "ensembl_config.yaml")
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        rc = pg.run_command(
            [
                "vcf-to-proteindb",
                "--config_file",
                "ensembl_config.yaml",
                "--vcf",
                "test.vcf",
                "--input_fasta",
                "test.fa",
                "--gene_annotations_gtf",
                "test.gtf",
                "--protein_prefix",
                "ensvar",
                "--af_field",
                "MAF",
                "--output_proteindb",
                "out.fa",
                "--annotation_field_name",
                "CSQ",
                "--biotype_str",
                "feature_type",
                "--include_biotypes",
                "mRNA,ncRNA",
                "--graph-out",
                "graph",
            ]
        )
        assert rc == 0
        assert pg.export_fasta("graph", "exported.fa", 1) == 0
        assert Path("out.fa").read_bytes() == Path("exported.fa").read_bytes()
    finally:
        os.chdir(old)


def test_run_command_spectrumai(tmp_path):
    fixture = ROOT / "rust" / "parity" / "fixtures" / "spectrumai"
    shutil.copy(fixture / "mini.mzML", tmp_path / "mini.mzML")
    shutil.copy(fixture / "psms.csv", tmp_path / "psms.csv")
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        rc = pg.run_command(
            [
                "spectrumai",
                "-p",
                ".",
                "-i",
                "psms.csv",
                "-o",
                "spectrumai.tsv",
                "-n",
                "1",
            ]
        )
        assert rc == 0
        expected = (
            ROOT
            / "rust"
            / "parity"
            / "golden"
            / "spectrumai"
            / "files"
            / "spectrumai.tsv"
        )
        assert (tmp_path / "spectrumai.tsv").read_bytes() == expected.read_bytes()
    finally:
        os.chdir(old)
