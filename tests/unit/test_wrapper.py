"""Dry runs of the test wrapper under Snakemake."""

import shutil
import subprocess

import pytest
import yaml
from conftest import REPO

SNAKEMAKE = shutil.which("snakemake")
pytestmark = pytest.mark.skipif(not SNAKEMAKE, reason="snakemake is not on PATH")


def dry_run(*extra):
    return subprocess.run(
        [SNAKEMAKE, "-s", "workflows/test.smk", "-n", "-p", "--forceall", *extra],
        cwd=REPO,
        capture_output=True,
        text=True,
    )


def test_dry_run_plans_the_fixture():
    done = dry_run()
    assert done.returncode == 0, done.stderr[-2000:]


def test_merge_rule_does_not_match_a_table_of_one_library():
    # The two featureCounts rules write names with the same ending. A merge rule
    # that matched {library_id}.{ref_name} as an experiment failed in a run.
    table = (
        "tests/full/rnaseq/counts/SRR896663.GRCh38_chr22_slice.star.featurecounts.tsv"
    )
    done = dry_run("--allowed-rules", "rnaseq_merge_featurecounts", "--", table)
    assert "KeyError" not in done.stdout + done.stderr


def test_library_id_with_a_dot_reaches_the_merge_and_tximport(tmp_path):
    sheet = (
        (REPO / "config" / "samples_test.tsv")
        .read_text()
        .replace("SRR896663\t", "SRR896663.1\t")
    )
    (tmp_path / "samples.tsv").write_text(sheet)
    cfg = yaml.safe_load((REPO / "config" / "test.yaml").read_text())
    cfg["sample-tsv-path"] = str(tmp_path / "samples.tsv")
    exp = cfg["de-map"]["uhrr_vs_hbrr"]
    exp["libs"] = ["SRR896663.1" if lib == "SRR896663" else lib for lib in exp["libs"]]
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(cfg))
    done = dry_run("--configfile", str(tmp_path / "config.yaml"))
    assert done.returncode == 0, done.stderr[-2000:]
    assert done.stdout.count("--library-ids SRR896663.1 SRR896679 ") == 2
