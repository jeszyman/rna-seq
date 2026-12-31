"""The exploratory and differential expression scripts on a simulated count matrix.

The matrix has 300 genes and six libraries, three per group. Genes g000 to g029
are eight times higher in the test group and genes g030 to g059 are eight times
lower, so the sign of each fold change is known.
"""

import subprocess

import numpy as np
import pandas as pd
import pytest
from conftest import REPO, RSCRIPT, needs_r

pytestmark = needs_r

LIBS = ["N-1", "N-2", "N-3", "7T", "8T", "9T"]
GROUP = dict(zip(LIBS, ["ctrl"] * 3 + ["trt"] * 3))
TOOLS = ["deseq2", "edger", "limma"]


def write_counts(path):
    rng = np.random.default_rng(1)
    base = rng.uniform(50, 500, size=300)
    fold = np.ones(300)
    fold[:30] = 8
    fold[30:60] = 1 / 8
    cols = {}
    for lib in LIBS:
        mean = base * (fold if GROUP[lib] == "trt" else 1)
        cols[lib] = rng.negative_binomial(20, 20 / (20 + mean))
    table = pd.DataFrame(cols)
    table.insert(0, "Geneid", [f"g{i:03d}" for i in range(300)])
    table.to_csv(path, sep="\t", index=False)


def write_sheet(path, library_ids, extra=()):
    rows = [{"library_id": lib, "group": GROUP[lib]} for lib in library_ids]
    rows += [{"library_id": lib, "group": "other"} for lib in extra]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def run_de(tool, inputs, sheet, contrast=("group", "trt", "ctrl")):
    """Run one script on the simulated matrix with the named sample sheet."""
    out_dir = inputs / f"{sheet}.{contrast[1]}_vs_{contrast[2]}"
    out_dir.mkdir(exist_ok=True)
    out = out_dir / f"{tool}.tsv"
    done = subprocess.run(
        [
            RSCRIPT,
            str(REPO / "scripts" / f"rnaseq_{tool}.R"),
            "--counts",
            str(inputs / "counts.tsv"),
            "--input-type",
            "featurecounts",
            "--sample-tsv",
            str(inputs / f"{sheet}.tsv"),
            "--design",
            "~ group",
            "--contrast",
            *contrast,
            "--out-tsv",
            str(out),
            "--out-volcano",
            str(out_dir / f"{tool}.volcano.pdf"),
            "--out-ma",
            str(out_dir / f"{tool}.ma.pdf"),
        ],
        capture_output=True,
        text=True,
        cwd=out_dir,
    )
    return done, out


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    d = tmp_path_factory.mktemp("de")
    write_counts(d / "counts.tsv")
    write_sheet(d / "matched.tsv", LIBS)
    # Another order, and two libraries of another experiment.
    write_sheet(
        d / "whole.tsv", ["9T", "N-2", "7T", "N-1", "8T", "N-3"], extra=["X1", "X2"]
    )
    return d


@pytest.mark.parametrize("tool", TOOLS)
def test_fold_change_sign(inputs, tool):
    done, out = run_de(tool, inputs, "matched")
    assert done.returncode == 0, done.stderr
    res = pd.read_csv(out, sep="\t").set_index("gene")
    assert len(res) == 300
    assert (res.loc[[f"g{i:03d}" for i in range(30)], "log2FoldChange"] > 1.5).all()
    assert (
        res.loc[[f"g{i:03d}" for i in range(30, 60)], "log2FoldChange"] < -1.5
    ).all()
    assert (res["padj"] < 0.05).sum() >= 55


@pytest.mark.parametrize("tool", TOOLS)
def test_sheet_order_and_other_libraries_do_not_change_the_result(inputs, tool):
    done_a, out_a = run_de(tool, inputs, "matched")
    done_b, out_b = run_de(tool, inputs, "whole")
    assert done_a.returncode == 0, done_a.stderr
    assert done_b.returncode == 0, done_b.stderr
    a = pd.read_csv(out_a, sep="\t").set_index("gene").sort_index()
    b = pd.read_csv(out_b, sep="\t").set_index("gene").sort_index()
    pd.testing.assert_frame_equal(a, b)


@pytest.mark.parametrize("tool", TOOLS)
def test_library_missing_from_the_sheet_stops_the_script(inputs, tool):
    write_sheet(inputs / "short.tsv", LIBS[:5])
    done, out = run_de(tool, inputs, "short")
    assert done.returncode != 0
    assert "not in the sample sheet: 9T" in done.stderr
    assert not out.exists()


@pytest.mark.parametrize("tool", ["edger", "limma"])
def test_reference_that_is_not_the_first_level_stops_the_script(inputs, tool):
    # The coefficient groupctrl is not in the design, because ctrl is the baseline.
    done, out = run_de(tool, inputs, "matched", contrast=("group", "ctrl", "trt"))
    assert done.returncode != 0
    assert (
        "no coefficient that tests ctrl against the reference level trt" in done.stderr
    )
    assert not out.exists()


@pytest.mark.parametrize("tool", ["edger", "limma"])
def test_level_that_no_library_has_stops_the_script(inputs, tool):
    done, out = run_de(tool, inputs, "matched", contrast=("group", "treated", "ctrl"))
    assert done.returncode != 0
    assert "no library with group = treated" in done.stderr
    assert not out.exists()


def test_eda_matches_the_sheet_to_the_matrix_columns(inputs):
    rds = inputs / "eda.rds"
    done = subprocess.run(
        [
            RSCRIPT,
            str(REPO / "scripts" / "rnaseq_eda.R"),
            "--counts",
            str(inputs / "counts.tsv"),
            "--input-type",
            "featurecounts",
            "--sample-tsv",
            str(inputs / "whole.tsv"),
            "--design",
            "~ group",
            "--out-pca",
            str(inputs / "pca.pdf"),
            "--out-rds",
            str(rds),
        ],
        capture_output=True,
        text=True,
        cwd=inputs,
    )
    assert done.returncode == 0, done.stderr
    show = subprocess.run(
        [
            RSCRIPT,
            "-e",
            f'x <- readRDS("{rds}"); cat(rownames(x$design), "\\n"); cat(x$design[, "grouptrt"], "\\n"); cat(colnames(x$logCPM), "\\n")',
        ],
        capture_output=True,
        text=True,
    )
    assert show.returncode == 0, show.stderr
    design_rows, is_trt, columns = show.stdout.strip().split("\n")
    assert design_rows.split() == LIBS
    assert is_trt.split() == ["0", "0", "0", "1", "1", "1"]
    assert columns.split() == LIBS
