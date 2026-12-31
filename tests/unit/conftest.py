"""pytest setup for tests that run the R scripts.

The R tests use the Rscript named by RNASEQ_RSCRIPT, or the one on PATH, and
skip when it lacks the packages of envs/rnaseq-r-conda-env.yaml. With
RNASEQ_REQUIRE_R=1 (set in CI) a missing Rscript or package stops the run
instead, so a broken environment cannot pass by skipping.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RSCRIPT = os.environ.get("RNASEQ_RSCRIPT") or shutil.which("Rscript")
R_PACKAGES = (
    "argparse",
    "tidyverse",
    "DESeq2",
    "edgeR",
    "limma",
    "tximport",
    "rtracklayer",
    "clusterProfiler",
)


def r_packages_load():
    if not RSCRIPT:
        return False
    code = "; ".join(f"suppressMessages(library({p}))" for p in R_PACKAGES)
    return subprocess.run([RSCRIPT, "-e", code], capture_output=True).returncode == 0


HAVE_R = r_packages_load()
needs_r = pytest.mark.skipif(
    not HAVE_R, reason="Rscript with the packages of the R environment is not available"
)


def pytest_configure(config):
    if os.environ.get("RNASEQ_REQUIRE_R") == "1" and not HAVE_R:
        raise pytest.UsageError(
            "RNASEQ_REQUIRE_R=1 but Rscript or one of its packages is missing"
        )
