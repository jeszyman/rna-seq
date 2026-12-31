"""workflows/rnaseq.smk is a module that takes every value from its wrapper."""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflows" / "rnaseq.smk"
LINES = SMK.read_text().splitlines()
HEADER = "\n".join(ln for ln in LINES if ln.startswith("#"))
BODY = "\n".join(ln for ln in LINES if not ln.lstrip().startswith("#"))


def test_module_reads_no_config():
    assert re.findall(r"\bconfig\b|^configfile:", BODY, flags=re.M) == []
