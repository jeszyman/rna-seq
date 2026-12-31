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


NAME = re.compile(
    r"\b(R_[A-Z_]+|D_[A-Z_]+|ENV_[A-Z_]+|RNASEQ_[A-Z_]+|SAMPLE_TSV|de_map)\b"
)
USED = set(NAME.findall(BODY))
LISTED = set(re.findall(r"^#   ([A-Za-z_]+)\s{2,}", HEADER, flags=re.M))


def test_preamble_lists_every_wrapper_variable():
    assert USED, "no wrapper variables found"
    assert sorted(USED - LISTED) == []


def test_preamble_lists_no_unused_variable():
    assert sorted(LISTED - USED) == []


def test_module_defines_no_constant():
    assert re.findall(r"^(?:[A-Z][A-Z_]*|de_map)\s*=", BODY, flags=re.M) == []


def test_every_rule_declares_a_concurrency_cost():
    rules = re.split(r"^rule ", BODY, flags=re.M)[1:]
    assert len(rules) >= 17
    missing = [
        r.split(":")[0]
        for r in rules
        if not re.search(r"^        concurrency = \d+,$", r, flags=re.M)
    ]
    assert missing == []


def test_wrapper_sets_the_concurrency_budget():
    wrapper = (REPO / "workflows" / "test.smk").read_text()
    assert (
        'workflow.global_resources["concurrency"] = int(config["available-concurrency"])'
        in wrapper
    )


def test_scripts_run_through_repo_root():
    calls = re.findall(r"=\s*f?\"(\S*scripts/\S+)\"", BODY)
    assert calls, "no script paths found"
    assert [c for c in calls if not c.startswith("{R_RNASEQ}/scripts/")] == []
