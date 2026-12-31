"""workflows/rnaseq.smk is a module that takes every value from its wrapper."""

import re
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflows" / "rnaseq.smk"
LINES = SMK.read_text().splitlines()
HEADER = "\n".join(ln for ln in LINES if ln.startswith("#"))
BODY = "\n".join(ln for ln in LINES if not ln.lstrip().startswith("#"))


def test_module_reads_no_config():
    assert re.findall(r"\bconfig\b|^configfile:", BODY, flags=re.M) == []


# R_USER_DATA_DIR is an environment variable that a rule sets for R.
NAME = re.compile(
    r"\b(R_(?!USER_DATA_DIR)[A-Z_]+|D_[A-Z_]+|ENV_[A-Z_]+|RNASEQ_[A-Z_]+|SAMPLE_TSV|de_map)\b"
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


def rule_text(name):
    found = [
        r for r in re.split(r"^rule ", BODY, flags=re.M)[1:] if r.startswith(name + ":")
    ]
    assert len(found) == 1, name
    return found[0]


def env_packages(rel):
    deps = yaml.safe_load((REPO / rel).read_text())["dependencies"]
    return {d.split("=")[0] for d in deps}


def test_environments_hold_the_tools_the_rules_call():
    qc = env_packages("envs/rnaseq-qc-conda-env.yaml")
    assert {"ucsc-gtftogenepred", "ucsc-genepredtobed", "rseqc", "qualimap"} <= qc
    assert "bioconductor-rtracklayer" in env_packages("envs/rnaseq-r-conda-env.yaml")


def test_one_snakemake_version_is_pinned_documented_and_run_in_ci():
    env = "envs/rnaseq-conda-env.yaml"
    deps = yaml.safe_load((REPO / env).read_text())["dependencies"]
    version = dict(d.split("=") for d in deps)["snakemake"]
    readme = (REPO / "README.md").read_text()
    assert re.findall(r"Snakemake (\d+\.\d+\.\d+)", readme) == [version]
    ci = (REPO / ".github" / "workflows" / "test.yaml").read_text()
    assert f"environment-file: {env}" in ci
    assert "conda install" not in ci


def test_rseqc_bed_is_the_output_of_one_rule():
    bed = 'f"{D_RNASEQ}/ref/{{ref_name}}.rseqc.bed"'
    assert f"bed = {bed}" in rule_text("rnaseq_rseqc_bed").split("output:")[1]
    rseqc = rule_text("rnaseq_rseqc")
    assert f"bed = {bed}" in rseqc.split("input:")[1].split("log:")[0]
    assert "gtfToGenePred" not in rseqc and "gtf2bed" not in rseqc


def test_qualimap_reads_the_uncompressed_gtf():
    plain = 'f"{D_RNASEQ}/ref/{{ref_name}}.gtf"'
    assert f"gtf = {plain}" in rule_text("rnaseq_gtf_plain").split("output:")[1]
    assert (
        f"gtf = {plain}"
        in rule_text("rnaseq_qualimap").split("input:")[1].split("log:")[0]
    )


def test_qualimap_does_not_open_an_x11_display():
    # Java stops when DISPLAY names a display it cannot reach, as after an ssh
    # session with X11 forwarding ends.
    shell = rule_text("rnaseq_qualimap").split("shell:")[1]
    assert "unset DISPLAY" in shell.split("qualimap rnaseq")[0]


def test_enrichment_jobs_do_not_share_a_download_cache():
    # clusterProfiler keeps its KEGG category file in the R user data directory.
    # Jobs that started together left a zero-byte file there, and it stayed.
    shell = rule_text("rnaseq_enrichment").split("shell:")[1]
    assert 'export R_USER_DATA_DIR="$(mktemp -d)"' in shell.split("Rscript")[0]
    assert "trap 'rm -rf \"$R_USER_DATA_DIR\"' EXIT" in shell


def test_no_rule_runs_python_outside_an_environment():
    assert re.findall(r"^    run:", BODY, flags=re.M) == []


def test_scripts_run_through_repo_root():
    calls = re.findall(r"=\s*f?\"(\S*scripts/\S+)\"", BODY)
    assert calls, "no script paths found"
    assert [c for c in calls if not c.startswith("{R_RNASEQ}/scripts/")] == []
