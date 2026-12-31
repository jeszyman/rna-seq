"""The committed configs pass config/config.schema.yaml, and broken ones fail it."""

import copy
from pathlib import Path

import jsonschema
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]


def load(rel):
    with open(REPO / rel) as fh:
        return yaml.safe_load(fh)


@pytest.fixture(scope="module")
def validator():
    schema = load("config/config.schema.yaml")
    jsonschema.Draft202012Validator.check_schema(schema)
    return jsonschema.Draft202012Validator(schema)


@pytest.mark.parametrize("rel", ["config/test.yaml", "config/common.yaml"])
def test_committed_config_passes(validator, rel):
    cfg = load(rel)
    assert list(validator.iter_errors(cfg)) == []
    assert set(cfg) <= set(validator.schema["properties"])


def break_missing_gtf(cfg):
    del cfg["refs"]["GRCh38_chr22_slice"]["gtf"]


def break_unknown_tool(cfg):
    cfg["de-map"]["uhrr_vs_hbrr"]["tools"] = ["deseq3"]


def break_short_contrast(cfg):
    cfg["de-map"]["uhrr_vs_hbrr"]["contrast"] = ["group", "UHRR"]


def break_no_gene_id_type(cfg):
    del cfg["de-map"]["uhrr_vs_hbrr"]["gene_id_type"]


def break_no_kegg_organism(cfg):
    del cfg["de-map"]["uhrr_vs_hbrr"]["kegg_organism"]


def break_unknown_strandedness(cfg):
    cfg["strandedness"] = "antisense"


def break_threads_for_an_unknown_rule(cfg):
    cfg["threads"] = {"star": 4}


def break_no_concurrency_budget(cfg):
    del cfg["available-concurrency"]


@pytest.mark.parametrize(
    "breaker",
    [
        break_missing_gtf,
        break_unknown_tool,
        break_short_contrast,
        break_no_gene_id_type,
        break_no_kegg_organism,
        break_unknown_strandedness,
        break_threads_for_an_unknown_rule,
        break_no_concurrency_budget,
    ],
)
def test_broken_config_fails(validator, breaker):
    cfg = copy.deepcopy(load("config/test.yaml"))
    breaker(cfg)
    assert len(list(validator.iter_errors(cfg))) == 1
