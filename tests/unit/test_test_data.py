"""The committed test inputs are real reads that match the committed reference slice."""

import csv
import gzip
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
INPUTS = REPO / "tests" / "full" / "inputs"
CONFIG = yaml.safe_load((REPO / "config" / "test.yaml").read_text())
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


SHEET = read_tsv(REPO / "config" / "samples_test.tsv")
MANIFEST = read_tsv(REPO / "tests" / "provenance" / "SRP025982.tsv")
LIBRARIES = [row["library_id"] for row in SHEET]


def fastq_records(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    assert len(lines) % 4 == 0
    return [(lines[i][1:].split()[0], lines[i + 1]) for i in range(0, len(lines), 4)]


@pytest.fixture(scope="module")
def reference():
    ref = next(iter(CONFIG["refs"].values()))
    with gzip.open(REPO / ref["fasta"], "rt") as fh:
        header = fh.readline().strip()
        sequence = "".join(line.strip() for line in fh).upper()
    with gzip.open(REPO / ref["gtf"], "rt") as fh:
        gtf = [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#")]
    return header[1:], sequence, gtf


def test_sheet_manifest_and_experiments_name_the_same_libraries():
    assert sorted(LIBRARIES) == sorted(row["run_accession"] for row in MANIFEST)
    group = {row["library_id"]: row["group"] for row in SHEET}
    assert group == {row["run_accession"]: row["group"] for row in MANIFEST}
    for exp in CONFIG["de-map"].values():
        assert set(exp["libs"]) <= set(LIBRARIES)
        factor, test_level, ref_level = exp["contrast"]
        levels = [row[factor] for row in SHEET if row["library_id"] in exp["libs"]]
        assert levels.count(test_level) >= 2 and levels.count(ref_level) >= 2


def test_reference_is_one_contig_with_its_genes_inside(reference):
    name, sequence, gtf = reference
    assert len(sequence) == 5_000_000
    assert set(sequence) <= set("ACGTN")
    assert {row[0] for row in gtf} == {name}
    assert all(1 <= int(row[3]) <= int(row[4]) <= len(sequence) for row in gtf)
    assert sum(row[2] == "gene" for row in gtf) >= 100


@pytest.mark.parametrize("row", SHEET, ids=LIBRARIES)
def test_read_pairs_match_the_reference(reference, row):
    _, sequence, _ = reference
    r1 = fastq_records(INPUTS / row["r1_basename"])
    r2 = fastq_records(INPUTS / row["r2_basename"])
    assert [name for name, _ in r1] == [name for name, _ in r2]
    assert len(r1) == 10_000
    # Bases 36 to 65 of a read from the slice occur in the reference on one
    # strand, unless a splice junction or a mismatch falls in them. Random
    # reads give 0 of 200, and the committed libraries give 149 to 169.
    sample = [seq[35:65] for _, seq in r1[:200]]
    found = sum(
        s in sequence or s.translate(COMPLEMENT)[::-1] in sequence for s in sample
    )
    assert found > 100
