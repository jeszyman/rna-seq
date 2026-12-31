"""scripts/rnaseq_enrichment.R stops on a failed lookup and writes an empty table for an empty result."""

import os
import subprocess

from conftest import REPO, RSCRIPT, needs_r

pytestmark = needs_r

HEADER = "gene\tlog2FoldChange\tpadj\n"


def run(tmp_path, rows, gene_id_type="ENSEMBL", env=None):
    de = tmp_path / "de.tsv"
    de.write_text(HEADER + "".join(f"{g}\t{lfc}\t{p}\n" for g, lfc, p in rows))
    outs = {k: tmp_path / k for k in ("go.tsv", "go.pdf", "kegg.tsv", "kegg.pdf")}
    done = subprocess.run(
        [
            RSCRIPT,
            str(REPO / "scripts" / "rnaseq_enrichment.R"),
            "--de-results",
            str(de),
            "--orgdb",
            "org.Hs.eg.db",
            "--gene-id-type",
            gene_id_type,
            "--kegg-organism",
            "hsa",
            "--out-go-tsv",
            str(outs["go.tsv"]),
            "--out-go-plot",
            str(outs["go.pdf"]),
            "--out-kegg-tsv",
            str(outs["kegg.tsv"]),
            "--out-kegg-plot",
            str(outs["kegg.pdf"]),
        ],
        capture_output=True,
        text=True,
        env={**os.environ, **(env or {})},
    )
    return done, outs


def test_no_significant_gene_writes_tables_with_no_rows(tmp_path):
    done, outs = run(
        tmp_path, [("ENSG00000100345", 0.1, 0.8), ("ENSG00000100106", -0.2, 0.6)]
    )
    assert done.returncode == 0, done.stderr
    for name in ("go.tsv", "kegg.tsv"):
        lines = outs[name].read_text().splitlines()
        assert len(lines) == 1
        assert lines[0].split("\t")[:2] == ["ID", "Description"]
    assert outs["go.pdf"].stat().st_size > 0 and outs["kegg.pdf"].stat().st_size > 0


def test_significant_genes_unknown_to_the_orgdb_stop_the_script(tmp_path):
    # Ensembl ids with a version suffix are not ENSEMBL keys of the OrgDb.
    done, outs = run(
        tmp_path,
        [("ENSG00000100345.22", 3.0, 0.001), ("ENSG00000100106.21", -2.0, 0.002)],
    )
    assert done.returncode != 0
    assert (
        "none of the 2 significant genes is an id of type ENSEMBL in org.Hs.eg.db"
        in done.stderr
    )
    assert not outs["go.tsv"].exists()


def test_unknown_gene_id_type_stops_the_script(tmp_path):
    done, outs = run(
        tmp_path, [("ENSG00000100345", 3.0, 0.001)], gene_id_type="ENSEMBLE"
    )
    assert done.returncode != 0
    assert "ENSEMBLE is not a key type of org.Hs.eg.db" in done.stderr
    assert not outs["go.tsv"].exists()


def test_kegg_request_with_no_answer_stops_the_script(tmp_path):
    closed = "http://127.0.0.1:9"
    env = {
        name: closed
        for name in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")
    }
    done, outs = run(
        tmp_path,
        [("ENSG00000100345", 3.0, 0.001), ("ENSG00000100106", -2.0, 0.002)],
        env=env,
    )
    assert done.returncode != 0
    assert "rest.kegg.jp" in done.stderr
    assert not outs["kegg.tsv"].exists()
