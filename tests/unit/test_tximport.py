"""scripts/rnaseq_tximport.R names each library by the id given for its quant.sf file."""

import subprocess

from conftest import REPO, RSCRIPT, needs_r

pytestmark = needs_r

GTF = (
    "\n".join(
        f'22\ttest\t{feature}\t{start}\t{start + 999}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{tx}";'
        for gene, tx, start in [("gA", "tA1", 1), ("gA", "tA2", 1), ("gB", "tB1", 5001)]
        for feature in ("transcript", "exon")
    )
    + "\n"
)
QUANT = "Name\tLength\tEffectiveLength\tTPM\tNumReads\ntA1\t1000\t800\t{0}\t{1}\ntA2\t1000\t800\t{0}\t{2}\ntB1\t1000\t800\t{0}\t{3}\n"


def run(tmp_path, ids):
    (tmp_path / "genes.gtf").write_text(GTF)
    # Directory names as the rule writes them: {library_id}.{ref_name}.salmon
    quants = []
    for name, reads in [("7T.1", (10, 20, 30)), ("N-2", (1, 2, 3))]:
        d = tmp_path / f"{name}.GRCh38.salmon"
        d.mkdir()
        (d / "quant.sf").write_text(QUANT.format(1000, *reads))
        quants.append(str(d / "quant.sf"))
    rds = tmp_path / "txi.rds"
    done = subprocess.run(
        [
            RSCRIPT,
            str(REPO / "scripts" / "rnaseq_tximport.R"),
            "--quant-files",
            *quants,
            "--library-ids",
            *ids,
            "--gtf",
            str(tmp_path / "genes.gtf"),
            "--out-rds",
            str(rds),
        ],
        capture_output=True,
        text=True,
    )
    return done, rds


def test_columns_take_the_given_library_ids_and_transcripts_sum_to_genes(tmp_path):
    done, rds = run(tmp_path, ["7T.1", "N-2"])
    assert done.returncode == 0, done.stderr
    show = subprocess.run(
        [
            RSCRIPT,
            "-e",
            f'x <- readRDS("{rds}"); cat(colnames(x$counts), "\\n"); cat(rownames(x$counts), "\\n"); cat(x$counts["gA", ], x$counts["gB", ], "\\n")',
        ],
        capture_output=True,
        text=True,
    )
    assert show.returncode == 0, show.stderr
    columns, genes, counts = show.stdout.strip().split("\n")
    assert columns.split() == ["7T.1", "N-2"]
    assert genes.split() == ["gA", "gB"]
    assert [float(c) for c in counts.split()] == [30, 3, 30, 3]


def test_one_id_per_quant_file_is_required(tmp_path):
    done, rds = run(tmp_path, ["7T.1"])
    assert done.returncode != 0
    assert "--library-ids has 1 ids" in done.stderr
    assert not rds.exists()
