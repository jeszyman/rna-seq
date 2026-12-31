"""scripts/rnaseq_merge_featurecounts.py names each count column by the library id given for it."""

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "rnaseq_merge_featurecounts.py"
HEADER = "Geneid\tChr\tStart\tEnd\tStrand\tLength\t"


def write_table(path, bam, counts, genes=("g1", "g2", "g3")):
    lines = [
        '# Program:featureCounts v2.1.1; Command:"featureCounts" "-a" "x.gtf"',
        HEADER + bam,
    ]
    lines += [f"{g}\t22\t1\t100\t+\t100\t{c}" for g, c in zip(genes, counts)]
    path.write_text("\n".join(lines) + "\n")


def run(tmp_path, tables, ids):
    out = tmp_path / "merged.tsv"
    done = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--counts",
            *map(str, tables),
            "--library-ids",
            *ids,
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    return done, out


def test_columns_take_the_given_library_ids(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    write_table(
        a, "bams/7T.rep.1.GRCh38.star.Aligned.sortedByCoord.out.bam", [5, 0, 12]
    )
    write_table(b, "bams/N-2.GRCh38.star.Aligned.sortedByCoord.out.bam", [1, 2, 3])
    done, out = run(tmp_path, [a, b], ["7T.rep.1", "N-2"])
    assert done.returncode == 0, done.stderr
    assert out.read_text() == "Geneid\t7T.rep.1\tN-2\ng1\t5\t1\ng2\t0\t2\ng3\t12\t3\n"


def test_tables_with_other_genes_stop_the_merge(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    write_table(a, "a.bam", [5, 0, 12])
    write_table(b, "b.bam", [1, 2, 3], genes=("g1", "g3", "g2"))
    done, out = run(tmp_path, [a, b], ["A", "B"])
    assert done.returncode == 1
    assert "lists other genes" in done.stderr
    assert not out.exists()


def test_one_id_per_table_is_required(tmp_path):
    a = tmp_path / "a.tsv"
    write_table(a, "a.bam", [5, 0, 12])
    done, _ = run(tmp_path, [a], ["A", "B"])
    assert done.returncode == 2
    assert "differ in length" in done.stderr
