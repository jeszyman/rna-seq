#!/usr/bin/env python3
# Tangled from rna-seq.org. Edit the org file, not this file.
"""Join per-library featureCounts tables into one matrix with a column per library.

Each input table holds one library: the columns Geneid, Chr, Start, End, Strand,
and Length, then the count column, which featureCounts names by the BAM path.
The output names each count column by the library id given for that table.

Exit codes: 0 success, 1 a table has no count column or the tables differ in
their genes, 2 wrong arguments.
"""
import argparse
import csv
import sys


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--counts",
        nargs="+",
        required=True,
        help="featureCounts tables, one per library",
    )
    parser.add_argument(
        "--library-ids",
        nargs="+",
        required=True,
        help="library id of each table, in the same order",
    )
    parser.add_argument("--out", required=True, help="merged matrix (TSV)")
    args = parser.parse_args()
    if len(args.counts) != len(args.library_ids):
        parser.error("--counts and --library-ids differ in length")
    if len(set(args.library_ids)) != len(args.library_ids):
        parser.error("--library-ids holds a library more than once")
    return args


def main():
    args = parse_args()
    genes, columns = None, []
    for path in args.counts:
        table_genes, counts = read_counts(path)
        if genes is None:
            genes = table_genes
        elif table_genes != genes:
            sys.exit(f"error: {path} lists other genes than {args.counts[0]}")
        columns.append(counts)
    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["Geneid", *args.library_ids])
        for gene, row in zip(genes, zip(*columns)):
            writer.writerow([gene, *row])


def read_counts(path):
    """Return the gene ids and the last column, the counts, of one table."""
    with open(path, newline="") as fh:
        rows = list(
            csv.reader(
                (line for line in fh if not line.startswith("#")), delimiter="\t"
            )
        )
    if not rows or rows[0][0] != "Geneid" or len(rows[0]) < 7:
        sys.exit(f"error: {path} is not a featureCounts table with one count column")
    return [row[0] for row in rows[1:]], [row[-1] for row in rows[1:]]


if __name__ == "__main__":
    main()
