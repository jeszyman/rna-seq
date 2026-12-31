#!/usr/bin/env bash
set -euo pipefail

# tools/get_test_data.sh
# Tangled from rna-seq.org. Edit the org file, not this file.
#
# Write the committed test inputs under tests/full/inputs: a slice of human
# chromosome 22 (FASTA and GTF) and, for each run in the provenance manifest,
# read pairs from the start of the run that align to the slice.
#
# Needs on PATH: curl, python3, samtools, STAR, salmon, gffread, and fastq-dump
# (sra-tools). Network: Ensembl and the Sequence Read Archive.

print_usage() {
    cat <<'USAGE'
Usage: tools/get_test_data.sh [-h]

Rebuilds tests/full/inputs from Ensembl release 110 and the runs listed in
tests/provenance/SRP025982.tsv. The run downloads about 5 GB, one run file at
a time, to a temporary directory and removes it at exit.
USAGE
}

parse_args() {
    if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
        print_usage
        exit 0
    fi
    if [[ $# -gt 0 ]]; then
        print_usage >&2
        exit 2
    fi

    declare -g script_dir repo_dir
    script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    repo_dir="$(cd "${script_dir}/.." && pwd)"
    declare -g out_dir="${repo_dir}/tests/full/inputs"
    declare -g manifest="${repo_dir}/tests/provenance/SRP025982.tsv"

    # Slice of GRCh38 chromosome 22, 1-based and inclusive.
    declare -g chrom=22
    declare -g slice_start=36000001
    declare -g slice_end=41000000
    declare -g contig="22_${slice_start}_${slice_end}"
    declare -g ref_stem="GRCh38_chr22_slice"

    declare -g ensembl="https://ftp.ensembl.org/pub/release-110"
    declare -g fa_url="${ensembl}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.${chrom}.fa.gz"
    declare -g gtf_url="${ensembl}/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.chr.gtf.gz"

    # Public mirror of the Sequence Read Archive run files.
    declare -g sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra"

    # Read pairs read from the start of each run, read pairs kept per run,
    # and threads for STAR and Salmon.
    declare -g max_spots=3000000
    declare -g max_pairs=10000

    # Longest stretch of the slice that a kept pair may span, in bases.
    declare -g max_span=100000
    declare -g threads=4

    declare -g out_fa="${out_dir}/${ref_stem}.fa.gz"
    declare -g out_gtf="${out_dir}/${ref_stem}.gtf.gz"
}

check_tools() {
    local tool missing=0
    for tool in curl python3 samtools STAR salmon gffread fastq-dump; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            echo "[get_test_data] ERROR: ${tool} is not on PATH" >&2
            missing=1
        fi
    done
    if [[ ! -s "$manifest" ]]; then
        echo "[get_test_data] ERROR: manifest not found: ${manifest}" >&2
        missing=1
    fi
    [[ $missing -eq 0 ]] || exit 1
}

read_runs() {
    declare -g -a RUNS
    mapfile -t RUNS < <(awk -F'\t' 'NR > 1 && $1 != "" {print $1}' "$manifest")
    if [[ ${#RUNS[@]} -eq 0 ]]; then
        echo "[get_test_data] ERROR: no run in ${manifest}" >&2
        exit 1
    fi
}

make_work_dir() {
    declare -g work_dir
    work_dir="$(mktemp -d)"
    trap 'rm -rf "$work_dir"' EXIT
}

fetch_ref_slice() {
    echo "[get_test_data] Reference slice ${chrom}:${slice_start}-${slice_end}" >&2
    curl -sSLf "$fa_url" -o "${work_dir}/chrom.fa.gz"
    gunzip -c "${work_dir}/chrom.fa.gz" > "${work_dir}/chrom.fa"
    samtools faidx "${work_dir}/chrom.fa" "${chrom}:${slice_start}-${slice_end}" \
        | sed "1s/.*/>${contig}/" > "${work_dir}/slice.fa"

    # Keep the genes that lie wholly inside the slice, and shift their
    # coordinates to the slice.
    curl -sSLf "$gtf_url" -o "${work_dir}/all.gtf.gz"
    gunzip -c "${work_dir}/all.gtf.gz" \
        | awk -F'\t' -v OFS='\t' -v c="$chrom" -v s="$slice_start" -v e="$slice_end" -v name="$contig" '
            /^#/ || $1 != c { next }
            { match($9, /gene_id "[^"]+"/); gene = substr($9, RSTART, RLENGTH) }
            $3 == "gene" { inside[gene] = ($4 >= s && $5 <= e) }
            inside[gene] { $1 = name; $4 = $4 - s + 1; $5 = $5 - s + 1; print }
        ' > "${work_dir}/slice.gtf"

    gzip -n -c "${work_dir}/slice.fa" > "$out_fa"
    gzip -n -c "${work_dir}/slice.gtf" > "$out_gtf"
}

build_indexes() {
    echo "[get_test_data] STAR and Salmon indexes of the slice" >&2
    mkdir -p "${work_dir}/star"
    STAR --runMode genomeGenerate \
        --genomeDir "${work_dir}/star" \
        --genomeFastaFiles "${work_dir}/slice.fa" \
        --sjdbGTFfile "${work_dir}/slice.gtf" \
        --genomeSAindexNbases 10 \
        --outFileNamePrefix "${work_dir}/star_index." \
        --runThreadN "$threads" >&2
    gffread -w "${work_dir}/transcripts.fa" -g "${work_dir}/slice.fa" "${work_dir}/slice.gtf"
    salmon index -t "${work_dir}/transcripts.fa" -i "${work_dir}/salmon" -p "$threads" >&2
}

# Write the read pairs of in1 and in2 whose name is in the names file, in
# input order, and stop after max_pairs pairs (0 = no limit). The records are
# copied whole, with their full length and base qualities.
filter_pairs() {
    python3 - "$@" <<'PY'
import sys

names_path, max_pairs, in1, in2, out1, out2 = sys.argv[1:]
max_pairs = int(max_pairs)
with open(names_path) as fh:
    names = {line.rstrip("\n") for line in fh}
kept = 0
with open(in1) as r1, open(in2) as r2, open(out1, "w") as w1, open(out2, "w") as w2:
    while max_pairs == 0 or kept < max_pairs:
        rec1 = [r1.readline() for _ in range(4)]
        rec2 = [r2.readline() for _ in range(4)]
        if not rec1[0]:
            break
        if rec1[0][1:].split()[0] in names:
            w1.writelines(rec1)
            w2.writelines(rec2)
            kept += 1
print(f"kept {kept} read pairs", file=sys.stderr)
PY
}

# From the first max_spots read pairs of a run, keep the first max_pairs
# pairs, in run order, that STAR aligns to the slice as a uniquely mapped
# proper pair over at most max_span bases. STAR is slow on reads from outside a
# small reference, so Salmon first selects the pairs that map to a transcript of
# the slice, and STAR aligns only those. The span limit drops the 5% of pairs
# whose mates or read parts STAR joins across much of the slice. RSeQC gene body
# coverage of one library did not finish in 10 minutes with them.
fetch_run() {
    local run=$1
    local run_dir="${work_dir}/${run}"
    echo "[get_test_data] ${run}" >&2
    mkdir -p "$run_dir"
    curl -sSLf "${sra_url}/${run}/${run}" -o "${run_dir}/${run}.sra"
    fastq-dump --split-files -X "$max_spots" -O "$run_dir" "${run_dir}/${run}.sra" >&2

    salmon quant -i "${work_dir}/salmon" -l A \
        -1 "${run_dir}/${run}_1.fastq" -2 "${run_dir}/${run}_2.fastq" \
        --validateMappings -p "$threads" \
        -o "${run_dir}/salmon" --writeMappings="${run_dir}/salmon.sam" >&2
    grep -v '^@' "${run_dir}/salmon.sam" | cut -f 1 | sort -u > "${run_dir}/salmon_names.txt"
    filter_pairs "${run_dir}/salmon_names.txt" 0 \
        "${run_dir}/${run}_1.fastq" "${run_dir}/${run}_2.fastq" \
        "${run_dir}/salmon_1.fastq" "${run_dir}/salmon_2.fastq"

    STAR --runMode alignReads \
        --genomeDir "${work_dir}/star" \
        --readFilesIn "${run_dir}/salmon_1.fastq" "${run_dir}/salmon_2.fastq" \
        --outSAMtype BAM Unsorted \
        --outFileNamePrefix "${run_dir}/star." \
        --runThreadN "$threads" >&2
    samtools view -f 0x42 -F 0x900 -q 255 \
        -e "tlen <= ${max_span} && tlen >= -${max_span}" "${run_dir}/star.Aligned.out.bam" \
        | cut -f 1 > "${run_dir}/star_names.txt"
    filter_pairs "${run_dir}/star_names.txt" "$max_pairs" \
        "${run_dir}/salmon_1.fastq" "${run_dir}/salmon_2.fastq" \
        "${run_dir}/kept_1.fastq" "${run_dir}/kept_2.fastq"

    gzip -n -c "${run_dir}/kept_1.fastq" > "${out_dir}/${run}_1.fastq.gz"
    gzip -n -c "${run_dir}/kept_2.fastq" > "${out_dir}/${run}_2.fastq.gz"
    rm -rf "$run_dir"
}

validate_outputs() {
    local run f ok=1
    for f in "$out_fa" "$out_gtf"; do
        [[ -s "$f" ]] || { echo "[get_test_data] MISSING: ${f}" >&2; ok=0; }
    done
    for run in "${RUNS[@]}"; do
        for f in "${out_dir}/${run}_1.fastq.gz" "${out_dir}/${run}_2.fastq.gz"; do
            [[ -s "$f" ]] || { echo "[get_test_data] MISSING: ${f}" >&2; ok=0; }
        done
    done
    [[ $ok -eq 1 ]] || exit 1
    echo "[get_test_data] Wrote ${#RUNS[@]} libraries and the reference slice to ${out_dir}" >&2
}

main() {
    parse_args "$@"
    check_tools
    read_runs
    make_work_dir
    mkdir -p "$out_dir"
    fetch_ref_slice
    build_indexes
    local run
    for run in "${RUNS[@]}"; do
        fetch_run "$run"
    done
    validate_outputs
}

main "$@"
