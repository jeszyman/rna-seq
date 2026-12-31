# workflows/rnaseq.smk
# ============================================================
# Tangled from rna-seq.org. Edit the org file, not this file.
# The next tangle overwrites edits made here.
# ============================================================
#
# This is a modular snakefile, intended to be incorporated into a larger
# workflow using the "include:" directive.
# (See https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html)
#
# The module reads no config. The including wrapper must define:
#   R_RNASEQ            path of the rna-seq repository root (scripts run from R_RNASEQ/scripts)
#   D_RNASEQ            output root (fastqs/, ref/, bams/, counts/, quant/, qc/, eda/, de/, enrichment/)
#   D_LOGS              per-rule log directory
#   D_BENCHMARK         per-rule benchmark directory
#   ENV_ALIGN           absolute path of the alignment and FASTQ QC conda env yaml
#   ENV_QC              absolute path of the BAM QC conda env yaml
#   ENV_R               absolute path of the R and Bioconductor conda env yaml
#   SAMPLE_TSV          sample sheet with a library_id column and the columns the design formulas name
#   RNASEQ_LIBRARY_IDS  library ids to process
#   RNASEQ_REFS         dict ref_name -> {"fasta": path, "gtf": path, "star_sa_bases": optional integer}
#   RNASEQ_STRANDEDNESS  library strandedness for featureCounts and Qualimap: "unstranded", "forward", or "reverse"
#   RNASEQ_THREADS      dict of threads per rule, with the keys fastp, fastqc, star_index, star_align, featurecounts, salmon_index, and salmon_quant
#   RNASEQ_QUALIMAP_MEM  Java heap size of one Qualimap job, for example "4G"
#   de_map              dict experiment -> {"libs", "ref_name", "align_method", "design", "contrast", "tools", "orgdb", "gene_id_type", "kegg_organism"}
#
# The wrapper must also provide the raw reads of every library as
# {D_RNASEQ}/fastqs/{library_id}.raw_R1.fastq.gz and .raw_R2.fastq.gz
# (a rule or existing files; test.smk symlinks them from the sample sheet).
#
import re
# ==============================================================================
# FASTQ QC
# ==============================================================================

rule rnaseq_fastp:
    message: "RNA-seq fastp FASTQ processing"
    conda: ENV_ALIGN
    input:
        r1 = f"{D_RNASEQ}/fastqs/{{library_id}}.raw_R1.fastq.gz",
        r2 = f"{D_RNASEQ}/fastqs/{{library_id}}.raw_R2.fastq.gz",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_rnaseq_fastp.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_rnaseq_fastp.tsv"
    resources:
        concurrency = 50,
    threads: RNASEQ_THREADS["fastp"]
    output:
        r1   = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R1.fastq.gz",
        r2   = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R2.fastq.gz",
        json = f"{D_RNASEQ}/qc/{{library_id}}_fastp.json",
        html = f"{D_RNASEQ}/qc/{{library_id}}_fastp.html",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[fastp] $(date) lib={wildcards.library_id} threads={threads}"

        fastp \
          --detect_adapter_for_pe \
          --in1 "{input.r1}" --in2 "{input.r2}" \
          --out1 "{output.r1}" --out2 "{output.r2}" \
          --json "{output.json}" --html "{output.html}" \
          --thread {threads}
        """
rule rnaseq_fastqc:
    message: "RNA-seq FastQC quality check"
    conda: ENV_ALIGN
    input:
        fq = f"{D_RNASEQ}/fastqs/{{library_id}}.{{processing}}_{{read}}.fastq.gz",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{processing}}_{{read}}_rnaseq_fastqc.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{processing}}_{{read}}_rnaseq_fastqc.tsv"
    params:
        out_dir = f"{D_RNASEQ}/qc",
    resources:
        concurrency = 10,
    threads: RNASEQ_THREADS["fastqc"]
    output:
        html = f"{D_RNASEQ}/qc/{{library_id}}.{{processing}}_{{read}}_fastqc.html",
        zip  = f"{D_RNASEQ}/qc/{{library_id}}.{{processing}}_{{read}}_fastqc.zip",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[fastqc] $(date) lib={wildcards.library_id} {wildcards.processing} {wildcards.read}"

        fastqc "{input.fq}" \
          --outdir "{params.out_dir}" \
          --threads {threads}
        """
# ==============================================================================
# STAR Alignment
# ==============================================================================

rule rnaseq_star_index:
    message: "Build STAR genome index"
    conda: ENV_ALIGN
    input:
        fasta = lambda wc: RNASEQ_REFS[wc.ref_name]["fasta"],
        gtf   = lambda wc: RNASEQ_REFS[wc.ref_name]["gtf"],
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_rnaseq_star_index.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_rnaseq_star_index.tsv"
    params:
        genome_dir     = f"{D_RNASEQ}/ref/star/{{ref_name}}",
        sa_index_bases = lambda wc: RNASEQ_REFS[wc.ref_name].get("star_sa_bases", 14),
    resources:
        concurrency = 100,
    threads: RNASEQ_THREADS["star_index"]
    output:
        sa = f"{D_RNASEQ}/ref/star/{{ref_name}}/SA",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[STAR index] $(date) ref={wildcards.ref_name} threads={threads}"

        mkdir -p "{params.genome_dir}"
        tmpdir=$(mktemp -d)

        # Decompress if gzipped
        if file -b "{input.fasta}" | grep -qi gzip; then
            zcat "{input.fasta}" > "$tmpdir/genome.fa"
        else
            cp "{input.fasta}" "$tmpdir/genome.fa"
        fi

        if file -b "{input.gtf}" | grep -qi gzip; then
            zcat "{input.gtf}" > "$tmpdir/genes.gtf"
        else
            cp "{input.gtf}" "$tmpdir/genes.gtf"
        fi

        STAR --runMode genomeGenerate \
          --genomeDir "{params.genome_dir}" \
          --genomeFastaFiles "$tmpdir/genome.fa" \
          --sjdbGTFfile "$tmpdir/genes.gtf" \
          --genomeSAindexNbases {params.sa_index_bases} \
          --runThreadN {threads}

        rm -rf "$tmpdir"
        """
rule rnaseq_star_align:
    message: "STAR alignment of RNA-seq reads"
    conda: ENV_ALIGN
    input:
        r1       = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R1.fastq.gz",
        r2       = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R2.fastq.gz",
        star_idx = f"{D_RNASEQ}/ref/star/{{ref_name}}/SA",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_rnaseq_star_align.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_rnaseq_star_align.tsv"
    params:
        genome_dir = f"{D_RNASEQ}/ref/star/{{ref_name}}",
        prefix     = f"{D_RNASEQ}/bams/{{library_id}}.{{ref_name}}.star.",
    resources:
        concurrency = 100,
    threads: RNASEQ_THREADS["star_align"]
    output:
        bam = f"{D_RNASEQ}/bams/{{library_id}}.{{ref_name}}.star.Aligned.sortedByCoord.out.bam",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[STAR align] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} threads={threads}"

        STAR --runMode alignReads \
          --genomeDir "{params.genome_dir}" \
          --readFilesIn "{input.r1}" "{input.r2}" \
          --readFilesCommand zcat \
          --outSAMtype BAM SortedByCoordinate \
          --outFileNamePrefix "{params.prefix}" \
          --runThreadN {threads}

        samtools index "{output.bam}"
        """
rule rnaseq_featurecounts:
    message: "featureCounts gene-level quantification"
    conda: ENV_ALIGN
    input:
        bam = f"{D_RNASEQ}/bams/{{library_id}}.{{ref_name}}.star.Aligned.sortedByCoord.out.bam",
        gtf = lambda wc: RNASEQ_REFS[wc.ref_name]["gtf"],
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_rnaseq_featurecounts.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_rnaseq_featurecounts.tsv"
    params:
        strand = {"unstranded": 0, "forward": 1, "reverse": 2}[RNASEQ_STRANDEDNESS],
    resources:
        concurrency = 25,
    threads: RNASEQ_THREADS["featurecounts"]
    output:
        counts  = f"{D_RNASEQ}/counts/{{library_id}}.{{ref_name}}.star.featurecounts.tsv",
        summary = f"{D_RNASEQ}/counts/{{library_id}}.{{ref_name}}.star.featurecounts.tsv.summary",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[featureCounts] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} threads={threads}"

        featureCounts \
          -a "{input.gtf}" \
          -o "{output.counts}" \
          -p --countReadPairs \
          -s {params.strand} \
          -T {threads} \
          "{input.bam}"
        """
# ==============================================================================
# Salmon Alignment
# ==============================================================================

rule rnaseq_salmon_index:
    message: "Build Salmon index with decoy-aware gentrome"
    conda: ENV_ALIGN
    input:
        fasta = lambda wc: RNASEQ_REFS[wc.ref_name]["fasta"],
        gtf   = lambda wc: RNASEQ_REFS[wc.ref_name]["gtf"],
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_rnaseq_salmon_index.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_rnaseq_salmon_index.tsv"
    params:
        index_dir = f"{D_RNASEQ}/ref/salmon/{{ref_name}}",
    resources:
        concurrency = 100,
    threads: RNASEQ_THREADS["salmon_index"]
    output:
        info = f"{D_RNASEQ}/ref/salmon/{{ref_name}}/info.json",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[Salmon index] $(date) ref={wildcards.ref_name} threads={threads}"

        tmpdir=$(mktemp -d)

        # Decompress inputs if gzipped
        if file -b "{input.fasta}" | grep -qi gzip; then
            zcat "{input.fasta}" > "$tmpdir/genome.fa"
        else
            cp "{input.fasta}" "$tmpdir/genome.fa"
        fi

        if file -b "{input.gtf}" | grep -qi gzip; then
            zcat "{input.gtf}" > "$tmpdir/genes.gtf"
        else
            cp "{input.gtf}" "$tmpdir/genes.gtf"
        fi

        # Extract transcriptome from GTF + genome FASTA using gffread
        # For gentrome: concatenate transcriptome + genome, use genome as decoy
        grep "^>" "$tmpdir/genome.fa" \
          | cut -d " " -f 1 | sed 's/>//' > "$tmpdir/decoys.txt"

        # Build gentrome (transcripts + genome)
        gffread -w "$tmpdir/transcripts.fa" -g "$tmpdir/genome.fa" "$tmpdir/genes.gtf"
        cat "$tmpdir/transcripts.fa" "$tmpdir/genome.fa" \
          > "$tmpdir/gentrome.fa"

        salmon index \
          -t "$tmpdir/gentrome.fa" \
          -d "$tmpdir/decoys.txt" \
          -i "{params.index_dir}" \
          -p {threads}

        rm -rf "$tmpdir"
        """
rule rnaseq_salmon_quant:
    message: "Salmon quasi-mapping quantification"
    conda: ENV_ALIGN
    input:
        r1    = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R1.fastq.gz",
        r2    = f"{D_RNASEQ}/fastqs/{{library_id}}.trimmed_R2.fastq.gz",
        index = f"{D_RNASEQ}/ref/salmon/{{ref_name}}/info.json",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_rnaseq_salmon_quant.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_rnaseq_salmon_quant.tsv"
    params:
        index_dir = f"{D_RNASEQ}/ref/salmon/{{ref_name}}",
        out_dir   = f"{D_RNASEQ}/quant/{{library_id}}.{{ref_name}}.salmon",
    resources:
        concurrency = 50,
    threads: RNASEQ_THREADS["salmon_quant"]
    output:
        quant = f"{D_RNASEQ}/quant/{{library_id}}.{{ref_name}}.salmon/quant.sf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[Salmon quant] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} threads={threads}"

        salmon quant \
          -i "{params.index_dir}" \
          -l A \
          -1 "{input.r1}" -2 "{input.r2}" \
          -o "{params.out_dir}" \
          -p {threads} \
          --validateMappings
        """
# ==============================================================================
# tximport (Salmon transcript quantities to gene-level counts)
# ==============================================================================

rule rnaseq_tximport:
    message: "Import Salmon quantification via tximport"
    conda: ENV_R
    input:
        quant_files = lambda wc: expand(
            f"{D_RNASEQ}/quant/{{library_id}}.{{ref_name}}.salmon/quant.sf",
            library_id=de_map[wc.experiment]["libs"],
            ref_name=de_map[wc.experiment]["ref_name"],
        ),
        gtf = lambda wc: RNASEQ_REFS[de_map[wc.experiment]["ref_name"]]["gtf"],
    log:
        cmd = f"{D_LOGS}/{{experiment}}_rnaseq_tximport.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_rnaseq_tximport.tsv"
    params:
        script = f"{R_RNASEQ}/scripts/rnaseq_tximport.R",
        libs   = lambda wc: de_map[wc.experiment]["libs"],
    resources:
        concurrency = 10,
    threads: 1
    output:
        rds = f"{D_RNASEQ}/counts/{{experiment}}.salmon.txi.rds",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[tximport] $(date) experiment={wildcards.experiment}"

        Rscript {params.script} \
          --quant-files {input.quant_files} \
          --library-ids {params.libs} \
          --gtf "{input.gtf}" \
          --out-rds "{output.rds}"
        """
# ==============================================================================
# Merge featureCounts (per-library tables into one experiment matrix)
# ==============================================================================

rule rnaseq_merge_featurecounts:
    message: "Merge per-library featureCounts into experiment count matrix"
    conda: ENV_ALIGN
    wildcard_constraints:
        # A table of one library has the same name ending, so only the names of
        # experiments match.
        experiment = "|".join(map(re.escape, de_map)),
    input:
        counts = lambda wc: expand(
            f"{D_RNASEQ}/counts/{{library_id}}.{{ref_name}}.star.featurecounts.tsv",
            library_id=de_map[wc.experiment]["libs"],
            ref_name=de_map[wc.experiment]["ref_name"],
        ),
    log:
        cmd = f"{D_LOGS}/{{experiment}}_rnaseq_merge_featurecounts.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_rnaseq_merge_featurecounts.tsv"
    params:
        script = f"{R_RNASEQ}/scripts/rnaseq_merge_featurecounts.py",
        libs   = lambda wc: de_map[wc.experiment]["libs"],
    resources:
        concurrency = 10,
    threads: 1
    output:
        tsv = f"{D_RNASEQ}/counts/{{experiment}}.star.featurecounts.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[merge featureCounts] $(date) experiment={wildcards.experiment}"

        python3 {params.script} \
          --counts {input.counts} \
          --library-ids {params.libs} \
          --out "{output.tsv}"
        """
# ==============================================================================
# Exploratory Data Analysis
# ==============================================================================

def get_count_matrix(wc, de_map):
    """Resolve count matrix path based on alignment method."""
    if wc.align_method == "star":
        return f"{D_RNASEQ}/counts/{wc.experiment}.star.featurecounts.tsv"
    elif wc.align_method == "salmon":
        return f"{D_RNASEQ}/counts/{wc.experiment}.salmon.txi.rds"

rule rnaseq_eda:
    message: "RNA-seq exploratory data analysis"
    conda: ENV_R
    input:
        counts     = lambda wc: get_count_matrix(wc, de_map),
        sample_tsv = SAMPLE_TSV,
    log:
        cmd = f"{D_LOGS}/{{experiment}}_{{align_method}}_rnaseq_eda.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_{{align_method}}_rnaseq_eda.tsv"
    params:
        script     = f"{R_RNASEQ}/scripts/rnaseq_eda.R",
        input_type = lambda wc: "featurecounts" if wc.align_method == "star" else "tximport",
        design     = lambda wc: de_map[wc.experiment]["design"],
    resources:
        concurrency = 10,
    threads: 1
    output:
        pca = f"{D_RNASEQ}/eda/{{experiment}}.{{align_method}}.pca.pdf",
        rds = f"{D_RNASEQ}/eda/{{experiment}}.{{align_method}}.eda.rds",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[EDA] $(date) experiment={wildcards.experiment} method={wildcards.align_method}"

        Rscript {params.script} \
          --counts "{input.counts}" \
          --input-type "{params.input_type}" \
          --sample-tsv "{input.sample_tsv}" \
          --design "{params.design}" \
          --out-pca "{output.pca}" \
          --out-rds "{output.rds}"
        """
# ==============================================================================
# BAM QC (STAR path only)
# ==============================================================================

rule rnaseq_gtf_plain:
    message: "Uncompressed copy of the GTF file"
    conda: ENV_QC
    input:
        gtf = lambda wc: RNASEQ_REFS[wc.ref_name]["gtf"],
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_rnaseq_gtf_plain.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_rnaseq_gtf_plain.tsv"
    resources:
        concurrency = 10,
    threads: 1
    output:
        gtf = f"{D_RNASEQ}/ref/{{ref_name}}.gtf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[GTF copy] $(date) ref={wildcards.ref_name}"

        # gzip -cdf writes a file that is not compressed unchanged.
        gzip -cdf "{input.gtf}" > "{output.gtf}"
        """

rule rnaseq_rseqc_bed:
    message: "Gene models in BED12 format for RSeQC"
    conda: ENV_QC
    input:
        gtf = f"{D_RNASEQ}/ref/{{ref_name}}.gtf",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_rnaseq_rseqc_bed.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_rnaseq_rseqc_bed.tsv"
    resources:
        concurrency = 10,
    threads: 1
    output:
        bed = f"{D_RNASEQ}/ref/{{ref_name}}.rseqc.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[RSeQC BED] $(date) ref={wildcards.ref_name}"

        gtfToGenePred "{input.gtf}" /dev/stdout \
          | genePredToBed /dev/stdin "{output.bed}"
        """
rule rnaseq_rseqc:
    message: "RSeQC gene body coverage and read distribution"
    conda: ENV_QC
    input:
        bam = f"{D_RNASEQ}/bams/{{library_id}}.{{ref_name}}.star.Aligned.sortedByCoord.out.bam",
        bed = f"{D_RNASEQ}/ref/{{ref_name}}.rseqc.bed",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_rnaseq_rseqc.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_rnaseq_rseqc.tsv"
    params:
        prefix = f"{D_RNASEQ}/qc/rseqc/{{library_id}}.{{ref_name}}",
    resources:
        concurrency = 10,
    threads: 1
    output:
        read_dist = f"{D_RNASEQ}/qc/rseqc/{{library_id}}.{{ref_name}}.read_distribution.txt",
        gene_body = f"{D_RNASEQ}/qc/rseqc/{{library_id}}.{{ref_name}}.geneBodyCoverage.txt",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[RSeQC] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        mkdir -p "$(dirname "{params.prefix}")"

        read_distribution.py -i "{input.bam}" -r "{input.bed}" \
          > "{output.read_dist}"

        geneBody_coverage.py -i "{input.bam}" -r "{input.bed}" \
          -o "{params.prefix}"
        """
rule rnaseq_qualimap:
    message: "Qualimap RNA-seq QC"
    conda: ENV_QC
    input:
        bam = f"{D_RNASEQ}/bams/{{library_id}}.{{ref_name}}.star.Aligned.sortedByCoord.out.bam",
        gtf = f"{D_RNASEQ}/ref/{{ref_name}}.gtf",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_rnaseq_qualimap.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_rnaseq_qualimap.tsv"
    params:
        out_dir  = f"{D_RNASEQ}/qc/qualimap/{{library_id}}.{{ref_name}}",
        protocol = {
            "unstranded": "non-strand-specific",
            "forward": "strand-specific-forward",
            "reverse": "strand-specific-reverse",
        }[RNASEQ_STRANDEDNESS],
        mem      = RNASEQ_QUALIMAP_MEM,
    resources:
        concurrency = 10,
    threads: 1
    output:
        report = f"{D_RNASEQ}/qc/qualimap/{{library_id}}.{{ref_name}}/qualimapReport.html",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[Qualimap] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        # Java stops when DISPLAY names a display it cannot reach.
        unset DISPLAY

        qualimap rnaseq \
          -bam "{input.bam}" \
          -gtf "{input.gtf}" \
          -p {params.protocol} \
          --outdir "{params.out_dir}" \
          --java-mem-size={params.mem}
        """
# ==============================================================================
# MultiQC
# ==============================================================================

rule rnaseq_multiqc:
    message: "MultiQC aggregation of QC reports"
    conda: ENV_ALIGN
    input:
        # MultiQC reads the reports in the QC directory and does not make them
        # run, so each report it gathers is listed here.
        fastp = expand(
            f"{D_RNASEQ}/qc/{{library_id}}_fastp.json",
            library_id=RNASEQ_LIBRARY_IDS,
        ),
        fastqc = expand(
            f"{D_RNASEQ}/qc/{{library_id}}.{{processing}}_{{read}}_fastqc.zip",
            library_id=RNASEQ_LIBRARY_IDS,
            processing=["raw", "trimmed"],
            read=["R1", "R2"],
        ),
        rseqc = sorted({
            f"{D_RNASEQ}/qc/rseqc/{lib}.{exp['ref_name']}.read_distribution.txt"
            for exp in de_map.values() if "star" in exp["align_method"]
            for lib in exp["libs"]
        }),
        qualimap = sorted({
            f"{D_RNASEQ}/qc/qualimap/{lib}.{exp['ref_name']}/qualimapReport.html"
            for exp in de_map.values() if "star" in exp["align_method"]
            for lib in exp["libs"]
        }),
    log:
        cmd = f"{D_LOGS}/rnaseq_multiqc.log",
    benchmark:
        f"{D_BENCHMARK}/rnaseq_multiqc.tsv"
    resources:
        concurrency = 10,
    threads: 1
    output:
        html = f"{D_RNASEQ}/qc/multiqc.html",
    params:
        qc_dir  = f"{D_RNASEQ}/qc",
        out_dir = f"{D_RNASEQ}/qc",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[MultiQC] $(date)"

        multiqc "{params.qc_dir}" \
          --outdir "{params.out_dir}" \
          --filename multiqc.html \
          --force
        """
# ==============================================================================
# Differential Expression
# ==============================================================================

rule rnaseq_deseq2:
    message: "Differential expression with DESeq2"
    conda: ENV_R
    input:
        counts     = lambda wc: get_count_matrix(wc, de_map),
        sample_tsv = SAMPLE_TSV,
    log:
        cmd = f"{D_LOGS}/{{experiment}}_{{align_method}}_rnaseq_deseq2.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_{{align_method}}_rnaseq_deseq2.tsv"
    params:
        script     = f"{R_RNASEQ}/scripts/rnaseq_deseq2.R",
        input_type = lambda wc: "featurecounts" if wc.align_method == "star" else "tximport",
        design     = lambda wc: de_map[wc.experiment]["design"],
        contrast   = lambda wc: " ".join(de_map[wc.experiment]["contrast"]),
    resources:
        concurrency = 10,
    threads: 1
    output:
        tsv     = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.deseq2_results.tsv",
        volcano = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.deseq2_volcano.pdf",
        ma      = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.deseq2_ma.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[DESeq2] $(date) experiment={wildcards.experiment} method={wildcards.align_method}"

        Rscript {params.script} \
          --counts "{input.counts}" \
          --input-type "{params.input_type}" \
          --sample-tsv "{input.sample_tsv}" \
          --design "{params.design}" \
          --contrast {params.contrast} \
          --out-tsv "{output.tsv}" \
          --out-volcano "{output.volcano}" \
          --out-ma "{output.ma}"
        """
rule rnaseq_edger:
    message: "Differential expression with edgeR"
    conda: ENV_R
    input:
        counts     = lambda wc: get_count_matrix(wc, de_map),
        sample_tsv = SAMPLE_TSV,
    log:
        cmd = f"{D_LOGS}/{{experiment}}_{{align_method}}_rnaseq_edger.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_{{align_method}}_rnaseq_edger.tsv"
    params:
        script     = f"{R_RNASEQ}/scripts/rnaseq_edger.R",
        input_type = lambda wc: "featurecounts" if wc.align_method == "star" else "tximport",
        design     = lambda wc: de_map[wc.experiment]["design"],
        contrast   = lambda wc: " ".join(de_map[wc.experiment]["contrast"]),
    resources:
        concurrency = 10,
    threads: 1
    output:
        tsv     = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.edger_results.tsv",
        volcano = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.edger_volcano.pdf",
        ma      = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.edger_ma.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[edgeR] $(date) experiment={wildcards.experiment} method={wildcards.align_method}"

        Rscript {params.script} \
          --counts "{input.counts}" \
          --input-type "{params.input_type}" \
          --sample-tsv "{input.sample_tsv}" \
          --design "{params.design}" \
          --contrast {params.contrast} \
          --out-tsv "{output.tsv}" \
          --out-volcano "{output.volcano}" \
          --out-ma "{output.ma}"
        """
rule rnaseq_limma:
    message: "Differential expression with limma-voom"
    conda: ENV_R
    input:
        counts     = lambda wc: get_count_matrix(wc, de_map),
        sample_tsv = SAMPLE_TSV,
    log:
        cmd = f"{D_LOGS}/{{experiment}}_{{align_method}}_rnaseq_limma.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_{{align_method}}_rnaseq_limma.tsv"
    params:
        script     = f"{R_RNASEQ}/scripts/rnaseq_limma.R",
        input_type = lambda wc: "featurecounts" if wc.align_method == "star" else "tximport",
        design     = lambda wc: de_map[wc.experiment]["design"],
        contrast   = lambda wc: " ".join(de_map[wc.experiment]["contrast"]),
    resources:
        concurrency = 10,
    threads: 1
    output:
        tsv     = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.limma_results.tsv",
        volcano = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.limma_volcano.pdf",
        ma      = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.limma_ma.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[limma] $(date) experiment={wildcards.experiment} method={wildcards.align_method}"

        Rscript {params.script} \
          --counts "{input.counts}" \
          --input-type "{params.input_type}" \
          --sample-tsv "{input.sample_tsv}" \
          --design "{params.design}" \
          --contrast {params.contrast} \
          --out-tsv "{output.tsv}" \
          --out-volcano "{output.volcano}" \
          --out-ma "{output.ma}"
        """
# ==============================================================================
# Functional Enrichment
# ==============================================================================

rule rnaseq_enrichment:
    message: "Functional enrichment analysis (GO/KEGG)"
    conda: ENV_R
    input:
        de_results = f"{D_RNASEQ}/de/{{experiment}}.{{align_method}}.{{de_tool}}_results.tsv",
    log:
        cmd = f"{D_LOGS}/{{experiment}}_{{align_method}}_{{de_tool}}_rnaseq_enrichment.log",
    benchmark:
        f"{D_BENCHMARK}/{{experiment}}_{{align_method}}_{{de_tool}}_rnaseq_enrichment.tsv"
    params:
        script = f"{R_RNASEQ}/scripts/rnaseq_enrichment.R",
        orgdb  = lambda wc: de_map[wc.experiment]["orgdb"],
        gene_id_type  = lambda wc: de_map[wc.experiment]["gene_id_type"],
        kegg_organism = lambda wc: de_map[wc.experiment]["kegg_organism"],
    resources:
        concurrency = 10,
    threads: 1
    output:
        go_tsv    = f"{D_RNASEQ}/enrichment/{{experiment}}.{{align_method}}.{{de_tool}}.go.tsv",
        go_plot   = f"{D_RNASEQ}/enrichment/{{experiment}}.{{align_method}}.{{de_tool}}.go.pdf",
        kegg_tsv  = f"{D_RNASEQ}/enrichment/{{experiment}}.{{align_method}}.{{de_tool}}.kegg.tsv",
        kegg_plot = f"{D_RNASEQ}/enrichment/{{experiment}}.{{align_method}}.{{de_tool}}.kegg.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[enrichment] $(date) experiment={wildcards.experiment} method={wildcards.align_method} tool={wildcards.de_tool}"

        mkdir -p "$(dirname "{output.go_tsv}")"

        # clusterProfiler downloads its KEGG category file into the R user data
        # directory, and jobs that share the directory can read a half-written file.
        export R_USER_DATA_DIR="$(mktemp -d)"
        trap 'rm -rf "$R_USER_DATA_DIR"' EXIT

        Rscript {params.script} \
          --de-results "{input.de_results}" \
          --orgdb "{params.orgdb}" \
          --gene-id-type "{params.gene_id_type}" \
          --kegg-organism "{params.kegg_organism}" \
          --out-go-tsv "{output.go_tsv}" \
          --out-go-plot "{output.go_plot}" \
          --out-kegg-tsv "{output.kegg_tsv}" \
          --out-kegg-plot "{output.kegg_plot}"
        """
