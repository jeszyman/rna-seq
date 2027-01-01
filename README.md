
# Table of Contents

-   [Project overview](#project-overview)
-   [Key files](#key-files)
-   [Directory structure](#directory-structure)
-   [Change log](#change-log)
-   [Working in this repo](#working-in-this-repo)


<a id="project-overview"></a>

# Project overview

This repository holds a [Snakemake](https://snakemake.readthedocs.io) workflow for bulk RNA sequencing of paired-end libraries, from FASTQ files to differential expression and functional enrichment. The workflow trims reads with fastp and checks them with FastQC. It counts reads per gene by STAR alignment with featureCounts and by Salmon quantification with tximport, and the config names the methods to run for an experiment. The workflow tests differential expression with DESeq2, edgeR, and limma-voom, and it tests the genes a tool calls significant for Gene Ontology and KEGG enrichment with clusterProfiler. It reports alignment quality with RSeQC, Qualimap, and MultiQC, and it plots a principal component analysis of an experiment's count matrix.  

The test inputs are public human RNA-seq reads that align to 5 Mb of chromosome 22 (see Test data provenance in [rna-seq.org](rna-seq.org)).  


<a id="key-files"></a>

# Key files

-   [rna-seq.org](rna-seq.org) is the source of the workflows, scripts, configs, and environment files.
-   [workflows/rnaseq.smk](workflows/rnaseq.smk) is the module, and [workflows/test.smk](workflows/test.smk) is the wrapper that runs it on the test inputs.
-   [config/test.yaml](config/test.yaml) is the test config, [config/common.yaml](config/common.yaml) is the template for a project's config, and [config/config.schema.yaml](config/config.schema.yaml) is the schema the wrapper checks a config against.
-   [config/samples\_test.tsv](config/samples_test.tsv) is the test sample sheet, with one row per library.
-   [scripts/](scripts/) holds the R and Python scripts the rules call.


<a id="directory-structure"></a>

# Directory structure

    rna-seq/
    ├── rna-seq.org        literate source; tangles the files below
    ├── README.md          exported from the README section
    ├── LICENSE            MIT
    ├── CITATION.cff       how to cite this software
    ├── Snakefile          entry point: includes workflows/test.smk
    ├── config/            run settings (common.yaml, test.yaml, the schema, the test sample sheet)
    ├── envs/              conda environment YAMLs
    ├── workflows/         the Snakemake module and the test wrapper
    ├── scripts/           R and Python scripts called by rules
    ├── tools/             repository tooling (org update, test data)
    └── tests/
        ├── unit/          pytest tests
        └── full/inputs/   test inputs


<a id="change-log"></a>

# Change log

-   Development since last tag  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The supported Snakemake version is 9.21.0, pinned with the unit test packages in `envs/rnaseq-conda-env.yaml`. The GitHub check uses that environment, and it runs the unit tests, the dry run, and the fixture run.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The optional config keys `strandedness`, `threads`, and `qualimap-java-mem` set the strandedness for featureCounts and Qualimap, the threads per rule, and the Qualimap memory. Their defaults are the values the rules held before. The MultiQC job waits for the FastQC, RSeQC, and Qualimap reports, where it waited for fastp alone before.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The Qualimap job ignores the DISPLAY variable, so a run started over ssh with X11 forwarding does not fail when the forwarding ends.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The enrichment script stops when a lookup fails, where it wrote a "No significant" table before. The new required keys `gene_id_type` and `kegg_organism` of each experiment replace the fixed Ensembl id type and the choice between human and mouse. A test that finds no significant term writes a table with column names and no rows, in place of a one-line message. Enrichment jobs no longer share the clusterProfiler download cache.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The edgeR and limma-voom scripts stop with a message when the design has no coefficient for the contrast, as when the reference level is not the first level of the factor. The limma-voom script tested all coefficients in that case before, and wrote the result under the name of the contrast.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The merged featureCounts matrix and the tximport object name each library by its id in the config. A pattern on the file path named them before, which failed for an id that holds a dot or, in the tximport object, does not start with "lib". The merge is the script `scripts/rnaseq_merge_featurecounts.py`, run in the alignment environment.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The test inputs hold 10,000 read pairs per library, and a pair spans at most 100 kb of the reference. RSeQC gene body coverage takes 10 to 20 seconds per test library, where it did not finish in 10 minutes before.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The R environment holds rtracklayer, which the tximport script calls, and the BAM quality control environment holds genePredToBed. Qualimap reads an uncompressed copy of the GTF file. One rule per reference writes the BED file that the RSeQC jobs read, where each RSeQC job wrote the same file before.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The exploratory script and the three differential expression scripts keep the sample-sheet rows of the libraries in the count matrix, in the order of its columns, and stop when a library is not in the sheet. They read the whole sheet in file order before, which failed or matched a design to the wrong libraries when the sheet held other libraries or another order.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The test inputs are public human RNA-seq reads (SEQC, SRA study SRP025982) that align to 5 Mb of GRCh38 chromosome 22, in place of random sequences. The test config has one experiment of six libraries, three of the Universal Human Reference RNA and three of the Human Brain Reference RNA. `tools/get_test_data.sh` downloads the runs and the reference and writes the same inputs on each run.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Each rule declares a concurrency cost, and the new config key `available-concurrency` sets the budget of a run. A config written before this change needs the key. No rule computes a different result.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The comment at the top of the module names each variable the wrapper must define, and a unit test compares that list with the variables the rules use.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The module reads no config. The wrapper passes the reference genomes to it as `RNASEQ_REFS`. No rule computes a different result.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-30 Wed] </span></span> Biopipe audit. `rna-seq.org` holds the workflow, scripts, configs, and environment files as tangle blocks. The wrapper checks the config against `config/config.schema.yaml`. The test config uses paths relative to the repository. The conda environments moved to `envs/` with versions pinned to the installed ones. The test sample sheet moved to `config/samples_test.tsv`. Added `LICENSE`, `CITATION.cff`, a root `Snakefile`, `README.md`, `config/common.yaml`, and a unit test of the config schema. No rule computes a different result.
-   <span class="timestamp-wrapper"><span class="timestamp">[2022-10-28 Fri] </span></span> Stable 1.0.1 libraries\_tsv naming abstracted
-   <span class="timestamp-wrapper"><span class="timestamp">[2022-10-28 Fri] </span></span> Stable 1.0.0 Basic edgeR run


<a id="working-in-this-repo"></a>

# Working in this repo

-   The committed files are complete and runnable without Emacs. `rna-seq.org` is their source of truth, and the workflows, scripts, configs, environment files, and tests are tangled from it. The next tangle overwrites a change made in a tangled file, so contributors without Emacs should send changes as a patch and say which file they touched.
-   The supported version is Snakemake 9.21.0. `conda env create -n rnaseq -f envs/rnaseq-conda-env.yaml` installs it with the unit test packages.
-   In that environment, `snakemake -n` from the repository root plans the run on the test inputs, and `snakemake --use-conda --cores 8` builds the three tool environments in `envs/` and runs it.
-   The unit tests run with `python -m pytest -q tests/unit` in the same environment. The R tests skip unless Rscript is on the path or named by `RNASEQ_RSCRIPT`, with the packages of [envs/rnaseq-r-conda-env.yaml](envs/rnaseq-r-conda-env.yaml).
-   `tools/get_test_data.sh` downloads the public runs and the reference again and replaces the committed test inputs. It needs the SRA Toolkit, STAR, Salmon, gffread, and samtools, and it takes about 25 minutes.
-   `tools/shell/org_update.sh` tangles, exports README.md, and runs the git workflow. It depends on the maintainer's Emacs setup.

