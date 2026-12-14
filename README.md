# Nanopore_sequence_processing
`sponge_amplicon_pipeline.py` is a reference-free workflow for processing Oxford Nanopore amplicon FASTQ data. It performs read-level quality and length filtering, primer detection and trimming, read clustering, consensus generation and polishing, chimera screening, and read remapping to  recover consensus clusters.
[sponge_amplicon_pipeline_v2.py](https://github.com/user-attachments/files/36346732/sponge_amplicon_pipeline_v2.py)
The pipeline accepts one FASTQ file per execution. It does not perform taxonomic identification: compare the final consensus sequences with an appropriate reference database (for example, using a separate BLAST analysis) and/or include them in downstream phylogenetic analyses.

####################################################################################################################################################################################################################################

##2. Workflow and logical sequence

The steps below follow the order implemented in the script.

### Step 1. Input validation and initial quality control

The script checks that the input file exists and can be read as FASTQ. It calculates initial read statistics, including read count, total bases, minimum, maximum, mean and median read length, N50, and quality summaries.

The script also estimates the modal read-length center from 10-bp length bins. This estimate is used to set the default read-length filtering limits when `-s` and `-m` are not supplied.

### Step 2. Read quality and length filtering — NanoFilt

NanoFilt filters reads using the mean Phred quality threshold supplied with `-q` (default: Q22), together with minimum and maximum read lengths.

- If `-s` and `-m` are both omitted, the script estimates the limits from the modal-bin center of the raw reads: minimum = 90% and maximum = 110% of that center (rounded down/up, respectively).
- If custom limits are needed, both `-s` and `-m` must be supplied.
- Supplying only one length limit causes the pipeline to stop with an error.

These length limits are applied before primer trimming.

### Step 3. Primer detection and trimming — Cutadapt

Cutadapt searches for the linked forward and reverse primer pair. The default maximum error rate is 0.20, and the minimum primer overlap is 10 bp.

The command uses `--revcomp` to account for reads in either orientation and `--discard-untrimmed` to discard reads in which the expected linked primer pair is not found. The retained sequence is the amplicon region between the primers; the primer sequences themselves are removed. A Cutadapt JSON report is also written.

### Step 4. Read clustering and consensus generation — NGSpeciesID and Medaka

The trimmed reads are passed to NGSpeciesID in Oxford Nanopore mode (`--ont`) with consensus generation and Medaka polishing enabled (`--consensus --medaka`).

The main configurable criteria are:

- `--abundance-ratio`: default 0.005 (0.5%), the minimum relative read fraction used by NGSpeciesID for consensus generation.
- `--threads`: number of CPU threads passed to NGSpeciesID.
- `--medaka-model`: optional Medaka model. If omitted, the script allows Medaka to attempt automatic model selection.

The script expects NGSpeciesID to produce `final_clusters.tsv` and consensus FASTA files. It collects polished consensus sequences from Medaka cluster directories, with a Racon consensus directory as a fallback if Medaka consensus files are not found.

### Step 5. Low-support cluster screening

After collecting the consensus sequences, the script checks each cluster's initial read support.

- Clusters supported by fewer than 3 reads are classified as spurious by default.
- Clusters with at least 3 supporting reads are retained as candidates for the subsequent chimera-screening step.
- The threshold can be changed with `--min-cluster-reads`.

This is an absolute read-count criterion and is separate from NGSpeciesID's relative abundance threshold.

### Step 6. De novo chimera screening — VSEARCH/UCHIME

Candidate consensus sequences are screened using VSEARCH's de novo UCHIME algorithm.

- Chimeric and non-chimeric consensus FASTA files are generated.
- If `--skip-chimera` is enabled, this step is skipped.
- The script also skips de novo screening automatically when fewer than 3 eligible consensus sequences are available, and records a warning.

VSEARCH is therefore required for the default workflow, but not when chimera screening is explicitly skipped. Even when VSEARCH is installed, the script automatically skips the actual screening step if fewer than three eligible consensus sequences are available.

### Step 7. Read remapping to non-chimeric consensus sequences — minimap2

The primer-trimmed reads are remapped against the non-chimeric consensus sequences using minimap2 with the ONT preset (`-x map-ont`). Secondary alignments are retained for the ambiguity assessment.

A read is eligible for assignment only when it meets all three default thresholds:

- Sequence identity: at least 0.85 (85%).
- Read coverage: at least 0.80 (80%) of the read.
- Mapping quality: MAPQ at least 5.

### Step 8. Assignment filtering and relative abundance

When a read has more than one qualifying alignment, the script compares the identity of the best and second-best alignments.

- If the identity difference is less than 0.01 (one percentage point), the read is classified as ambiguous and is not assigned.
- Otherwise, the read is assigned to the best-matching consensus.
- Reads without a qualifying alignment are not assigned.

Relative abundance is calculated for each accepted cluster as:

`reads assigned to the cluster / total unambiguously assigned reads.`

Therefore, the reported relative abundance is based on the reads assigned after remapping and ambiguity filtering, not on all raw reads or all trimmed reads.

### Step 9. Final outputs and report

The pipeline writes the final abundance table, processing metrics, log, consensus FASTA files, and an HTML report. The report summarizes read counts across processing stages, QC statistics, cluster support, remapping counts, relative abundance, and warnings.

Interpretation limit: the script explicitly reports that no taxonomic identification was performed. A predominant cluster is the consensus with the largest number of unambiguously assigned reads; it should not automatically be interpreted as a sponge, an epibiont, or a particular taxon without independent taxonomic evidence.

####################################################################################################################################################################################################################################

## 3. Software requirements and version information

### Required software

| Software | Role in the workflow | Requirement |
|---|---|---|
| Python 3 | Runs the pipeline and generates reports and tables using the standard library. | Required |
| NanoFilt | Mean-quality and read-length filtering. | Required |
| Cutadapt | Linked-primer detection and trimming. | Required |
| NGSpeciesID | ONT read clustering and consensus generation. | Required |
| SPOA | Partial-order alignment used by NGSpeciesID to build draft consensus sequences. | Required by NGSpeciesID for consensus generation |
| Medaka | Consensus polishing, invoked by NGSpeciesID through `--medaka`. | Required for the configured consensus-polishing workflow |
| minimap2 | Remapping trimmed reads to non-chimeric consensus sequences. | Required |
| VSEARCH | De novo chimera screening with UCHIME. | Required by the dependency check unless `--skip-chimera` is used |

The script uses Python standard-library modules for FASTQ handling, QC summaries, file management, parsing, and report generation. It does not require a separate Python plotting or reporting package.

### Versions

The pipeline's own version is 1.0.0 (`VERSION = "1.0.0"`).

The following external-tool versions were confirmed in the user's Ubuntu `phylo_env` Python virtual environment (`venv`) on 3 December 2026:

| Software | Confirmed version |
|---|---:|
| NanoFilt | 2.8.0 |
| Cutadapt | 5.2 |
| NGSpeciesID | 0.5.0 |
| Medaka | 2.3.0 |
| minimap2 | 2.27-r1193 |
| VSEARCH | 2.30.0 (`v2.30.0_linux_x86_64`) |

####################################################################################################################################################################################################################################

## 4. Input preparation and prerequisites

### 4.1 Prepare one FASTQ file per sample and amplicon

The script accepts a single input file per run. If the sequencing output for one sample and one marker/amplicon is split across multiple FASTQ files (for example, multiple sequencing chunks), combine those files into a single FASTQ before running the pipeline.

- For uncompressed FASTQ files, use the exact files belonging to the same sample and marker:

- For compressed FASTQ files, decompress and concatenate them into one FASTQ:

Do not combine different biological samples, barcodes, markers, amplicons, or primer pairs in the same input file. Run the pipeline separately for each sample/marker combination. Check that the input file contains complete FASTQ records and that the sequence and quality strings have matching lengths; the script performs basic FASTQ validation.

### 4.2 Confirm primer sequences

Provide the forward and reverse primer sequences using `-f` and `-r`. IUPAC nucleotide codes are accepted. Use the primer pair corresponding to the amplicon represented in the input FASTQ.

### 4.3 Install and check external tools

Ensure that the required executables are installed and available in the system `PATH`. The script checks for NanoFilt, Cutadapt, NGSpeciesID, and minimap2; it also checks for VSEARCH unless chimera screening is disabled. NGSpeciesID also requires SPOA for draft-consensus generation, and Medaka should be available because the pipeline invokes NGSpeciesID with `--medaka`.

The current pipeline script does not explicitly pre-check SPOA or Medaka. Confirm both separately with `which spoa`, `spoa --version`, `which medaka`, and `medaka --version`. The script does not enforce minimum tool versions.

### 4.4 Choose filtering limits

The user does not need to know the expected amplicon length to run the pipeline: if both `-s` and `-m` are omitted, the script estimates read-length limits from the raw-read modal distribution. If a biologically justified custom range is preferred, provide both values and ensure that the minimum is smaller than the maximum.

### 4.5 Check output-directory availability

By default, results are written to a directory next to the input file, named `<sample>_sponge_pipeline`. Alternatively, specify a directory with `-o`. If the selected output directory already exists and is not empty, the pipeline stops unless `--force` is supplied. Use `--force` only when reusing that directory is intentional.

####################################################################################################################################################################################################################################

## 5. Output structure

The output directory contains the following main components:

| Path or file | Contents |
|---|---|
| `01_qc/` | Initial QC metadata, including raw-read statistics and detected tool-version information. |
| `02_filtered/` | FASTQ reads retained by NanoFilt. |
| `03_primers/` | Primer-trimmed FASTQ and Cutadapt JSON report. |
| `04_clustering/ngspeciesid/` | NGSpeciesID clustering and consensus-generation outputs. |
| `05_consensus/` | Collected, candidate, low-support, non-chimeric, chimeric, and predominant consensus FASTA files, plus UCHIME output when run. |
| `06_remap/` | Minimap2 alignment output in PAF format. |
| `cluster_abundance.tsv` | Per-cluster initial support, remapped reads, relative abundance, consensus length, and spurious/chimera status. |
| `metrics.json` | Run parameters, QC metrics, tool-version information, counts, and warnings. |
| `pipeline.log` | Commands and execution messages. |
| `report.html` | Summary report for the run. |

By default, the script removes the NGSpeciesID `sorted.fastq` intermediate file at the end of a successful run. Use `--keep-intermediate` to retain that file. This option does not preserve every intermediate file produced by all tools.

####################################################################################################################################################################################################################################

## 6. Command-line arguments

The `sponge_amplicon_pipeline.py` script provides command-line arguments to configure input/output, filtering, primer detection, consensus generation, chimera screening, remapping, and execution behavior.

### 6.1 Required arguments

| Flag | Long option | Description |
|---|---|---|
| `-i` | `--input` | Input FASTQ file containing reads from one sample/amplicon. |
| `-f` | `--forward-primer` | Forward primer sequence (5′–3′). IUPAC nucleotide codes are supported. |
| `-r` | `--reverse-primer` | Reverse primer sequence (5′–3′). IUPAC nucleotide codes are supported. |
| `-q` | `--quality` | `22` | Minimum mean Phred quality score used by NanoFilt. |
| `-o` | `--output` | `<input_directory>/<sample>_sponge_pipeline` | Output directory for pipeline results. |

### 6.2 Optional arguments

#### Read quality and length filtering

| Flag | Long option | Default | Description |
|---|---|---|---|
| `-q` | `--quality` | `22` | Minimum mean Phred quality score used by NanoFilt. |
| `-s` | `--min-length` | Automatic | Minimum read length (bp) before primer trimming. |
| `-m` | `--max-length` | Automatic | Maximum read length (bp) before primer trimming. |

Note: `-s` and `-m` must be supplied together. If both are omitted, the pipeline estimates the limits from the raw-read modal-bin center using ±10%.

#### Primer detection and trimming

| Flag | Long option | Default | Description |
|---|---|---|---|
| — | `--primer-error-rate` | `0.20` | Maximum error rate allowed by Cutadapt during primer detection. |
| — | `--primer-min-overlap` | `10` | Minimum primer-match overlap (bp) required by Cutadapt. |

The linked-primer strategy retains the sequence between the primer pair. Reads without the expected pair are discarded.

#### Clustering and consensus generation

| Flag | Long option | Default | Description |
|---|---|---|---|
| `-t` | `--threads` | Up to `8` | Number of CPU threads passed to supported tools. |
| — | `--abundance-ratio` | `0.005` | Minimum relative read fraction used by NGSpeciesID for consensus generation (0.5%). |
| — | `--min-cluster-reads` | `3` | Minimum absolute read support required to retain a consensus as a candidate. |
| — | `--medaka-model` | Automatic | Medaka model used for consensus polishing; if omitted, Medaka attempts automatic selection. |

#### Chimera detection

| Flag | Long option | Default | Description |
|---|---|---|---|
| — | `--skip-chimera` | Disabled | Skips de novo chimera screening with VSEARCH/UCHIME. |

#### Read remapping and assignment

| Flag | Long option | Default | Description |
|---|---|---|---|
| — | `--min-remap-identity` | `0.85` | Minimum sequence identity required for read-to-consensus alignment (85%). |
| — | `--min-remap-coverage` | `0.80` | Minimum fraction of the read covered by the alignment (80%). |
| — | `--min-mapq` | `5` | Minimum mapping quality (MAPQ) required for read assignment. |
| — | `--assignment-delta` | `0.01` | Minimum identity difference between the best and second-best alignments required for unambiguous assignment (one percentage point). |

### 6.3 Execution control options

| Flag | Description |
|---|---|
| `--force` | Allows execution in an output directory that already contains files. |
| `--keep-intermediate` | Retains the intermediate `sorted.fastq` file generated by NGSpeciesID. |
| `--dry-run` | Validates the input and displays planned commands without running the external tools. |
| `--version` | Displays the pipeline version and exits. |
| `-h`, `--help` | Displays the command-line help message and exits. |


####################################################################################################################################################################################################################################

## 7. Usage examples

### Basic execution

```bash
python3 sponge_amplicon_pipeline.py \
    -f FORWARD_PRIMER_SEQUENCE \
    -r REVERSE_PRIMER_SEQUENCE \
    -q 22 \
    -0 sample_results
```

### Execution with custom filtering parameters

```bash
python3 sponge_amplicon_pipeline.py \
    -i sample.fastq \
    -f FORWARD_PRIMER_SEQUENCE \
    -r REVERSE_PRIMER_SEQUENCE \
    -q 22 \
    -s 400 \
    -m 1200 \
    -t 8 \
    -o sample_results
```

### Execution with custom consensus and remapping parameters

```bash
python3 sponge_amplicon_pipeline.py \
    -i sample.fastq \
    -f FORWARD_PRIMER_SEQUENCE \
    -r REVERSE_PRIMER_SEQUENCE \
    -q 22 \
    --abundance-ratio 0.005 \
    --min-cluster-reads 3 \
    --min-remap-identity 0.85 \
    --min-remap-coverage 0.80 \
    --min-mapq 5
    -o sample_results
```

### Display available arguments

```bash
python3 sponge_amplicon_pipeline.py --help
```

### Simulate execution

```bash
python3 sponge_amplicon_pipeline.py \
    -i sample.fastq \
    -f FORWARD_PRIMER_SEQUENCE \
    -r REVERSE_PRIMER_SEQUENCE \
    --dry-run
```

Note about `--dry-run`: in the current implementation, this option prints a simplified set of planned commands. It should be treated as a preview, not as a complete, exact reproduction of every command and parameter used during a normal run.
