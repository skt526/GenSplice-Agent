# GenSplice-Agent 🧬

> **Automated RNA-seq Alternative Splicing Analysis, Isoform Functional Annotation & Interactive Reporting Pipeline**

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![rMATS 4.3+](https://img.shields.io/badge/rMATS-4.3.0+-green.svg)](https://rnaseq-mats.sourceforge.net/)
[![STAR 2.7+](https://img.shields.io/badge/STAR-2.7.11a+-orange.svg)](https://github.com/alexdobin/STAR)

`GenSplice-Agent` is a fully automated, end-to-end computational pipeline for differential alternative splicing quantification and functional validation from raw RNA-seq data. It streamlines quality control (`fastp`), splice-aware genome alignment (`STAR`), gene-level differential expression (`featureCounts` / DESeq2 / CPM), and event-level alternative splicing quantification (`rMATS`). 

The pipeline produces a self-contained, interactive Light Mode HTML dashboard (`gensplice_report.html`) that synchronizes an Alternative Splicing Volcano Plot, dynamic threshold sliders, exon-intron Sashimi plots, sample-level replicate profiles, transcript functional impairment evaluation, and live NCBI/PubMed literature querying.

---

## 🌟 Key Capabilities

- **Automated Upstream Orchestration**: Single-command execution from raw FASTQ files to an interactive HTML report, with automatic read-type (single-end / paired-end) and average read length detection.
- **Alternative Splicing Volcano Framework**: Real-time 2D Volcano Plot ($\Delta\text{PSI}$ vs. $-\log_{10}\text{FDR}$) with shaded significance zones (Inclusion Favored, Exclusion Favored, Non-Significant Background).
- **Dynamic Threshold Control**: Client-side reactive sliders for $\Delta\text{PSI}$ effect size and rMATS FDR significance, instantly updating event counts, candidate gene sets, and downstream visualizations.
- **Sample-Level Replicate PSI & Junction Depth Profile**: Decomposes biological replicate concordance, mean PSI values, and stacked raw Inclusion Junction Counts (IJC) vs. Skipping Junction Counts (SJC), preserving missing (`NA`) replicates without index shifts.
- **Reference-Grounded Spliced ORF Translation & NMD Prediction**: Reconstructs competing inclusion and exclusion spliced mRNA isoforms directly from the reference genome FASTA (`pyfaidx`) and GTF CDS annotations, translates reading frames in a $\Delta\text{PSI}$-direction-aware manner, locates *de novo* premature termination codons (PTCs), and evaluates canonical 50–55 nt exon-junction complex (EJC) Nonsense-Mediated mRNA Decay (NMD) rules.
- **Synchronized Multi-Card Navigation**: Selecting a gene in the Volcano plot, table, or dropdown instantly updates the Sashimi plot, Replicate profile, Isoform matrix, and live NCBI/PubMed literature.
- **Fault-Tolerant Checkpointing**: Granular stage tracking (`pipeline_checkpoint.json`) allows interrupted runs to resume seamlessly. Previous outputs are automatically archived with timestamps (`outputs_{YYMMDD}_{HHMMSS}/`).

---

## 🚦 Quickstart Workflow

### 1. Installation & Environment Setup
Clone the repository and install all required bioinformatics tools and Python dependencies via Conda:
```bash
git clone https://github.com/skt526/GenSplice-Agent.git
cd GenSplice-Agent
./install
```

### 2. Reference Genome Preparation
Download and index Ensembl reference genomes (FASTA, GTF, and STAR 2-pass index). Both **Human** (*Homo sapiens*, GRCh38) and **Mouse** (*Mus musculus*, GRCm39) are supported:
```bash
./ref
```
*(Select `1` for Human or `2` for Mouse in the interactive terminal menu, or pass arguments directly: `./ref human`)*

### 3. Place Input FASTQ Files
Organize your raw sequencing files into the `inputs/control` and `inputs/treatment` directories:
```text
inputs/
├── control/
│   ├── control_rep1_1.fq.gz
│   └── control_rep1_2.fq.gz
└── treatment/
    ├── treatment_rep1_1.fq.gz
    └── treatment_rep1_2.fq.gz
```

### 4. Execute the Pipeline
Run the main pipeline wrapper:
```bash
./GenSplice
```
*(Alternatively, execute directly via Python: `python run_pipeline.py`)*

Useful execution flags:
- `./GenSplice --dry-run`: Validate FASTQ pairing, reference paths, and tool installation without executing alignment or archiving existing outputs.
- `./GenSplice --report-only`: Regenerate `outputs/gensplice_report.html`, `outputs/manuscript_metrics_summary.json`, and `outputs/pipeline_provenance.json` directly from existing `03_deg/` and `04_rmats/` tables without re-running alignment or splicing quantification.

Once complete, open `outputs/gensplice_report.html` in any modern web browser.

---

## 📦 Software Stack & Dependencies

All dependencies are automatically managed via the `gensplice-agent` Conda environment:

| Category | Tool / Package | Recommended Version | Purpose |
| :--- | :--- | :--- | :--- |
| **Upstream QC** | `fastp` | `>= 0.23.4` | Adapter trimming, poly-G filtering, QC reporting |
| **Alignment** | `STAR` | `>= 2.7.11a` | 2-pass splice-aware reference genome mapping |
| **Quantification** | `subread` (`featureCounts`) | `>= 2.0.6` | Strand-aware gene-level fragment summarization |
| **DEG Engine** | `pydeseq2` / `scipy` | `>= 0.4.0` | Negative Binomial dispersion shrinkage & log2(CPM+1) fallback |
| **Splicing Engine** | `rMATS-turbo` (`rmats.py`) | `>= 4.3.0` | Splicing event detection (SE, RI, MXE, A5SS, A3SS) |
| **Sequence & ORA** | `pyfaidx` / `gseapy` | `>= 0.7.0` | Indexed FASTA ORF translation & offline GMT / Enrichr ORA |
| **Data Processing** | `polars` / `pandas` | `>= 0.20.0` | High-throughput columnar table processing & filtering |
| **Interactive UI** | `plotly` | `>= 5.20.0` | Client-side reactive HTML visualization |

---

## 📁 Directory Architecture

```text
GenSplice-Agent/
├── install                 # One-click environment builder & hardware optimizer
├── ref                     # Reference genome downloader & STAR index builder
├── GenSplice               # Main pipeline execution entry point
├── run_pipeline.py         # 6-step pipeline orchestrator
├── config.yaml             # User-configurable pipeline settings
├── config.py               # Theme colors, cutoffs, and default parameters
├── environment.yml         # Conda environment specification
│
├── core/                   # Core computational modules
│   ├── fastq_detector.py   # Automatic sample discovery and pair matching
│   ├── fastp_parser.py     # Average read length auto-detection from QC JSON
│   ├── deg_calculator.py   # Gene expression quantification & FDR calculation
│   ├── deg_loader.py       # DEG table loader & Ensembl-to-symbol mapping
│   ├── rmats_loader.py     # Multi-replicate rMATS event parser & noise filter
│   ├── merger.py           # Splicing status classification & data merger
│   ├── isoform_annotator.py# CDS frame shift, PTC projection, & NMD evaluator
│   └── enrichment.py       # Genuine GO & KEGG enrichment query engine
│
├── visualizer/             # Interactive plotting & report generator
│   ├── as_volcano_plot.py  # Alternative Splicing Volcano Plot builder
│   ├── exon_structure.py   # 2D Sashimi-style exon-intron structure renderer
│   └── report_exporter.py  # Standalone Light Mode HTML dashboard exporter
│
├── inputs/                 # Input FASTQ directories
│   ├── control/            # Control group FASTQ files (.fq.gz, .fastq.gz)
│   └── treatment/          # Treatment group FASTQ files (.fq.gz, .fastq.gz)
│
├── {organism}-ref/         # Reference genome (FASTA, GTF) & STAR index
│
└── outputs/                # Analysis outputs & interactive report
    ├── 01_clean_fq/        # fastp trimmed FASTQ files & HTML/JSON QC reports
    ├── 02_aligned_bam/     # STAR coordinate-sorted BAM files
    ├── 03_deg/             # featureCounts matrix & full deg_result.csv
    ├── 04_rmats/           # rMATS JC/JCEC output files for all 5 event types
    ├── pipeline_checkpoint.json       # Granular stage execution checkpoints
    ├── pipeline_provenance.json       # Tool versions, statistical engine & parameter provenance
    ├── manuscript_metrics_summary.json # Reproducible summary counts (significant AS, non-DEG AS, NMD)
    ├── pipeline_status.log            # Timestamped operational logs
    └── gensplice_report.html          # Standalone interactive report dashboard
```

---

## 📥 Input Data Specifications

Place your sequencing files into `inputs/control` and `inputs/treatment`. Supported naming patterns:

### 1. Paired-End Reads & Multi-Lane Splits (Auto-Paired & Merged)
- Illumina standard: `*_R1_001.fastq.gz` / `*_R2_001.fastq.gz`
- Multi-lane Illumina splits: `*_L001_R1_001.fastq.gz` + `*_L002_R1_001.fastq.gz` (automatically concatenated per biological replicate prior to QC/alignment)
- Shorthand standard: `*_R1.fastq.gz` / `*_R2.fastq.gz`
- SRA / EBI standard: `*_1.fq.gz` / `*_2.fq.gz` or `*_1.fastq.gz` / `*_2.fastq.gz`

### 2. Single-End Reads
- Single-end biological replicates (e.g. `ctrl_rep_1.fq.gz`, `ctrl_rep_2.fq.gz`, `ctrl_rep_3.fq.gz` or `SRR12345.fq.gz`) are automatically distinguished from paired-end mate pairs (`_1`/`_2`), or can be explicitly enforced via `inputs.read_type: "single"` in `config.yaml`. The pipeline configures `fastp`, `STAR`, `featureCounts`, and `rMATS` (`-t single`) accordingly.

### 3. File Integrity Verification
Before executing QC or alignment, the orchestrator validates gzip compression integrity (`gzip -t`) to catch incomplete downloads or truncated files early.

---

## ⚙️ Configuration (`config.yaml`)

Pipeline parameters can be customized via `config.yaml`:

```yaml
system:
  total_ram_gb: 16                  # Total available system memory (GB)
  star_bam_sort_ram_gb: 12          # Memory allocated for STAR BAM sorting (GB)
  assigned_threads: 0               # Thread count (0 = auto-allocate 80% CPU cores)

reference:
  organism: "human"                 # "human" (GRCh38) or "mouse" (GRCm39)
  ref_dir: "./human-ref"
  fasta: "./human-ref/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
  gtf: "./human-ref/Homo_sapiens.GRCh38.113.gtf"
  star_index: "./human-ref/star_index"

splicing:
  min_junction_reads: 10            # Minimum total junction reads across replicates
  delta_psi_cutoff: 0.10            # Default |ΔPSI| effect size threshold
  fdr_cutoff: 0.05                  # Default rMATS FDR significance threshold
  novel_splice_sites: true          # Pass --novelSS to rMATS-turbo to leverage STAR 2-pass novel junctions
  count_type: "JC"                  # "JC" (junction counts only) or "JCEC" (junction + exon counts)

inputs:
  base_dir: "./inputs"
  control_dir: "./inputs/control"
  treatment_dir: "./inputs/treatment"
  lib_type: "fr-unstranded"         # "fr-unstranded", "fr-firststrand", or "fr-secondstrand"
  read_type: "auto"                 # "auto", "paired", or "single"
  paired_samples: false             # Set true only for matched-donor / paired experimental designs

report:
  ncbi_email: "your_email@institution.edu" # Contact email sent with live NCBI E-utilities queries
```

---

## 📊 Interactive HTML Report Dashboard

The generated report (`outputs/gensplice_report.html`) is completely standalone (no web server required) and provides six synchronized analysis cards:

1. **Alternative Splicing Volcano Plot & Control Panel**:
   - Interactive Plotly volcano plot displaying $\Delta\text{PSI}$ vs. $-\log_{10}\text{FDR}$.
   - Live sliders for $\Delta\text{PSI}$ and FDR recalculate event classifications and KPI metrics on the fly.
   - One-click export of filtered splicing target tables to CSV.
2. **Visual Exon-Intron Sashimi Plot**:
   - Displays event-specific genomic architecture (SE, RI, MXE, A5SS, A3SS).
   - Shows inclusion/exclusion junction arcs annotated with raw junction read counts.
   - Multi-event selector allows switching between multiple splicing events on the same gene.
3. **Sample-Level Replicate PSI & Junction Depth Profile**:
   - Replicate-level PSI bar charts and stacked IJC vs. SJC read depth charts.
   - Biological replicate concordance metric (e.g. `100% Concordant`).
   - Detailed sample table showing individual replicate values and deviations from group means.
4. **Event-Level Isoform Annotation & NMD Matrix**:
   - Reconstructs competing inclusion/exclusion spliced mRNAs using GTF exon/CDS annotations and indexed FASTA sequences (`pyfaidx`).
   - Evaluates CDS reading frame shifts vs. in-frame variations in a $\Delta\text{PSI}$-direction-aware manner (distinguishing productive canonical ORF restoration from frameshift/truncation loss-of-function).
   - Translates spliced ORFs to locate *de novo* premature termination codons (PTCs) and applies the canonical 50–55 nt EJC NMD rule (`> 50 nt` upstream of the final exon–exon junction).
5. **Synchronized NCBI Gene Details & Live NIH PubMed Explorer**:
   - Live querying of NCBI Gene metadata (official gene name, chromosomal location, functional summary).
   - Real-time PubMed literature search via NIH E-utilities API displaying recent peer-reviewed publications.

---

## 🛡️ Reliability & Data Integrity

- **Strict Empirical Data**: Synthetic or mock data generation has been removed from all modules. All metrics, p-values, junction counts, and gene models derive strictly from the user's input data and official reference annotations.
- **glibc Memory Protection**: rMATS post-stage includes an automated single-thread retry mechanism to prevent C-heap memory corruption on high-core Linux systems.
- **Polars Order Determinism**: Splicing event prioritization enforces `maintain_order=True` across multithreaded operations to ensure fully reproducible target ranking.
- **Safe Coordinate Parsing**: Robust coordinate parsing protects downstream isoform consequence evaluation from unformatted or novel junction annotations.

---

## 📄 License & Citation

GenSplice-Agent is released under the **MIT License**.

If you use GenSplice-Agent in your research, please cite:
- **STAR**: Dobin et al., *Bioinformatics* (2013). doi:10.1093/bioinformatics/bts635
- **rMATS**: Shen et al., *PNAS* (2014). doi:10.1073/pnas.1419161111
- **fastp**: Chen et al., *Bioinformatics* (2018). doi:10.1093/bioinformatics/bty560
