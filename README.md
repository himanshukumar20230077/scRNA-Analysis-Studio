# Automated Single Cell Analysis Studio

A modular, interactive and reproducible platform for single-cell
RNA sequencing (scRNA-seq) analysis, from raw sequencing reads
to downstream biological interpretation.

**Bioinformatics Lab**  
Department of Biotechnology, MNNIT Allahabad, Prayagraj, INDIA

![Workflow](app/studio_assets/workflow.gif)

## Project Team

| Role | Name |
|---|---|
| Faculty Supervisor | Dr. ASHUTOSH MANI (Associate Professor) |
| Research Guidance - PhD Scholar | Ashish Kumar |
| Project Developer | Himanshu Kumar |

## Project Objectives

- Automate single-cell transcriptomic analysis.
- Provide a beginner-friendly research interface.
- Integrate established bioinformatics tools.
- Enable configurable and reproducible analysis.
- Reduce unnecessary computational work.
- Provide interpretable visualizations and downloadable reports.

## Analysis Workflow

| Module | Function | Technology |
|---|---|---|
| A | Data intake and metadata validation | Python |
| B | Raw-read quality control and quantification | FastQC, MultiQC, Cell Ranger |
| C | Downstream Analysis | Scanpy, AnnData |
| D | Differential gene expression | Sample-level pseudobulk analysis |
| E | Gene regulatory network analysis | pySCENIC, GRNBoost2, cisTarget, AUCell |
| F | Pathway enrichment and activity scoring | GSEApy, Decoupler |
| G | Interactive dashboard and reporting | Streamlit |

## Key Features

- FASTQ and precomputed count-matrix input.
- Input validation and paired-read identification.
- Automated upstream quality control.
- Cell Ranger gene expression quantification.
- Cell and gene filtering.
- Normalization and highly variable gene selection.
- PCA, neighborhood graph construction and UMAP.
- Leiden clustering and marker-gene identification.
- Replicate-aware differential expression.
- Gene regulatory network and regulon activity analysis.
- ORA, GSEA and pathway activity scoring.
- Configurable analysis parameters.
- Saved experiment history.
- Parameter export and reproducibility information.
- Count-matrix reuse for downstream reanalysis.
- Quality-gated execution and diagnostic messages.
- Downloadable plots, tables and analysis reports.
- Module-specific scientific theory and interpretation guides.

## Scientific Methodology

### Upstream Analysis

FastQC evaluates sequencing quality, MultiQC summarizes
quality-control reports, and Cell Ranger generates gene-by-cell
expression matrices from compatible raw FASTQ inputs.

### Downstream Analysis

Scanpy performs quality control, filtering, normalization,
log transformation, feature selection, dimensionality reduction,
clustering and marker-gene discovery.

Raw UMI counts are retained for appropriate downstream statistical
analysis.

### Differential Expression

Condition-level analysis uses sample-level pseudobulk aggregation
with replicate-aware statistical comparisons and Benjamini-Hochberg
multiple-testing correction.

Independent and paired experimental designs are supported.
Cells are not treated as independent biological replicates.

### Gene Regulatory Networks

External pySCENIC integrates GRNBoost2, cisTarget motif enrichment
and AUCell regulon scoring.

A separately identified demonstration mode is available.
External analysis requires compatible references and an isolated
pySCENIC environment. External failures are not silently replaced
with demonstration results.

### Pathway Analysis

- Directional Over-Representation Analysis (ORA).
- Preranked Gene Set Enrichment Analysis (GSEA).
- Descriptive pathway activity scoring using Decoupler.
- Support for versioned local GMT gene-set libraries.

The built-in demonstration gene sets are not a comprehensive
biological pathway database.

## Software Architecture

    User Interface
          |
    Streamlit Dashboard
          |
    Input Validation and Configuration
          |
    Analysis Execution Worker
          |
    Scientific Analysis Modules
          |
    Quality Gates and Result Storage
          |
    Visualizations and Reports

## Technology Stack

- Python
- Streamlit
- Scanpy and AnnData
- NumPy, Pandas and SciPy
- Matplotlib and Seaborn
- FastQC and MultiQC
- Cell Ranger
- pySCENIC
- GSEApy and Decoupler
- Conda
- Git and GitHub
- Pytest

## Directory Structure

    app/           Dashboard and interface assets
    pipeline/      Scientific analysis modules
    configs/       Default parameters and thresholds
    environments/  Conda environment definitions
    scripts/       Execution and utility scripts
    tests/         Automated verification tests
    workflows/     Workflow execution scripts
    docs/          Project documentation
    data/          Local input datasets and references
    runs/          Experiment-specific outputs
    results/       Analysis outputs
    logs/          Execution logs

Private research data, personal photographs, genome references
and generated results are excluded from the repository.

## Installation

A Linux system with Conda is recommended.

Review the environment definitions before installation:

    environments/env_main.yml
    environments/env_pyscenic.yml

Create the environments using:

    conda env create -f environments/env_main.yml
    conda env create -f environments/env_pyscenic.yml

Activate the main environment using the name specified
in its environment definition.

FastQC, MultiQC, Cell Ranger and compatible reference databases
must be configured separately where required.

Existing installations do not need to recreate their environments.

## Launch Dashboard

From the project root, with the main environment activated:

    PYTHONPATH="$PWD" python -m streamlit run app/lab_dashboard.py \
        --server.address 127.0.0.1 \
        --server.port 8507 \
        --theme.base light \
        --theme.primaryColor "#087E8B"

Open in a web browser:

    http://127.0.0.1:8507

## Automated Testing

Run the verification suite:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    MKL_NUM_THREADS=1 python -m pytest -q

### Latest recorded regression test

| Metric | Result |
|---|---|
| Test date | December 5, 2026 |
| Tests passed | 63 |
| Tests failed | 0 |
| Warnings | 13 |
| Execution time | 40.12 seconds |

Warnings include plotting and dependency deprecations,
as well as sparse-matrix densification.

## Real Dataset Verification

The upstream and downstream workflows were tested using a
public human PBMC single-cell sequencing dataset.

| Metric | Observed result |
|---|---|
| Estimated cells | 1,222 |
| Reference genes | 36,601 |
| Sequencing reads | 66,601,887 |
| Cells retained after filtering | 1,171 |
| Genes retained after filtering | 20,174 |
| Highly variable genes | 2,000 |
| Leiden clusters | 14 |

FastQC, MultiQC, Cell Ranger and downstream Scanpy processing
were successfully executed.

The single-donor dataset does not support independent
condition-level differential expression.

## Reproducibility

Experiment-specific outputs retain configurations, quality
thresholds, execution status, logs and analysis artifacts.

The dashboard provides recorded analysis parameters and
configuration export. Settings changes apply to new experiments
rather than overwriting previous results.

## System Requirements

Hardware requirements depend on dataset size and analysis modules.

Raw FASTQ processing and regulatory network inference can require
substantial CPU, RAM and storage resources.

Local storage policies and quality checks are applied before
expensive processing. Available disk space does not guarantee
that all datasets can be processed successfully.

## Deployment

The application is designed for local Linux workstation deployment.

Scientific tools, reference genomes and datasets remain on
the analysis workstation.

GitHub is used for source-code version control, not for
storing private research datasets or executing large analyses.

External network deployment requires administrator approval,
authentication, access controls, secure communication and
resource management.

## Current Limitations

- Full-scale resource validation remains necessary.
- Large matrices may encounter memory constraints.
- Independent biological replicates are required for
  condition-level statistical inference.
- External pySCENIC requires compatible reference databases.
- Real PBMC pySCENIC execution remains to be validated.
- Count-matrix reanalysis requires live execution validation.
- Individual module-only recalculation is not yet implemented.
- Comprehensive biological pathway libraries require
  separately sourced and validated gene sets.
- Automated tests do not establish complete biological validity.

## Data Privacy

Do not commit raw sequencing data, private metadata,
research outputs, credentials, personal photographs or
restricted reference resources to version control.

Institutional branding and photographs require appropriate
permission before public distribution.

## Intended Use

This project is developed for academic research and education.
It is not a clinically validated diagnostic system.

## Acknowledgements

The project integrates established open-source bioinformatics
libraries and separately distributed scientific tools.
Their respective licenses and citation requirements apply.
