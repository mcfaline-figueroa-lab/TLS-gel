# TLS_gel

Analysis code accompanying **[Supramolecular hydrogel viscoelasticity regulates in situ tertiary lymphoid neogenesis](https://doi.org/10.64898/2026.07.20.739456)**.

<img width="1431" height="503" alt="Placeholder Scheme 1-01" src="https://github.com/user-attachments/assets/131d3d0f-839c-4065-a7e8-42ff330e51b6" />

## Overview

This study investigates how the viscoelastic properties of injectable liposomal hydrogels regulate in situ formation of tertiary lymphoid structures (TLSs). We compared soft and stiff hydrogels delivering CCL21 and LIGHT at comparable rates. Soft hydrogels promoted infiltration and remodeling, progressing toward vascularized, B-cell-rich TLS-like tissue, whereas stiff hydrogels sustained a myeloid-dominant niche.

This repository contains single-cell RNA-sequencing preprocessing and analysis scripts used in the study, including quality control, cell-type annotation, differential gene expression, gene-set analyses, and cell-cell communication analysis.

## Data availability

The single-cell RNA-sequencing data have been deposited in the NCBI Gene Expression Omnibus (GEO) under accession **[GSE356731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE356731)**. **The dataset is currently private.**

Mice received soft (C12) or stiff (C18) hydrogels containing TLS-inducing cargo. Hydrogels were collected after 7 or 14 days and processed for single-cell RNA sequencing.

### Sample organization and biological replicates

Each condition (`C12D7`, `C18D7`, `C12D14`, and `C18D14`) contains four sample identifiers (`S1`–`S4`) originating from three gel pools (`P1`–`P3`). Samples S1 and S2 originate from the same gel pool and therefore represent one biological replicate. The mapping below applies within each condition.

| Sample identifier(s) | Gel pool / biological replicate |
| :--- | :--- |
| S1 and S2 | P1 |
| S3 | P2 |
| S4 | P3 |

In the CDS metadata, `Sample` retains the original sample identifier, while `Sample_gelpool` identifies the gel pool within each condition. For example, `C12D7_S1` and `C12D7_S2` both map to `C12D7_P1`. For comparisons at the biological replicate level, samples were grouped using `Sample_gelpool`, giving **three biological replicates per condition (n = 3)**.

### GEO records

The seven GEO records below describe how the data were deposited. Some records contain multiple sample identifiers, and samples from the same gel pool can appear in separate records. Biological replication is defined by `Sample_gelpool`, as described above.

| Experiment | Samples | GEO accession | Analysis scripts |
| :--- | :--- | :--- | :--- |
| C12 and C18, day 7 | Gel pool 1: samples 1 and 2 | [GSM10244064](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244064) | [Analysis scripts](analysis_scripts/) |
| C12 and C18, day 7 | Gel pool 2: sample 3; gel pool 3: sample 4 | [GSM10244065](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244065) | [Analysis scripts](analysis_scripts/) |
| C12, day 14 | Gel pool 1: sample 1 | [GSM10244066](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244066) | [Analysis scripts](analysis_scripts/) |
| C12, day 14 | Gel pool 1: sample 2 | [GSM10244067](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244067) | [Analysis scripts](analysis_scripts/) |
| C12 and C18, day 14 | Gel pool 2: sample 3; gel pool 3: sample 4 | [GSM10244068](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244068) | [Analysis scripts](analysis_scripts/) |
| C18, day 14 | Gel pool 1: sample 1 | [GSM10244069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244069) | [Analysis scripts](analysis_scripts/) |
| C18, day 14 | Gel pool 1: sample 2 | [GSM10244070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10244070) | [Analysis scripts](analysis_scripts/) |

The GEO submission includes raw sequencing data through SRA and the following supplementary files:

- `GSE356731_RAW.tar`: matrix files in MTX/TSV format.
- `GSE356731_cds_all_libraries.RDS`: combined RDS object.
