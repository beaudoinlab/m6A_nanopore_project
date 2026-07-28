# Single-molecule m6A profiling reveals position-dependent mRNA regulation and non-canonical roles for Ythdf2 in early embryogenesis

This repository contains the analysis, plots and outputs, accompanying the manuscript  "**Single-molecule m6A profiling reveals position-dependent mRNA regulation and non-canonical roles for Ythdf2 in early embryogenesis**"

## Overview

!['Graphical Abstract'](graphical_abstract.png)

The maternal-to-zygotic transition (MZT) depends on the precise and timely regulation of maternal mRNAs, with N6-methyladenosine (m6A) acting as a central regulator of this process. Here we apply nanopore direct RNA sequencing across the zebrafish MZT to simultaneously resolve m6A status at single-nucleotide resolution, poly(A) tail length, and isoform identity on each native mRNA molecule.

The nanopore direct RNA sequencing files were initially processed by [m6ABasecaller](https://github.com/novoalab/m6ABasecaller) to obtain the per-read and per-position tables containing data on methylated positions on the read, poly(A) tail length, and gene and isoform identity. These tables were then used as the background data for the analysis presented in this repository.

Additionally, this repository acts as an analytical framework for nanopore direct RNA sequencing that is transferable to any system where modification, isoform, and tail length must be read together on the same RNA molecule. 

This repository contains all Python, R scripts and Jupyter notebooks used to/for:

- Preprocessing the per-read tables and per-position tables
- Train models to understand the effect of mRNA features on methylation frequency
- Data transformation and grouping to compare between reads, isoforms and genes
- Map genome coordinates onto the transcript and vice-versa
- Generate plots and supplementary tables present in the manuscript

This repository **does not contain the raw sequencing data**, which are available through ENA (see manuscript for more details).
The large processed datasets (per-read and per-position datasets) are available through GEO (see manuscript for more details).

# Repository structure

```
├── notebooks/
│   ├── m6a_analysis_perposition_all.ipynb
│   ├── m6a_analysis_per_read_2hpf.ipynb
│   ├── m6a_analysis_per_read_4hpf.ipynb
│   ├── m6a_analysis_per_read_6hpf.ipynb
│   ├── DEseq2resultsGraphing.ipynb
│   ├── m6a_perread_plots.ipynb
|   └── perread_to_perpos.ipynb
|   
├── scripts/
|   ├── collectedDEseq2onMZTm6A.R      
|   ├── pAbox_m6A_readwise_isoform_visualisation.py
|   ├── collectedDEseq2onMZTm6AWTKO.R  
|   └── regionwise_pAbox_m6A_readwise_isoform_visualisation.py
|
├── cevbio/ # {Module for mapping transcript/genome coordinates}
|
├── plots_and_outputs/
│   ├── 
│   .
|   .   #{All plots and a few minor tables}
|   .
|   .__ 
|
├── LICENSE
|
└── README.md
```

# Code Description

| Notebook | Description |
|-----------|-------------|
| m6a_analysis_perposition_all.ipynb |Analyses the relationship between transcript features and m6A modification rate |
| m6a_analysis_per_read_2hpf.ipynb | Analyses the frequency of DRACH motifs at 2hpf, and their methylation proportions|
| m6a_analysis_per_read_4hpf.ipynb | Analyses the frequency of DRACH motifs at 4hpf, and their methylation proportions|
| m6a_analysis_per_read_6hpf.ipynb | Analyses the frequency of DRACH motifs at 6hpf, and their methylation proportions|
| DEseq2resultsGraphing.ipynb | Graphs DEseq2 results generated from R script |
| **m6a_perread_plots.ipynb** | Contains the bulk of the per-read analysis including but not limited to, read level analysis, isoform level analysis, GO analysis, WT-ythdf2 KO analysis, pA tail length analysis, etc.|
| perread_to_perpos.ipynb | Identify m6A positions that map to a single transcript ID at all 3 timepoints (2,4 and 6hpf) for the per-position analysis |

&nbsp;&nbsp;&nbsp;&nbsp; 

|Script| Description |
|------|-------------|
| collectedDEseq2onMZTm6A.R | Performs DEseq2 analysis on WT timecourse samples |
|collectedDEseq2onMZTm6AWTKO.R| Performs DEseq2 analysis on MZythdf2 and sibling WT samples |
|pAbox_m6A_readwise_isoform_visualisation.py| Creates the isoform plots by reads and presence of m6A, can also plot pA tail length (Can also plot boxplot of pA tail length comparison)|
|regionwise_pAbox_m6A_readwise_isoform_visualisation.py| Creates the isoform plots by reads and presence of m6A along with the pA tail length but grouped by region (Including box plot of pA length comparisons between regions)|

# Data

The preprocessed data and the supplementary datasets can be found in the GEO database (Accession code: [GSE341570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341570))

# Citations

**For the analysis and it's corresponding inference, please cite:**

S.A.Alshawi, A.Delgado-Tejedor, S.Madhavan, L.Llovera, R.Medina, C.Kontur, E.M.Novoa, J.D.Beaudoin. Single-molecule m6A profiling reveals position-dependent mRNA regulation and non-canonical roles for Ythdf2 in early embryogenesis. ([link](https://doi.org/10.64898/2026.07.03.736379)) 

