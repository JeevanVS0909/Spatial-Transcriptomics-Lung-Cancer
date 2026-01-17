# Spatial Transcriptomics Analysis – Lung Cancer

## Project Overview

This repository provides a **complete spatial transcriptomics pipeline** for lung cancer tissue sections. It integrates:

- STAR-based alignment of FASTQ reads
- Scanpy-based analysis of Visium spatial transcriptomics data
- Quality control, normalization, HVG selection, PCA, clustering
- UMAP and spatial visualization
- Marker gene analysis per cluster
- Cell type annotation
- KEGG pathway enrichment using GSEApy
- Automated HTML report generation
- Docker and Conda support for reproducible workflows

## Folder Structure

D:/spatial Transcriptomics/Lung Cancer/
├── Input/ # Raw FASTQ & spatial Visium matrices
│ └── data/
├── reference/ # Reference genome and GTF files
│ └── STAR_index/
├── \_STARtmp/ # STAR intermediate files
├── output/ # Pipeline outputs (figures, H5AD, CSV)
│ ├── figures/
│ └── kegg_enrichment/
├── star_pipeline.py # Main spatial transcriptomics pipeline
├── Dockerfile # Containerized environment
├── environment.yml # Conda environment
├── requirements.txt # Python dependencies
├── .dockerignore
└── README.md
