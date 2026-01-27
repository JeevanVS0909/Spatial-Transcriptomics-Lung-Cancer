**🧬 STAR + Spatial Transcriptomics Analysis Pipeline (Docker-enabled)**

A fully automated, end-to-end spatial transcriptomics pipeline integrating STAR alignment, 10x Visium spatial data, Scanpy-based analysis, marker gene discovery, KEGG pathway enrichment, and HTML report generation — fully reproducible using Docker.

Designed for PhD-level research, publication-ready outputs, and high reproducibility.

**📌 Key Features**
✔ STAR alignment from raw FASTQ
✔ Automatic STAR genome index generation
✔ 10x Visium spatial transcriptomics analysis
✔ QC, normalization, HVG selection, PCA
✔ Leiden clustering and UMAP
✔ Spatial domain visualization
✔ Marker gene detection (Wilcoxon)
✔ Manual biological cell-type annotation
✔ KEGG pathway enrichment (GSEApy)
✔ Automatic HTML report generation
✔ Intelligent step skipping
✔ Docker-based reproducibility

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

**🔧 Requirements**
🔹 System Requirements

Linux / macOS (recommended)

≥16 GB RAM (Visium data is memory-intensive)

≥8 CPU cores recommended

🔹 Software Dependencies

| Tool       | Version |
| ---------- | ------- |
| Python     | ≥3.9    |
| STAR       | ≥2.7    |
| Scanpy     | ≥1.9    |
| GSEApy     | ≥1.0    |
| Pandas     | ≥1.5    |
| Matplotlib | ≥3.7    |


**🐳 Docker Support (Recommended)**

This pipeline is fully compatible with Docker for reproducibility and ease of deployment.

🔹 Build Docker Image

From the project root:

docker build -t spatial-star-pipeline .


Your existing Dockerfile is used as-is.

🔹 Run Pipeline Using Docker
docker run --rm \
  -v $(pwd)/Input:/workdir/Input \
  -v $(pwd)/reference:/workdir/reference \
  -v $(pwd)/output:/workdir/output \
  spatial-star-pipeline


✔ FASTQ, Visium, and reference data are mounted
✔ Outputs are written to output/ on host
✔ No dependency conflicts

**🧪 Input Data Requirements**

1️⃣ FASTQ Files

Paired-end naming convention:

sample_R1.fastq(.gz)
sample_R2.fastq(.gz)

2️⃣ Reference Genome (reference/)

genome.fa

genes.gtf

Must match Space Ranger reference.

3️⃣ Visium Data

Generated using 10x Space Ranger:

Input/filtered_feature_bc_matrix/

▶️ Running Without Docker (Optional)
python pipeline.py


Requires:

STAR in $PATH

Python ≥3.9

Scanpy, GSEApy, Pandas, Matplotlib

**📊 Output Summary**

📈 Figures

-> UMAP clusters
-> Spatial clusters
-> Marker genes
-> Cell-type annotations

🧪 Tables

-> Marker genes per cluster
-> KEGG enrichment per cluster

🧠 AnnData

-> visium_annotated.h5ad

🧾 HTML Report

output/report.html
✔ Ready for thesis / publication / sharing

🧬 Cell Type Annotation

Clusters are biologically annotated as:

{
 '0': 'Tumor cells',
 '1': 'Immune cells',
 '2': 'Fibroblasts',
 '3': 'Endothelial',
 '4': 'Lymphocytes',
 '5': 'Macrophages',
 '6': 'Normal epithelium',
 '7': 'Basal cells',
 '8': 'Stromal cells'
}


📝 Modify this mapping based on tissue type and marker genes.

**🧪 KEGG Pathway Enrichment**

Tool: GSEApy (Enrichr)

Database: KEGG_2021_Human

Input: Top 50 marker genes per cluster

Results stored in:

output/kegg_enrichment/

**🧾 HTML Report Contents**

Quality control metrics

Clustering overview

Marker gene tables & plots

Cell-type annotation

Spatial tissue visualization

KEGG pathway enrichment summary

Automatically generated in:

output/report.html

**🧹 Cleanup Policy**

The pipeline automatically removes:

Intermediate AnnData files

STAR log files

Only essential results are retained.

**🚀 Future Extensions**

Squidpy spatial autocorrelation

CNV inference (inferCNV / CopyKAT)

Cell–cell communication analysis

Multi-sample spatial integration

Singularity support for HPC
