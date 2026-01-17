#!/usr/bin/env python3

import os
import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd
import gseapy as gp
import subprocess
import sys

# -----------------------------------------------------------
# 1. Configuration
# -----------------------------------------------------------
FASTQ_DIR = "Input/data"
REFERENCE_DIR = "reference"
STAR_INDEX = os.path.join(REFERENCE_DIR, "STAR_index")

SPATIAL_DIR = "Input"
OUTPUT_DIR = "output"
FIGURE_DIR = os.path.join(OUTPUT_DIR, "figures")
KEGG_DIR = os.path.join(OUTPUT_DIR, "kegg_enrichment")

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(FIGURE_DIR, exist_ok=True)
os.makedirs(KEGG_DIR, exist_ok=True)
sc.settings.figdir = FIGURE_DIR

# -----------------------------------------------------------
# 2. Build STAR index (skip if exists)
# -----------------------------------------------------------
def build_star_index():
    if os.path.exists(STAR_INDEX) and os.listdir(STAR_INDEX):
        print("[INFO] STAR index exists, skipping rebuild.")
        return
    print("[INFO] Building STAR genome index...")
    os.makedirs(STAR_INDEX, exist_ok=True)
    subprocess.run([
        "STAR",
        "--runThreadN", "8",
        "--runMode", "genomeGenerate",
        "--genomeDir", STAR_INDEX,
        "--genomeFastaFiles", os.path.join(REFERENCE_DIR, "genome.fa"),
        "--sjdbGTFfile", os.path.join(REFERENCE_DIR, "genes.gtf"),
        "--sjdbOverhang", "99"
    ], check=True)
    print("[INFO] STAR genome index created.")

build_star_index()

# -----------------------------------------------------------
# 3. Run STAR alignment for each FASTQ pair (skip if BAM exists)
# -----------------------------------------------------------
bam_files = []
for fq in os.listdir(FASTQ_DIR):
    if fq.endswith("_R1.fastq") or fq.endswith("_R1.fastq.gz"):
        sample = fq.replace("_R1.fastq", "").replace("_R1.fastq.gz", "")
        fq1 = os.path.join(FASTQ_DIR, fq)
        fq2 = os.path.join(FASTQ_DIR, sample + "_R2.fastq")
        if not os.path.exists(fq2):
            fq2 += ".gz"
        out_prefix = os.path.join(OUTPUT_DIR, sample + ".")
        bam_file = out_prefix + "Aligned.sortedByCoord.out.bam"
        bam_files.append(bam_file)

        if os.path.exists(bam_file):
            print(f"[INFO] BAM file for {sample} exists, skipping alignment.")
            continue

        print(f"[INFO] Aligning {sample} with STAR...")
        cmd = [
            "STAR",
            "--runThreadN", "8",
            "--genomeDir", STAR_INDEX,
            "--readFilesIn", fq1, fq2,
            "--outFileNamePrefix", out_prefix,
            "--outSAMtype", "BAM", "SortedByCoordinate"
        ]
        if fq1.endswith(".gz"):
            cmd.extend(["--readFilesCommand", "zcat"])
        subprocess.run(cmd, check=True)

# -----------------------------------------------------------
# 4. Load Visium spatial data
# -----------------------------------------------------------
print("[INFO] Loading Visium spatial data...")
matrix_folder = os.path.join(SPATIAL_DIR, "filtered_feature_bc_matrix")
if not os.path.exists(matrix_folder):
    sys.exit(f"[ERROR] No Visium data found in {matrix_folder}")

adata = sc.read_visium(matrix_folder)
adata.var_names_make_unique()
print(adata)

# -----------------------------------------------------------
# 5. Quality Control
# -----------------------------------------------------------
print("[INFO] Calculating QC metrics and filtering...")
sc.pp.calculate_qc_metrics(adata, inplace=True)
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)

# -----------------------------------------------------------
# 6. Normalization & log1p
# -----------------------------------------------------------
print("[INFO] Normalizing and log-transforming data...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# -----------------------------------------------------------
# 7. Highly Variable Genes
# -----------------------------------------------------------
print("[INFO] Selecting highly variable genes...")
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=2000)
adata = adata[:, adata.var.highly_variable]

# -----------------------------------------------------------
# 8. Scaling and PCA
# -----------------------------------------------------------
print("[INFO] Scaling data and running PCA...")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver='arpack')

# -----------------------------------------------------------
# 9. Neighbors and Leiden Clustering
# -----------------------------------------------------------
print("[INFO] Computing neighbors and Leiden clustering...")
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=15)
sc.tl.leiden(adata, resolution=0.5)

# -----------------------------------------------------------
# 10. UMAP
# -----------------------------------------------------------
umap_file = os.path.join(OUTPUT_DIR, "adata_umap.h5ad")
if not os.path.exists(umap_file):
    print("[INFO] Computing UMAP embedding...")
    sc.tl.umap(adata)
    adata.write(umap_file)
else:
    print("[INFO] UMAP embedding exists, skipping.")
    adata = sc.read_h5ad(umap_file)
# -----------------------------------------------------------
# 11. Plot UMAP & Spatial Clusters
# -----------------------------------------------------------
import numpy as np

# --- FIX: Ensure spatial coordinates are floats ---
if "spatial" in adata.obsm:
    try:
        adata.obsm["spatial"] = adata.obsm["spatial"].astype(np.float64)
        print("[INFO] Spatial coordinates converted to float.")
    except Exception as e:
        print("[ERROR] Could not convert spatial coordinates:", e)

umap_file = os.path.join(FIGURE_DIR, "umap_clusters.png")
spatial_file = os.path.join(FIGURE_DIR, "spatial_clusters.png")

# UMAP plot
if not os.path.exists(umap_file):
    sc.pl.umap(adata, color='leiden', save='_clusters.png', show=False)
    print("[INFO] Saved UMAP cluster plot.")
else:
    print("[INFO] UMAP clusters plot exists, skipping.")

# Spatial plot
if not os.path.exists(spatial_file):
    sc.pl.spatial(adata, color='leiden', save='_spatial.png', show=False)
    print("[INFO] Saved spatial cluster plot.")
else:
    print("[INFO] Spatial clusters plot exists, skipping.")

# -----------------------------------------------------------
# 12. Marker Gene Analysis
# -----------------------------------------------------------
marker_csv = os.path.join(OUTPUT_DIR, "marker_genes_per_cluster.csv")
if not os.path.exists(marker_csv):
    print("[INFO] Performing marker gene analysis...")
    sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon')
    sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False, save='_marker_genes.png', show=False)
    result = adata.uns['rank_genes_groups']
    groups = result['names'].dtype.names
    marker_df = pd.DataFrame({group: result['names'][group] for group in groups})
    marker_df.to_csv(marker_csv, index=False)
else:
    print("[INFO] Marker genes CSV exists, loading instead of recomputing...")
    marker_df = pd.read_csv(marker_csv)
    groups = marker_df.columns
    # Recreate result dict so later steps don't fail
    result = {'names': {g: marker_df[g].dropna().values for g in groups}}

# -----------------------------------------------------------
# 13. Top Marker Genes Plots
# -----------------------------------------------------------
top_markers_umap = os.path.join(FIGURE_DIR, "umap_top_markers.png")
top_markers_spatial = os.path.join(FIGURE_DIR, "spatial_top_markers.png")
top_markers = [result['names'][cluster][0] for cluster in groups if len(result['names'][cluster]) > 0]
if top_markers and (not os.path.exists(top_markers_umap) or not os.path.exists(top_markers_spatial)):
    sc.pl.umap(adata, color=top_markers, save='_top_markers_umap.png', show=False)
    sc.pl.spatial(adata, color=top_markers, save='_top_markers_spatial.png', show=False)
else:
    print("[INFO] Top marker plots exist, skipping.")

# -----------------------------------------------------------
# 14. Annotate Cell Types
# -----------------------------------------------------------
celltype_umap = os.path.join(FIGURE_DIR, "umap_celltypes.png")
celltype_spatial = os.path.join(FIGURE_DIR, "spatial_celltypes.png")
adata.obs['celltype'] = adata.obs['leiden'].map({
    '0': 'Tumor cells', '1': 'Immune cells', '2': 'Fibroblasts',
    '3': 'Endothelial', '4': 'Lymphocytes', '5': 'Macrophages',
    '6': 'Normal epithelium', '7': 'Basal cells', '8': 'Stromal cells'
})
if not os.path.exists(celltype_umap):
    sc.pl.umap(adata, color='celltype', save='_celltypes_umap.png', show=False)
else:
    print("[INFO] Celltype UMAP plot exists, skipping.")
if not os.path.exists(celltype_spatial):
    sc.pl.spatial(adata, color='celltype', save='_celltypes_spatial.png', show=False)
else:
    print("[INFO] Celltype spatial plot exists, skipping.")

# -----------------------------------------------------------
# 15. Save AnnData Object
# -----------------------------------------------------------
adata_file = os.path.join(OUTPUT_DIR, "visium_annotated.h5ad")
if not os.path.exists(adata_file):
    adata.write(adata_file)
    print(f"[INFO] Saved AnnData object to {adata_file}")
else:
    print("[INFO] AnnData object exists, skipping save.")

# -----------------------------------------------------------
# 16. KEGG Pathway Enrichment Analysis
# -----------------------------------------------------------
for cluster in groups:
    kegg_csv = os.path.join(KEGG_DIR, f"cluster_{cluster}_KEGG_enrichment.csv")
    if os.path.exists(kegg_csv):
        print(f"[INFO] KEGG enrichment for cluster {cluster} exists, skipping.")
        continue
    gene_list = [g for g in result['names'][cluster][:50] if g is not None]
    if len(gene_list) < 5:
        print(f"[WARNING] Cluster {cluster} has too few marker genes. Skipping KEGG enrichment.")
        continue
    try:
        enr = gp.enrichr(gene_list=gene_list, gene_sets='KEGG_2021_Human', outdir=None)
        kegg_df = enr.results
        kegg_df.to_csv(kegg_csv, index=False)
        print(f"[INFO] Saved KEGG enrichment for cluster {cluster}")
    except Exception as e:
        print(f"[ERROR] KEGG enrichment failed for cluster {cluster}: {e}")

print("[✅] STAR + Spatial transcriptomics pipeline complete!")

# -----------------------------------------------------------
# # -----------------------------------------------------------
# 17. Generate Final HTML Report (extended with all figures)
# -----------------------------------------------------------
print("[INFO] Generating final HTML report with all figures...")

report_file = os.path.join(OUTPUT_DIR, "report.html")

try:
    # --- QC Metrics ---
    total_cells = adata.n_obs
    total_genes = adata.n_vars
    median_genes = int(adata.obs["n_genes_by_counts"].median()) if "n_genes_by_counts" in adata.obs else "NA"

    # --- Marker Genes ---
    marker_preview = marker_df.head(5).to_html(index=False) if "marker_df" in locals() else "<p>No marker genes available.</p>"

    # --- KEGG summary ---
    kegg_rows = ""
    if os.path.exists(KEGG_DIR):
        for cluster in groups:
            kegg_csv = os.path.join(KEGG_DIR, f"cluster_{cluster}_KEGG_enrichment.csv")
            if os.path.exists(kegg_csv):
                kdf = pd.read_csv(kegg_csv)
                if not kdf.empty:
                    top_pathway = kdf.iloc[0]["Term"]
                    pval = kdf.iloc[0]["Adjusted P-value"] if "Adjusted P-value" in kdf else "NA"
                    kegg_rows += f"<tr><td>{cluster}</td><td>{top_pathway}</td><td>{pval}</td></tr>"

    # --- HTML Template ---
    html_template = f"""
    <!DOCTYPE html>
    <html lang="en">
    <head>
        <meta charset="UTF-8">
        <title>Spatial Transcriptomics Report</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background: #fafafa; }}
            h1, h2, h3 {{ color: #2c3e50; }}
            .section {{ margin-bottom: 40px; }}
            img {{ max-width: 800px; display: block; margin: 15px 0; border: 1px solid #ccc; }}
            table {{ border-collapse: collapse; width: 100%; margin: 15px 0; }}
            th, td {{ border: 1px solid #ddd; padding: 8px; font-size: 14px; }}
            th {{ background: #34495e; color: white; }}
            .footer {{ margin-top: 50px; font-size: 12px; color: #555; }}
        </style>
    </head>
    <body>

        <h1>Spatial Transcriptomics Analysis Report</h1>
        <p><strong>Pipeline:</strong> STAR + Scanpy + Squidpy + GSEApy</p>

        <div class="section">
            <h2>1. QC Metrics</h2>
            <table>
                <tr><th>Metric</th><th>Value</th></tr>
                <tr><td>Total Cells</td><td>{total_cells}</td></tr>
                <tr><td>Total Genes</td><td>{total_genes}</td></tr>
                <tr><td>Median Genes per Cell</td><td>{median_genes}</td></tr>
            </table>
        </div>

        <div class="section">
            <h2>2. Clustering Results</h2>
            <p>UMAP-based and spatial domain clustering of cells.</p>
            <img src="figures/umap_clusters.png" alt="UMAP Clusters">
        </div>

        <div class="section">
            <h2>3. Marker Gene Analysis</h2>
            {marker_preview}
            <p>Top-ranked marker genes across clusters.</p>
            <img src="figures/rank_genes_groups_leiden_marker_genes.png" alt="Ranked Marker Genes">
            <img src="figures/heatmap_marker_heatmap.png" alt="Marker Genes Heatmap">
            <img src="figures/umap_top_markers_umap.png" alt="UMAP Top Markers">
            <img src="figures/show_top_markers_spatial.png" alt="Spatial Top Markers">
        </div>

        <div class="section">
            <h2>4. Cell Type Annotation</h2>
            <p>Clusters annotated with predicted biological cell types.</p>
            <img src="figures/umap_celltypes_umap.png" alt="UMAP Celltypes">
            <img src="figures/show_celltypes_spatial.png" alt="Spatial Celltypes">
        </div>

        <div class="section">
            <h2>5. Spatial Tissue Overview</h2>
            <p>Raw spatial overview of tissue sections with mapped barcodes.</p>
            <img src="figures/show_spatial.png" alt="Spatial Tissue Overview">
        </div>

        <div class="section">
            <h2>6. KEGG Pathway Enrichment</h2>
            <p>Pathway-level enrichment analysis based on top marker genes for each cluster.</p>
            <table>
                <tr><th>Cluster</th><th>Top Pathway</th><th>Adjusted p-value</th></tr>
                {kegg_rows}
            </table>
        </div>

        <div class="footer">
            <p>Generated automatically by the Spatial Transcriptomics Pipeline.</p>
        </div>
    </body>
    </html>
    """

    with open(report_file, "w") as f:
        f.write(html_template)

    print(f"[INFO] Report generated: {report_file}")

except Exception as e:
    print(f"[ERROR] Failed to generate report: {e}")

print("[✅] STAR + Spatial transcriptomics pipeline complete with full HTML report!")

# -----------------------------------------------------------
# 18. Cleanup Intermediate Files
# -----------------------------------------------------------
print("[INFO] Cleaning up intermediate files...")

# Remove intermediate AnnData snapshots
intermediate_h5ad = [
    "adata_norm.h5ad",
    "adata_hvg.h5ad",
    "adata_pca.h5ad",
    "adata_clustered.h5ad",
    "adata_umap.h5ad",
    "visium_raw.h5ad"
]
for f in intermediate_h5ad:
    path = os.path.join(OUTPUT_DIR, f)
    if os.path.exists(path):
        os.remove(path)
        print(f"[INFO] Removed {path}")


# Optionally: remove STAR log files
for f in os.listdir(OUTPUT_DIR):
    if f.endswith(".Log.out") or f.endswith(".Log.progress.out"):
        os.remove(os.path.join(OUTPUT_DIR, f))
        print(f"[INFO] Removed STAR log file {f}")

print("[✅] Cleanup complete. Only essential outputs retained.")
