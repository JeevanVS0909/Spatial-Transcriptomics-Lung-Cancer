import scanpy as sc

# Compute marker genes
sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')

# View results
sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False)

# Get top markers for cluster 0
markers_cluster0 = adata.uns['rank_genes_groups']['names']['0']
