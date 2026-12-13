# Activate Conda environment 
conda activate stereopy_py38
ipython

#' load python packages
import os
import stereo as st
from stereo.core.ms_data import MSData
from stereo.core.ms_pipeline import slice_generator
import matplotlib
matplotlib.use('Agg')  # 1. Set the non-interactive backend
import matplotlib.pyplot as plt
import decoupler as dc
import pandas as pd
import numpy as np

#' load saved obj
cd '/rsrch5/home/immunology/skeam/Single_cell_omic/Stomic_stereoseq/Stereoseq-thyroid/MM_NA_IMG_HD_Y01679G5/outs/feature_expression'
ms_data = st.io.read_h5ms('Result/ms_data_bin50_processed.h5ms')

#' Fibroblast 
ms_data.plt.umap(
    gene_names=['Col1a1', 'Col1a2', 'Col3a1'], 
    res_key='umap_integrated', 
    mode='integrate', 
    out_path='Result/feature_fibroblast.png'
)

#' White blood cell 
ms_data.plt.umap(
    gene_names=['Ptprc'], 
    res_key='umap_integrated', 
    mode='integrate', 
    out_path='Result/white_blood_cell.png'
)

# T cell 
ms_data.plt.umap(
    gene_names=['Cd3e', 'Cd3d',      # Pan-T Cells
        'Cd4', 'Cd8a',               # T Cell Subsets (Helper vs Cytotoxic)
    ], 
    res_key='umap_integrated', 
    mode='integrate', 
    out_path='Result/feature_T_cells.png'
)

#' B cell
ms_data.plt.umap(
    gene_names=['Cd19', 'Cd79a', 'Cd79b',   
    ], 
    res_key='umap_integrated', 
    mode='integrate', 
    out_path='Result/feature_B_cells.png'
)

#' Broad myeloid 
ms_data.plt.umap(
    gene_names=[
        'Lyz2',     # Broad myeloid
        'Tyrobp',   # Myeloid-associated
        'Adgre1',   # Macrophage
        'C1qa',     # Macrophage
        'Spp1',     # Remodeling-associated
        'Trem2'     # Macrophage state-associated
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_myeloid_SPP1.png'
)

# SPP1+ macrophage-associated markers
ms_data.plt.umap(
    gene_names=[
        'Spp1',
        'Trem2',
        'Apoe',
        'Cd9',
        'Lgals3',
        'Fabp5',
        'Gpnmb',
        'Ctsb'
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_SPP1_macrophage.png'
)

# Validate SPP1+ macrophage-associated regions
ms_data.plt.umap(
    gene_names=[
        'Spp1',
        'Trem2',
        'Lyz2',
        'Tyrobp',
        'Adgre1',
        'C1qa',
        'Csf1r',
        'Cd68'
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_SPP1_macrophage_validation.png'
)


#'  Thyroid markers
ms_data.plt.umap(
    gene_names=[
        'Tg', 'Tpo', 'Pax8',
        'Epcam', 'Krt19'
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_thyroid_validation.png'
)


#' Broad-based thyroid markers 
ms_data.plt.umap(
    gene_names=[
        'Lyz2', 'Tyrobp',
        'Aif1', 'Csf1r'
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_myeloid_validation.png'
)

#' Macrophage markers 
ms_data.plt.umap(
    gene_names=[
        'Adgre1', 'C1qa',
        'C1qb', 'Mertk'
    ],
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/feature_macrophage_validation.png'
)


#' Cluster 1 vs. 6 validation 
import numpy as np
import pandas as pd

merged = ms_data.merged_data
obs = merged.cells._obs
expr = merged.exp_matrix

genes = list(merged.gene_names)
gene_to_idx = {g: i for i, g in enumerate(genes)}

markers = [
    'Spp1',
    'Tg', 'Tpo', 'Pax8', 'Epcam', 'Krt19',
    'Ptprc', 'Lyz2', 'Tyrobp', 'Aif1',
    'Csf1r', 'Adgre1', 'C1qa', 'Mertk'
]

results = []

for cluster in ['1', '6']:

    mask = (
        obs['leiden'].astype(str).to_numpy()
        == cluster
    )

    for gene in markers:

        if gene not in gene_to_idx:
            continue

        idx = gene_to_idx[gene]

        values = np.asarray(
            expr[mask, idx].toarray()
            if hasattr(expr[mask, idx], 'toarray')
            else expr[mask, idx]
        ).ravel()

        results.append({
            'cluster': cluster,
            'gene': gene,
            'mean_expression': values.mean(),
            'pct_expressing': (values > 0).mean() * 100
        })

comparison = pd.DataFrame(results)

print(comparison)

comparison.to_csv(
    'Result/cluster1_vs_cluster6_marker_validation.csv',
    index=False
)

#' Define domain signatures
signatures = {

    "Thyroid": [
        "Tg","Tpo","Pax8","Slc5a5","Nkx2-1"
    ],

    "Fibroblast": [
        "Col1a1","Col1a2","Dcn","Lum","Pdgfra"
    ],

    "Endothelial": [
        "Pecam1","Kdr","Vwf","Emcn"
    ],

    "Tcell": [
        "Cd3d","Cd3e","Cd3g","Trbc1","Trbc2"
    ],

    "Bcell": [
        "Cd79a","Cd79b","Ms4a1","Cd74","H2-Ab1"
    ],

    "Monocyte": [
        "Ly6c2",
        "Ccr2",
        "Plac8",
        "S100a8",
        "S100a9",
        "Fcngr1"
    ],

    "Macrophage": [
        "Adgre1",
        "C1qa",
        "C1qb",
        "C1qc",
        "Mertk",
        "Cd68"
    ],

    "SPP1_Mac": [
        "Spp1",
        "Trem2",
        "Apoe",
        "Cd9",
        "Lgals3",
        "Fabp5"
    ],

    "DC": [
        "Flt3",
        "Xcr1",
        "Clec9a",
        "Batf3",
        "Itgax",
        "Cd209a",
        "Ccr7"
    ],

    "PDC": [
    "Siglech",
    "Bst2",
    "Gzmb",
    "Irf7",
    "Tcf4"
]
}

# Check which markers are actually present
for sig_name, genes in signatures.items():

    present = [g for g in genes if g in merged.gene_names]

    print(f"\n{sig_name}")
    print(f"Present ({len(present)}): {present}")

# Create signature scores
merged = ms_data.merged_data

expr = merged.exp_matrix
genes = np.array(merged.gene_names)

gene_to_idx = {
    g:i for i,g in enumerate(genes)
}

# Calculate average expression of each signature:
for sig_name, sig_genes in signatures.items():

    present = [
        g for g in sig_genes
        if g in gene_to_idx
    ]

    idx = [gene_to_idx[g] for g in present]

    sig_score = np.asarray(
        expr[:, idx].mean(axis=1)
    ).flatten()

    ms_data.merged_data.cells._obs[sig_name] = sig_score

    print(f"{sig_name}: {len(present)} genes used")

# Generate cluster-level summary
score_cols = list(signatures.keys())

cluster_scores = (
    ms_data.merged_data.cells._obs
    .groupby("leiden")[score_cols]
    .mean()
)

print(cluster_scores)
cluster_scores.to_csv(
    "Result/leiden_signature_scores.csv"
)

# Z-score the clusters
cluster_scores_z = (
    cluster_scores
    - cluster_scores.mean()
) / cluster_scores.std()

print(cluster_scores_z.round(2))

# Heatmap 
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib
matplotlib.use('Agg')

plt.ioff()  # disable interactive mode
fig, ax = plt.subplots(figsize=(10, 8))

sns.heatmap(
    cluster_scores_z,
    cmap="RdBu_r",
    center=0,
    linewidths=0.5,
    ax=ax
)

ax.set_xlabel("Domain signatures")
ax.set_ylabel("Leiden cluster")

fig.tight_layout()

fig.savefig(
    "Result/leiden_domain_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

# Find dominant programs
for clust in cluster_scores_z.index:

    ranking = (
        cluster_scores_z
        .loc[clust]
        .sort_values(ascending=False)
    )

    print("\n================")
    print(f"Cluster {clust}")
    print(ranking.head(4))

#' Annotation dictionary
annotation_dict = {
    '1': 'SPP1-high mixed tumor/myeloid-associated domain',
    '2': 'Tumor/immune-infiltrated',
    '3': 'Thyroid/tumor-enriched',
    '4': 'Fibroblast/stroma-enriched',
    '5': 'Fibroblast/immune-enriched',
    '6': 'Immune/myeloid-enriched',
    '7': 'Mixed immune/stromal',
    '8': 'Low-expression/unresolved'
}

# Apply annotation
ms_data.tl.annotation(
    annotation_information=annotation_dict,
    cluster_res_key='leiden',
    res_key='anno_leiden',
    scope=slice_generator[:],
    mode='integrate'
)

#' Verify annotation 
obs = ms_data.merged_data.cells._obs

print(
    pd.crosstab(
        obs['leiden'],
        obs['anno_leiden']
    )
)

#' Save annotated UMAP
ms_data.plt.umap(
    cluster_key='anno_leiden',
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/UMAP_annotated_domains.png'
)

#' Save annotated spatial map
ms_data.plt.cluster_scatter(
    scope=slice_generator[:],
    mode='integrate',
    res_key='anno_leiden',
    plotting_scale_width=5,
    reorganize_coordinate=4,
    horizontal_offset_additional=5,
    vertical_offset_additional=5,
    dot_size=15,
    out_path='Result/Spatial_annotated_domains.png'
)

#' Save  annotated object
st.io.write_h5ms(
    ms_data,
    output='Result/ms_data_bin50_annotated.h5ms'
)















