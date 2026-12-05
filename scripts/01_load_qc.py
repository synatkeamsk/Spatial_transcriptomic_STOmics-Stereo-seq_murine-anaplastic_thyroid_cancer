# ==================================================================================================================================
# This Spatial transcriptomic data were analyzed using the Stereopy Python package (https://stereopy.readthedocs.io/en/latest/),
# with preprocessing and filtering thresholds adapted to preserve low-abundance immune populations, primarily T and B cells.
#===================================================================================================================================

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

data_dir = '/rsrch5/home/immunology/skeam/Single_cell_omic/Stomic_stereoseq/Stereoseq-thyroid/MM_NA_IMG_HD_Y01679G5/outs/feature_expression/gem_file_bin50'

#' generate file list
input_files = [
    os.path.join(data_dir, f'Y01679G5.lasso.bin50.Core_{i}.gem.gz')
    for i in range(1, 25)
]

#' read all cores
cores = [st.io.read_gem(f, gene_name_index=True) for f in input_files]

# ============================================================================
#  QC + cell-level filtering
# ============================================================================
os.chdir('/rsrch5/home/immunology/skeam/Single_cell_omic/Stomic_stereoseq/Stereoseq-thyroid/MM_NA_IMG_HD_Y01679G5/outs/feature_expression')

for i, core in enumerate(cores):
    core.tl.cal_qc()
    core.plt.genes_count(dot_size=10, out_path=f'Result/core_{i+1}_qc.png')

# Marker genes we'll track through filtering
search_genes = ['Cd19', 'Cd79a', 'Cd79b', 'Cd3e', 'Cd3d', 'Ptprc']

# Pre-filter diagnostic per core (informational; confirmed why we do NOT
# filter genes per core — real markers are too sparse within a single core)
print("=== PRE-FILTER: bins expressing each marker gene (per core) ===")
for i, core in enumerate(cores):
    present = [g for g in search_genes if g in core.gene_names]
    n_cells_expressing = {}
    for g in present:
        idx = core.gene_names.tolist().index(g)
        n_cells_expressing[g] = int((core.exp_matrix[:, idx] > 0).sum())
    print(f"Core_{i+1}: {n_cells_expressing}")

# Apply cell-level filtering only — no per-core gene filtering
for i, core in enumerate(cores):
    print(f"Filtering Core_{i+1}...")
    core.tl.cal_qc()
    core.tl.filter_cells(
        min_counts=50,
        min_genes=20,
        pct_counts_mt=20,
        inplace=True
    )
    print(f"Core_{i+1} filtered successfully. Remaining shape: {core.exp_matrix.shape}")

# ============================================================================
# 5. Create MSData
# ============================================================================
ms_data = MSData(_data_list=cores, _var_type='union')
ms_data._var_type = 'union'
ms_data.integrate()
ms_data.tl.raw_checkpoint()
ms_data.tl.raw

# >>> FIX: recompute QC metrics on the merged/integrated object. Per-core cal_qc()
# results do not propagate through integrate(), so without this, ms_data.obs and
# ms_data.merged_data.cells._obs will be missing total_counts / n_genes_by_counts /
# pct_counts_mt entirely — which blocks any later per-cluster QC diagnostics.
ms_data.tl.cal_qc(scope=slice_generator[:], mode='integrate')
print("QC columns now available on merged data:", ms_data.merged_data.cells._obs.columns.tolist())

# ============================================================================
# Gene-level filtering — on the MERGED dataset 
# ============================================================================
merged = ms_data.merged_data

print("=== Bins expressing each marker gene, across ENTIRE merged dataset ===")
merged_counts = {}
for g in search_genes:
    if g in merged.gene_names:
        idx = merged.gene_names.tolist().index(g)
        n = int((merged.exp_matrix[:, idx] > 0).sum())
        merged_counts[g] = n
        print(f"{g}: {n} bins")
    else:
        print(f"{g}: not found in merged gene list")

print(f"\nMinimum across marker genes: {min(merged_counts.values())}")

GENE_MIN_CELL = 3  # confirmed safe: below Cd19's 10-bin minimum, above the
                   # 1-3 bin noise genes seen in the original marker list

ms_data.tl.filter_genes(
    min_cell=GENE_MIN_CELL,
    scope=slice_generator[:],
    mode='integrate',
    inplace=True
)

# Confirm marker genes survived
print("=== POST-FILTER check on merged dataset ===")
merged = ms_data.merged_data
for g in search_genes:
    present = g in merged.gene_names
    print(f"{g}: {'present' if present else 'MISSING'}")
print(f"\nMerged dataset shape after gene filtering: {merged.exp_matrix.shape}")


