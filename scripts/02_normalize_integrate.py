#'  Normalize
ms_data.tl.normalize_total(scope=slice_generator[:], mode='integrate')
ms_data.tl.log1p(scope=slice_generator[:], mode='integrate')

# ============================================================================
#  Highly variable genes
# ============================================================================
ms_data.tl.highly_variable_genes(
    n_top_genes=4000,
    res_key='highly_variable_genes',
    scope=slice_generator[:],
    mode='integrate'
)

# PCA + batch integration
ms_data.tl.pca(scope=slice_generator[:], mode='integrate', use_highly_genes=False, n_pcs=50, res_key='pca')
ms_data.plt.elbow(pca_res_key='pca', out_path='Result/pca-all-integrate-bin50.png')

ms_data.tl.batches_integrate(scope=slice_generator[:], mode='integrate', pca_res_key='pca', res_key='pca_integrated')

# ============================================================================
# Apply metadata after integration
# ============================================================================
group_map = {}
for i in range(0, 24):
    name_id = str(i)
    if 0 <= i <= 5:
        group_map[name_id] = "Female_D6"
    elif 6 <= i <= 11:
        group_map[name_id] = "Male_D6"
    elif 12 <= i <= 17:
        group_map[name_id] = "Female_D15"
    elif 18 <= i <= 23:
        group_map[name_id] = "Male_D15"

print(f"ID '0' is: {group_map['0']}")   # Should be Female_D6
print(f"ID '23' is: {group_map['23']}")  # Should be Male_D15

batch_to_group = {}
for name in ms_data.names:
    batch_to_group[name] = group_map[name]

ms_data.merged_data.cells._obs['group'] = ms_data.merged_data.cells._obs['batch'].map(batch_to_group).astype('category')

print("Group metadata successfully added to merged_data!")
print(ms_data.merged_data.cells._obs['group'].value_counts())

# ============================================================================
# UMAP + clustering
# ============================================================================

ms_data.tl.neighbors(scope=slice_generator[:], mode='integrate',
                      pca_res_key='pca_integrated', n_pcs=15,
                      res_key='neighbors_integrated')

ms_data.tl.umap(scope=slice_generator[:], mode='integrate',
                 pca_res_key='pca_integrated',
                 neighbors_res_key='neighbors_integrated',
                 res_key='umap_integrated')

ms_data.plt.batches_umap(scope=slice_generator[:],
                          mode='integrate',
                          res_key='umap_integrated',
                          out_path='Result/umap-all-integrate-bin50.png')

ms_data.tl.leiden(scope=slice_generator[:], mode='integrate',
                   neighbors_res_key='neighbors_integrated',
                   res_key='leiden',
                   resolution=0.5)

# Cluster sizes
print(ms_data.merged_data.cells._obs['leiden'].value_counts())

#' Umap all integrated
ms_data.plt.umap(
    cluster_key='leiden',
    res_key='umap_integrated',
    mode='integrate',
    out_path='Result/umap-all-overalp-integrate-resol0.5.bin50.png'
)

#' Spatial clusters
ms_data.plt.cluster_scatter(
    scope=slice_generator[:],
    mode='integrate',
    res_key='leiden',
    plotting_scale_width=5,
    reorganize_coordinate=4,
    horizontal_offset_additional=5,
    vertical_offset_additional=5,
    dot_size=15,
    out_path='Result/spatial-clusters.reso0.5-bin50.png'
)

#' save obj
st.io.write_h5ms(ms_data, output='Result/ms_data_bin50_processed.h5ms')
ms_data = st.io.read_h5ms('Result/ms_data_bin50_processed.h5ms')
