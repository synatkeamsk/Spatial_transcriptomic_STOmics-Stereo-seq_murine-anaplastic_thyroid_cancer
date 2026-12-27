
# =============================================================================
# Whole-Core Pseudobulk Differential Gene Expression Analysis
# =============================================================================
#
# Description:
# This section performs whole-core pseudobulk differential gene expression
# analysis using Stereo-seq Bin50 data from 24 mouse thyroid tumor tissue cores.
#
# The objective is to identify transcriptional changes between Day 6 (D6)
# and Day 15 (D15) separately in female and male experimental groups.
#
# Experimental design:
#
#   Female_D6  : Cores 1–6
#   Female_D15 : Cores 13–18
#   Male_D6    : Cores 7–12
#   Male_D15   : Cores 19–24
#
# Comparisons:
#
#   1. Female_D15 vs Female_D6
#   2. Male_D15 vs Male_D6
#
# Analysis workflow:
#
#   1. Load the processed and annotated StereoPy MSData object.
#   2. Retrieve the raw, unnormalized gene expression count matrix.
#   3. Verify alignment between raw counts and sample metadata.
#   4. Aggregate gene counts across all retained Bin50 observations
#      within each tissue core, regardless of spatial-domain annotation.
#   5. Generate a core-level pseudobulk gene expression matrix.
#   6. Prepare sample metadata containing sex and experimental time point.
#   7. Export pseudobulk counts and metadata for differential expression
#      analysis using DESeq2 in R.
#   8. Perform separate D15 versus D6 comparisons for females and males.
#
# Statistical considerations:
#
#   - Differential expression is performed using core-level pseudobulk
#     profiles rather than individual spatial bins.
#   - DESeq2 models raw integer counts using a negative binomial framework.
#   - Positive log2 fold changes indicate higher expression at D15.
#   - Negative log2 fold changes indicate higher expression at D6.
#   - Differentially expressed genes are identified using adjusted
#     P-values (FDR < 0.05).
#
# Important notes:
#
#   - Raw counts must be used for DESeq2. Log-normalized expression
#     matrices are not appropriate for this analysis.
#   - Each core is treated as a sampling unit. If multiple cores originate
#     from the same animal, biological replication must be accounted for
#     at the animal level.
#   - Whole-core pseudobulk analysis captures global transcriptional
#     changes, including differences in tissue composition and changes
#     in gene expression within spatial domains.
#   - Domain-specific differential expression analysis can subsequently
#     be performed to investigate transcriptional changes within
#     fibroblast-enriched, myeloid-enriched, and SPP1-associated regions.
#
# Expected outputs:
#
#   Result/DEG/whole_core_pseudobulk_counts.csv
#   Result/DEG/whole_core_sample_metadata.csv
#   Result/DEG/Female_D15_vs_D6.csv
#   Result/DEG/Male_D15_vs_D6.csv
#
# =============================================================================

# =============================================================================
# 13. Whole-Core Pseudobulk Count Matrix Generation
# =============================================================================
#
# Description:
# Generate whole-core pseudobulk gene expression profiles from original
# Stereo-seq Bin50 GEM files for downstream differential expression analysis.
#
# Experimental groups:
#   Female_D6  : Core_1  - Core_6
#   Male_D6    : Core_7  - Core_12
#   Female_D15 : Core_13 - Core_18
#   Male_D15   : Core_19 - Core_24
#
# Objectives:
#   1. Read original raw GEM files from all 24 tissue cores.
#   2. Match original bins to retained bins in the annotated MSData object.
#   3. Validate bin matching and gene identifier uniqueness.
#   4. Aggregate raw integer gene counts within each tissue core.
#   5. Combine all cores into a pseudobulk count matrix.
#   6. Generate sample metadata for downstream PyDESeq2 analysis.
#   7. Validate and export pseudobulk counts and metadata.
#
# Comparisons planned:
#   Female_D15 vs Female_D6
#   Male_D15 vs Male_D6
#
# Important:
#   - Uses original unnormalized GEM counts.
#   - Excludes bins removed during the original QC filtering.
#   - Each core generates one pseudobulk expression profile.
#   - Statistical analysis must account for animal-level replication.
#
# =============================================================================


# =============================================================================
# 13. Whole-Core Pseudobulk Count Matrix Generation
# =============================================================================
#
# Description:
# Generate whole-core pseudobulk gene expression profiles from original
# Stereo-seq Bin50 GEM files for downstream differential expression analysis.
#
# Experimental groups:
#   Female_D6  : Core_1  - Core_6
#   Male_D6    : Core_7  - Core_12
#   Female_D15 : Core_13 - Core_18
#   Male_D15   : Core_19 - Core_24
#
# Objectives:
#   1. Read original raw GEM files from all 24 tissue cores.
#   2. Match original bins to retained bins in the annotated MSData object.
#   3. Validate bin matching and gene identifier uniqueness.
#   4. Aggregate raw integer gene counts within each tissue core.
#   5. Combine all cores into a pseudobulk count matrix.
#   6. Generate sample metadata for downstream PyDESeq2 analysis.
#   7. Validate and export pseudobulk counts and metadata.
#
# Comparisons planned:
#   Female_D15 vs Female_D6
#   Male_D15 vs Male_D6
#
# Important:
#   - Uses original unnormalized GEM counts.
#   - Excludes bins removed during the original QC filtering.
#   - Each core generates one pseudobulk expression profile.
#   - Statistical analysis must account for animal-level replication.
#
# =============================================================================


# =============================================================================
# 1. Import packages
# =============================================================================

import os
import numpy as np
import pandas as pd
import stereo as st

from scipy import sparse


# =============================================================================
# 2. Define input and output directories
# =============================================================================

data_dir = (
    '/rsrch5/home/immunology/skeam/Single_cell_omic/'
    'Stomic_stereoseq/Stereoseq-thyroid/'
    'MM_NA_IMG_HD_Y01679G5/outs/feature_expression/gem_file_bin50'
)

output_dir = 'Result/DEG'

os.makedirs(output_dir, exist_ok=True)


# =============================================================================
# 3. Generate original GEM file list
# =============================================================================

input_files = [
    os.path.join(
        data_dir,
        f'Y01679G5.lasso.bin50.Core_{i}.gem.gz'
    )
    for i in range(1, 25)
]

# Verify all input files exist
for file in input_files:

    assert os.path.isfile(file), (
        f"Missing GEM file: {file}"
    )

print("All 24 GEM files found.")


# =============================================================================
# 4. Retrieve annotated StereoPy data
# =============================================================================

# Assumes ms_data has already been loaded.
#
# If starting a new Python session, first run:
#
# ms_data = st.io.read_h5ms(
#     'Result/ms_data_bin50_annotated.h5ms'
# )

merged = ms_data.merged_data

obs = merged.cells._obs.copy()

# Verify required metadata
required_columns = [
    'batch',
    'group',
    'leiden',
    'anno_leiden'
]

for col in required_columns:

    assert col in obs.columns, (
        f"Missing metadata column: {col}"
    )

print("Annotated metadata verified.")


# =============================================================================
# 5. Initialize pseudobulk storage
# =============================================================================

pseudobulk_dict = {}

sample_info = []

validation_results = []


# =============================================================================
# 6. Process all 24 cores
# =============================================================================

for i, file in enumerate(input_files):

    batch = str(i)

    core_name = f'Core_{i+1}'

    print("\n" + "=" * 60)
    print(f"Processing {core_name} | Batch {batch}")
    print("=" * 60)

    # -------------------------------------------------------------------------
    # 6.1 Read original GEM file
    # -------------------------------------------------------------------------

    core = st.io.read_gem(
        file,
        gene_name_index=True
    )

    original_names = np.asarray(
        core.cell_names
    ).astype(str)

    gene_names = np.asarray(
        core.gene_names
    ).astype(str)

    print("Original matrix shape:", core.exp_matrix.shape)


    # -------------------------------------------------------------------------
    # 6.2 Validate original gene identifiers
    # -------------------------------------------------------------------------

    assert len(gene_names) == len(set(gene_names)), (
        f"Duplicate gene names in {core_name}"
    )

    assert len(original_names) == len(set(original_names)), (
        f"Duplicate bin identifiers in {core_name}"
    )

    print("Gene identifiers are unique.")
    print("Original bin identifiers are unique.")


    # -------------------------------------------------------------------------
    # 6.3 Identify retained bins in annotated MSData
    # -------------------------------------------------------------------------

    batch_mask = (
        obs['batch'].astype(str).to_numpy()
        == batch
    )

    retained_names = np.asarray(
        merged.cell_names[batch_mask]
    ).astype(str)

    assert len(retained_names) > 0, (
        f"No retained bins found for {core_name}"
    )

    # StereoPy adds a batch suffix during integration.
    #
    # Example:
    # Original: 78597901533700
    # Merged:   78597901533700-0

    expected_suffix = f'-{batch}'

    assert all(
        name.endswith(expected_suffix)
        for name in retained_names
    ), (
        f"Unexpected batch suffix in {core_name}"
    )

    retained_original = [
        name[:-len(expected_suffix)]
        for name in retained_names
    ]

    assert len(retained_original) == len(set(retained_original)), (
        f"Duplicate retained bin identifiers in {core_name}"
    )


    # -------------------------------------------------------------------------
    # 6.4 Match original bins to retained bins
    # -------------------------------------------------------------------------

    keep_mask = np.isin(
        original_names,
        retained_original
    )

    n_original = len(original_names)

    n_retained = int(keep_mask.sum())

    n_expected = len(retained_original)

    print(f"Original bins: {n_original}")
    print(f"Matched retained bins: {n_retained}")
    print(f"Expected retained bins: {n_expected}")


    # -------------------------------------------------------------------------
    # IMPORTANT VALIDATION 1: Strict bin matching
    # -------------------------------------------------------------------------

    assert keep_mask.sum() == len(retained_original), (
        f"Bin matching failed for Core_{i+1}"
    )

    print("Bin matching validation: PASSED")


    # -------------------------------------------------------------------------
    # IMPORTANT VALIDATION 2: Unique gene identifiers
    # -------------------------------------------------------------------------

    assert len(core.gene_names) == len(set(core.gene_names)), (
        f"Duplicate gene names in Core_{i+1}"
    )

    print("Gene identifier validation: PASSED")


    # -------------------------------------------------------------------------
    # 6.5 Extract original raw counts from retained bins
    # -------------------------------------------------------------------------

    X = core.exp_matrix[keep_mask, :]

    # Validate raw counts before aggregation
    values = (
        X.data
        if sparse.issparse(X)
        else np.asarray(X).ravel()
    )

    assert np.isfinite(values).all(), (
        f"Non-finite count values in {core_name}"
    )

    assert (values >= 0).all(), (
        f"Negative count values in {core_name}"
    )

    assert np.allclose(
        values,
        np.round(values)
    ), (
        f"Non-integer raw counts detected in {core_name}"
    )

    print("Raw integer count validation: PASSED")


    # -------------------------------------------------------------------------
    # 6.6 Aggregate counts per gene
    # -------------------------------------------------------------------------

    gene_counts = np.asarray(
        X.sum(axis=0, dtype=np.float64)
    ).ravel()

    assert np.isfinite(gene_counts).all(), (
        f"Invalid pseudobulk counts in {core_name}"
    )

    assert (gene_counts >= 0).all(), (
        f"Negative pseudobulk counts in {core_name}"
    )

    assert np.allclose(
        gene_counts,
        np.round(gene_counts)
    ), (
        f"Non-integer pseudobulk counts in {core_name}"
    )

    gene_counts = np.round(
        gene_counts
    ).astype(np.int64)

    # Store counts indexed by gene
    pseudobulk_dict[batch] = pd.Series(
        gene_counts,
        index=gene_names
    )

    print("Total pseudobulk counts:", gene_counts.sum())


    # -------------------------------------------------------------------------
    # 6.7 Retrieve sample metadata
    # -------------------------------------------------------------------------

    group_values = (
        obs.loc[batch_mask, 'group']
        .astype(str)
        .unique()
    )

    assert len(group_values) == 1, (
        f"Multiple experimental groups detected in {core_name}"
    )

    group = group_values[0]

    sample_info.append({
        'batch': batch,
        'core': core_name,
        'group': group
    })


    # -------------------------------------------------------------------------
    # 6.8 Record validation summary
    # -------------------------------------------------------------------------

    validation_results.append({
        'batch': batch,
        'core': core_name,
        'group': group,
        'original_bins': n_original,
        'retained_bins': n_retained,
        'removed_bins': n_original - n_retained,
        'genes': len(gene_names),
        'total_counts': int(gene_counts.sum()),
        'bin_matching_passed': True,
        'integer_counts_passed': True
    })


# =============================================================================
# 7. Combine pseudobulk profiles across all 24 cores
# =============================================================================

pseudobulk_counts = pd.DataFrame.from_dict(
    pseudobulk_dict,
    orient='index'
).fillna(0)

# Confirm values are valid before integer conversion
assert np.isfinite(
    pseudobulk_counts.to_numpy()
).all(), "Non-finite pseudobulk counts detected"

assert (
    pseudobulk_counts.to_numpy() >= 0
).all(), "Negative pseudobulk counts detected"

assert np.allclose(
    pseudobulk_counts.to_numpy(),
    np.round(pseudobulk_counts.to_numpy())
), "Non-integer pseudobulk counts detected"

pseudobulk_counts = pseudobulk_counts.astype(np.int64)

print("\nCombined pseudobulk matrix:")
print(pseudobulk_counts.shape)


# =============================================================================
# 8. Generate sample metadata
# =============================================================================

sample_metadata = pd.DataFrame(
    sample_info
).set_index('batch')

sample_metadata['sex'] = (
    sample_metadata['group']
    .str.split('_')
    .str[0]
)

sample_metadata['day'] = (
    sample_metadata['group']
    .str.split('_')
    .str[1]
)

# Ensure metadata follows pseudobulk matrix order
sample_metadata = sample_metadata.loc[
    pseudobulk_counts.index
]

print("\nSample metadata:")
print(sample_metadata)


# =============================================================================
# 9. Validate sample assignments
# =============================================================================

expected_group = {
    str(i): (
        'Female_D6' if i < 6 else
        'Male_D6' if i < 12 else
        'Female_D15' if i < 18 else
        'Male_D15'
    )
    for i in range(24)
}

for batch, row in sample_metadata.iterrows():

    assert row['group'] == expected_group[batch], (
        f"Incorrect group assignment for batch {batch}"
    )

print("\nAll sample assignments verified.")


# =============================================================================
# 10. Final pseudobulk validation
# =============================================================================

assert pseudobulk_counts.shape[0] == 24, (
    "Expected 24 pseudobulk samples"
)

assert pseudobulk_counts.index.equals(
    sample_metadata.index
), (
    "Pseudobulk counts and metadata are not aligned"
)

assert np.issubdtype(
    pseudobulk_counts.to_numpy().dtype,
    np.integer
), (
    "Pseudobulk matrix does not contain integer counts"
)

assert (
    pseudobulk_counts.to_numpy() >= 0
).all(), (
    "Negative values detected"
)

assert not pseudobulk_counts.columns.duplicated().any(), (
    "Duplicate gene identifiers detected"
)

print("\nAll pseudobulk validation checks PASSED!")


# =============================================================================
# 11. Save pseudobulk counts
# =============================================================================

pseudobulk_counts.to_csv(
    os.path.join(
        output_dir,
        'whole_core_pseudobulk_counts.csv'
    )
)


# =============================================================================
# 12. Save sample metadata
# =============================================================================

sample_metadata.to_csv(
    os.path.join(
        output_dir,
        'whole_core_sample_metadata.csv'
    )
)


# =============================================================================
# 13. Save validation summary
# =============================================================================

validation_df = pd.DataFrame(
    validation_results
)

validation_df.to_csv(
    os.path.join(
        output_dir,
        'whole_core_pseudobulk_validation.csv'
    ),
    index=False
)

print("\nValidation summary:")
print(validation_df.to_string(index=False))


# =============================================================================
# 14. Final summary
# =============================================================================

print("\n" + "=" * 60)
print("WHOLE-CORE PSEUDOBULK GENERATION COMPLETE")
print("=" * 60)

print("Number of cores:", pseudobulk_counts.shape[0])
print("Number of genes:", pseudobulk_counts.shape[1])

print("\nSamples per group:")
print(sample_metadata['group'].value_counts())

print("\nOutput files:")
print("1. Result/DEG/whole_core_pseudobulk_counts.csv")
print("2. Result/DEG/whole_core_sample_metadata.csv")
print("3. Result/DEG/whole_core_pseudobulk_validation.csv")

# Verify saved files 
import os
import pandas as pd

output_dir = "Result/DEG"

files = [
    "whole_core_pseudobulk_counts.csv",
    "whole_core_sample_metadata.csv",
    "whole_core_pseudobulk_validation.csv"
]

for filename in files:
    path = os.path.join(output_dir, filename)
    print(filename, "FOUND" if os.path.isfile(path) else "MISSING")

counts = pd.read_csv(
    os.path.join(output_dir, files[0]),
    index_col=0
)

metadata = pd.read_csv(
    os.path.join(output_dir, files[1]),
    index_col=0
)

print("\nCount matrix:", counts.shape)
print("Metadata:", metadata.shape)
print("\nGroups:")
print(metadata["group"].value_counts())

# Checking sequencing depth 
import matplotlib.pyplot as plt

plt.ioff()

library_sizes = counts.sum(axis=1)

print(library_sizes.describe())

print(
    library_sizes.groupby(metadata['group']).describe()
)

# Check gene detection across groups
# Number of genes with at least one count per core
detected_genes = (counts > 0).sum(axis=1)

qc_summary = metadata.copy()

qc_summary["library_size"] = counts.sum(axis=1)
qc_summary["detected_genes"] = detected_genes

print(
    qc_summary.groupby("group")[
        ["library_size", "detected_genes"]
    ].agg(["mean", "std", "min", "max"])
)
