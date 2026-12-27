# =============================================================================
#  Spatial Domain Abundance Analysis Across Experimental Groups
# =============================================================================
#
# Description:
# This section quantifies the relative abundance of annotated spatial domains
# across individual Stereo-seq tissue cores and experimental groups.
#
# The analysis uses Bin50 Stereo-seq data from 24 tissue cores assigned to
# four experimental groups:
#
#   - Female_D6  : Cores 1–6
#   - Male_D6    : Cores 7–12
#   - Female_D15 : Cores 13–18
#   - Male_D15   : Cores 19–24
#
# Spatial domains were previously identified using Leiden clustering and
# annotated according to their predominant transcriptional signatures,
# including thyroid tumor-associated, immune-enriched, fibroblast-enriched,
# and mixed immune–stromal regions.
#
# Analysis objectives:
#   1. Calculate the number of Bin50 observations assigned to each spatial
#      domain within individual tissue cores.
#   2. Normalize domain counts to the total number of retained bins per core.
#   3. Calculate the percentage of each spatial domain per core.
#   4. Summarize domain abundance across experimental groups.
#   5. Generate publication-ready visualizations for group comparisons.
#
# Note:
# Domain abundance represents the proportion of retained Bin50 observations
# assigned to each spatial domain, not the absolute number of cells.
# Statistical comparisons should account for biological replication and
# avoid treating individual bins as independent biological samples.

#' Calculate domain abundance per core
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

plt.ioff()
# Reload annotated Stereo-seq MSData object
ms_data = st.io.read_h5ms(
    'Result/ms_data_bin50_annotated.h5ms'
)
obs = ms_data.merged_data.cells._obs.copy()

group_order = [
    'Female_D6',
    'Female_D15',
    'Male_D6',
    'Male_D15'
]

# Count bins per domain within each core
core_counts = pd.crosstab(
    [obs['batch'], obs['group']],
    obs['anno_leiden']
)

# Convert to percentage
core_pct = core_counts.div(
    core_counts.sum(axis=1),
    axis=0
) * 100

core_pct = core_pct.reset_index()

print(core_pct.head())

core_pct.to_csv(
    'Result/domain_percentage_per_core.csv',
    index=False
)

#' Compare mean domain abundance between groups
domain_cols = [
    c for c in core_pct.columns
    if c not in ['batch', 'group']
]

group_summary = (
    core_pct
    .groupby('group')[domain_cols]
    .agg(['mean', 'std'])
)

print(group_summary.round(2))

group_summary.to_csv(
    'Result/domain_group_mean_sd.csv'
)

#' Generate a stacked bar plot
group_mean = (
    core_pct
    .groupby('group')[domain_cols]
    .mean()
    .reindex(group_order)
)

fig, ax = plt.subplots(figsize=(10, 6))

group_mean.plot(
    kind='bar',
    stacked=True,
    ax=ax,
    colormap='tab20'
)

ax.set_ylabel('Percentage of Bin50 observations')
ax.set_xlabel('Experimental group')
ax.set_title('Spatial domain composition')

ax.legend(
    bbox_to_anchor=(1.05, 1),
    loc='upper left'
)

plt.xticks(rotation=30, ha='right')
fig.tight_layout()

fig.savefig(
    'Result/domain_composition_by_group.png',
    dpi=300,
    bbox_inches='tight'
)

plt.close(fig)

#' Compare individual domains
priority_domains = [
    'Fibroblast enriched',
    'Mixed myeloid immune & Fibroblast',
    'SPP1-high mixed tumor & myeloid immune',
    'Myeloid immune enriched',
    'Fibroblast enriched'
]

for domain in priority_domains:

    fig, ax = plt.subplots(figsize=(7, 5))

    sns.boxplot(
        data=core_pct,
        x='group',
        y=domain,
        order=group_order,
        color='lightgray',
        ax=ax
    )

    sns.stripplot(
        data=core_pct,
        x='group',
        y=domain,
        order=group_order,
        color='black',
        size=6,
        jitter=True,
        ax=ax
    )

    ax.set_title(domain)
    ax.set_ylabel('Percentage of bins')

    plt.xticks(rotation=30, ha='right')
    fig.tight_layout()

    filename = domain.replace(' ', '_').replace('/', '_').replace('&', 'and')

    fig.savefig(
        f'Result/{filename}_group_comparison.png',
        dpi=300,
        bbox_inches='tight'
    )

    plt.close(fig)