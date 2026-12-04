# Spatial Transcriptomics of Human Anaplastic Thyroid Cancer (STOmics Stereo-seq)

A modular Python pipeline (`Stereopy`, `Scanpy`, `Squidpy`) for spatial quality control, batch integration, cell-type annotation, spatial niche mapping, and differential pathway analysis of human anaplastic thyroid cancer (ATC) tissue sections.

## Repository Structure
- `scripts/01_load_qc.py` — Load Stereo-seq `.gef`/`.gem` matrices, apply tissue masks, and run spatial/gene QC.
- `scripts/02_normalize_integrate.py` — Normalize expression data and perform cross-sample batch integration.
- `scripts/03_cluster_annotate.py` — Leiden clustering, marker identification, and scRNA-seq reference label transfer.
- `scripts/04_spatial_analysis.py` — Spatial domain identification, neighborhood enrichment, and co-occurrence analysis.
- `scripts/05_de_pathway.py` — Pseudobulk differential expression and pathway enrichment across ATC tumor/immune niches.
