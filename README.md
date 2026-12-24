# Single-Cell ATAC-seq Analysis & Multi-Omics Integration: COVID-19 vs. Healthy PBMCs

An end-to-end single-cell ATAC sequencing (scATAC-seq) analysis and scRNA-seq integration pipeline in R using `ArchR`, comparing chromatin accessibility in peripheral blood mononuclear cells (PBMCs) from COVID-19 patients and healthy donors.

> *Coursework project developed as part of the M.Sc. in Bioinformatics program at Saarland University.*

## Dataset Overview
Four PBMC scATAC-seq samples mapped to `hg38` (raw `.tsv.gz` fragment files, `.arrow` files, and `.rds` objects are excluded due to file size):
- **COVID-19 samples:** `ATAC_557`, `ATAC_558`
- **Healthy controls:** `ATAC_HIP043`, `ATAC_HIP045`

## Analysis Workflow
1. **Quality Control & Filtering:** Created `ArchR` Arrow files, evaluated fragment size distributions (NFR, mono-/di-nucleosomal ratios) and TSS enrichment, filtered cells (`nFrags >= 2500`, `TSSEnrichment >= 8`), and removed doublets (`addDoubletScores` / `filterDoublets`).
2. **Dimensionality Reduction & Batch Correction:** Ran `IterativeLSI` (`TileMatrix`, `varFeatures = 25000`, `dimsToUse = 1:30`, `corCutOff = 0.75`), checked component correlations with sequencing depth, and applied `Harmony` integration with UMAP and Seurat-based clustering (`resolution = 0.8`).
3. **Peak Calling:** Generated pseudobulk group coverages and compared reproducible peak sets called with `MACS2` vs. `ArchR Tiles`, evaluating genomic annotations (Promoter / Intronic / Exonic / Distal) and FRiP scores.
4. **scRNA-seq Label Transfer & Annotation:** Integrated matched scRNA-seq PBMC annotations (`Seurat`) using both unconstrained and donor-constrained `addGeneIntegrationMatrix`, validating gene scores against integrated expression across canonical markers.
5. **Motif Analysis & Peak-to-Gene Linkage:** Annotated `cisbp` motifs, computed `chromVAR` deviation scores (`addDeviationsMatrix`), and linked distal regulatory peaks to gene expression (`addPeak2GeneLinks`, `corCutOff = 0.45`).
6. **Differential Accessibility, Footprinting & Co-Accessibility:** Identified differentially accessible peaks in COVID-19 vs. Healthy (all cells and monocytes), checked donor consistency, ran motif enrichment (`peakAnnoEnrichment`), performed TF footprinting (`getFootprints`), and evaluated co-accessible peak pairs (`addCoAccessibility`).

## Repository Structure
- `scATAC-seq-analysis.R` – Full end-to-end `ArchR` analysis script 
- [`figures/`](./figures) – Compiled QC, doublet summary, fragment size, TSS enrichment, peak-calling, and UMAP plots (PDF)
- `README.md` – Project documentation

## Tools & Packages
- **Language:** R
- **Packages:** `ArchR`, `BSgenome.Hsapiens.UCSC.hg38`, `Seurat`, `ComplexHeatmap`, `ggplot2`, `patchwork`

## Notes
- Large intermediate and raw data files (`.tsv.gz`, `.arrow`, `.rds`) are excluded to keep the repository lightweight.
- See the [`figures/`](./figures) folder for per-sample QC summaries (`ATAC_557`, `ATAC_558`, `ATAC_HIP043`, `ATAC_HIP045`) and downstream clustering/peak-calling visualizations.
