#Project2_7082869
library(ArchR)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(patchwork)
library(ComplexHeatmap)  
library(Seurat) 

set.seed(5)

threads <- as.integer(Sys.getenv("ARCHR_THREADS", unset = "1"))
addArchRThreads(threads = threads)
addArchRGenome("hg38")

data_dir <- Sys.getenv("SCB_P2_DATA_DIR", unset = ".")
if (!file.exists(file.path(data_dir, "ATAC_557_fragments.tsv.gz")) &&
    file.exists(file.path("project_2_data", "ATAC_557_fragments.tsv.gz"))) {
  data_dir <- "project_2_data"
}
data_dir <- normalizePath(data_dir, mustWork = FALSE)

out_root     <- normalizePath(Sys.getenv("SCB_P2_OUT_DIR", unset = "outputs_project2"), mustWork = FALSE)
dir_lenient  <- file.path(out_root, "Project2_Lenient")
dir_filtered <- file.path(out_root, "Project2_Filtered")
dir_clean    <- file.path(out_root, "Project2_Week1_Clean")
dir_exports  <- file.path(out_root, "exports_week1")

dir.create(dir_lenient, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_exports, recursive = TRUE, showWarnings = FALSE)

min_frags_cutoff <- 2500
min_tss_cutoff   <- 8



# 1.1.1 and 1.1.2
sample_names <- c("ATAC_557", "ATAC_558", "ATAC_HIP043", "ATAC_HIP045")
frag_files   <- file.path(data_dir, paste0(sample_names, "_fragments.tsv.gz"))
names(frag_files) <- sample_names

arrow_files <- file.path(dir_lenient, paste0(sample_names, ".arrow"))

if (!all(file.exists(arrow_files))) {
  if (!all(file.exists(frag_files))) {
    stop("Fragment files not found in: ", data_dir,
         "\nSet SCB_P2_DATA_DIR to the folder with ATAC_*_fragments.tsv.gz")
  }
  createArrowFiles(
    inputFiles      = frag_files,
    sampleNames     = sample_names,
    outputNames     = file.path(dir_lenient, sample_names),  
    minTSS          = 4,
    minFrags        = 1000,
    maxFrags        = 1e7,                                 
    addTileMat      = TRUE,
    TileMatParams   = list(tileSize = 500),
    addGeneScoreMat = TRUE
  )
}
stopifnot(all(file.exists(arrow_files)))

proj <- ArchRProject(
  ArrowFiles      = arrow_files,
  outputDirectory = dir_lenient,
  copyArrows      = TRUE
)

# 1.1.3
donor_map <- c("ATAC_557" = "557", "ATAC_558" = "558",
               "ATAC_HIP043" = "HIP043", "ATAC_HIP045" = "HIP045")
condition_map <- c("ATAC_557" = "COVID-19", "ATAC_558" = "COVID-19",
                   "ATAC_HIP043" = "Healthy", "ATAC_HIP045" = "Healthy")

proj$Donor     <- unname(donor_map[proj$Sample])
proj$Condition <- unname(condition_map[proj$Sample])

n_tiles <- nrow(ArchR:::.getFeatureDF(getArrowFiles(proj), subGroup = "TileMatrix"))

qc_summary <- function(p) {
  md <- as.data.frame(getCellColData(p))
  per_sample <- data.frame(
    Sample        = names(table(md$Sample)),
    Num_Cells     = as.numeric(table(md$Sample)),
    Median_TSS    = round(tapply(md$TSSEnrichment, md$Sample, median), 2),
    Median_nFrags = tapply(md$nFrags, md$Sample, median)
  )
  total <- data.frame(Sample = "All", Num_Cells = nrow(md),
                      Median_TSS = round(median(md$TSSEnrichment), 2),
                      Median_nFrags = median(md$nFrags))
  rbind(per_sample, total)
}

summary_1_1 <- qc_summary(proj)
print(summary_1_1)
cat("TileMatrix dimensions (tiles x cells):", n_tiles, "x", nCells(proj), "\n")
write.csv(summary_1_1, file.path(dir_exports, "table_1_1_lenient_qc.csv"), row.names = FALSE)

# 1.2.1
p_frag <- plotFragmentSizes(ArchRProj = proj, groupBy = "Sample", maxSize = 750)
print(p_frag)

# 1.2.2
p_tss_prof <- plotTSSEnrichment(ArchRProj = proj, groupBy = "Sample")
p_tss_dist <- plotGroups(ArchRProj = proj, groupBy = "Sample", colorBy = "cellColData",
                         name = "TSSEnrichment", plotAs = "violin",
                         alpha = 0.4, addBoxPlot = TRUE)
print(p_tss_prof + p_tss_dist)

# 1.2.3
meta_lenient <- as.data.frame(getCellColData(proj))
meta_lenient$log10_nFrags <- log10(meta_lenient$nFrags)

p_density <- ggplot(meta_lenient, aes(x = log10_nFrags, y = TSSEnrichment)) +
  geom_bin2d(bins = 60) +
  scale_fill_viridis_c(trans = "log10", name = "Cells (log10)") +
  facet_wrap(~ Sample, ncol = 2) +
  theme_bw() +
  labs(title = "Number of fragments vs TSS enrichment",
       x = "log10(number of fragments)", y = "TSS enrichment")
print(p_density)

# 1.2.4
frag_df <- as.data.frame(plotFragmentSizes(ArchRProj = proj, groupBy = "Sample",
                                           maxSize = 750, returnDF = TRUE))

nuc_pattern <- do.call(rbind, lapply(split(frag_df, frag_df$group), function(d) {
  nfr  <- sum(d$fragmentPercent[d$fragmentSize < 100])
  mono <- sum(d$fragmentPercent[d$fragmentSize >= 180 & d$fragmentSize <= 250])
  di   <- sum(d$fragmentPercent[d$fragmentSize >= 360 & d$fragmentSize <= 450])
  data.frame(Sample = unique(d$group), NFR_pct = round(nfr, 2),
             Mono_pct = round(mono, 2), Di_pct = round(di, 2),
             Mono_to_NFR = round(mono / nfr, 3))
}))

qc_comp <- do.call(rbind, lapply(split(meta_lenient, meta_lenient$Sample), function(df) {
  real <- df[df$TSSEnrichment >= min_tss_cutoff & df$nFrags >= min_frags_cutoff, ]
  data.frame(
    Sample            = unique(df$Sample),
    Condition         = unique(df$Condition),
    Total_Barcodes    = nrow(df),
    Frac_TSS_Below_6  = round(mean(df$TSSEnrichment < 6), 3),
    Frac_Real_Cells   = round(nrow(real) / nrow(df), 3),
    RealCell_Med_TSS  = round(median(real$TSSEnrichment), 2),
    RealCell_Med_Frag = round(median(real$nFrags), 0)
  )
}))
qc_comp <- merge(qc_comp, nuc_pattern, by = "Sample")
print(qc_comp)
write.csv(qc_comp, file.path(dir_exports, "table_1_2_qc_comparison.csv"), row.names = FALSE)

pdf(file.path(dir_exports, "fig_1_2_week1_qc.pdf"), width = 8, height = 7)
print(p_frag)
print(p_tss_prof + p_tss_dist)
print(p_density)
dev.off()

# 1.3.1
p_density_cutoffs <- p_density +
  geom_vline(xintercept = log10(min_frags_cutoff), linetype = "dashed", colour = "red") +
  geom_hline(yintercept = min_tss_cutoff,          linetype = "dashed", colour = "red") +
  labs(subtitle = paste0("Cut-offs: nFrags >= ", min_frags_cutoff,
                         ", TSS enrichment >= ", min_tss_cutoff))
p_tss_cutoff <- p_tss_dist +
  geom_hline(yintercept = min_tss_cutoff, linetype = "dashed", colour = "red")

print(p_density_cutoffs)
print(p_tss_cutoff)

pdf(file.path(dir_exports, "fig_1_3_qc_cutoffs.pdf"), width = 8, height = 7)
print(p_density_cutoffs)
print(p_tss_cutoff)
dev.off()

# 1.3.2
cells_pass <- proj$cellNames[proj$nFrags >= min_frags_cutoff &
                             proj$TSSEnrichment >= min_tss_cutoff]

proj_filt <- subsetArchRProject(
  ArchRProj       = proj,
  cells           = cells_pass,
  outputDirectory = dir_filtered,
  dropCells       = TRUE,
  force           = TRUE
)

summary_1_3 <- qc_summary(proj_filt)
print(summary_1_3)
cat("Filtered TileMatrix dimensions (tiles x cells):", n_tiles, "x", nCells(proj_filt), "\n")
write.csv(summary_1_3, file.path(dir_exports, "table_1_3_filtered_qc.csv"), row.names = FALSE)

# 1.4.1
proj <- addDoubletScores(input = proj, k = 10, knnMethod = "UMAP", LSIMethod = 1)
proj_filt <- addDoubletScores(input = proj_filt, k = 10, knnMethod = "UMAP", LSIMethod = 1)

df_doublets <- data.frame(
  Sample            = proj_filt$Sample,
  DoubletEnrich_Len = proj$DoubletEnrichment[match(proj_filt$cellNames, proj$cellNames)],
  DoubletEnrich_Flt = proj_filt$DoubletEnrichment
)

doublet_cor <- data.frame(Sample = sort(unique(df_doublets$Sample)), Spearman_rho = NA)
for (i in seq_len(nrow(doublet_cor))) {
  sub <- df_doublets[df_doublets$Sample == doublet_cor$Sample[i], ]
  doublet_cor$Spearman_rho[i] <- round(cor(sub$DoubletEnrich_Len, sub$DoubletEnrich_Flt,
                                           method = "spearman", use = "complete.obs"), 4)
}
print(doublet_cor)
write.csv(doublet_cor, file.path(dir_exports, "table_1_4_doublet_cor.csv"), row.names = FALSE)

p_doublet <- ggplot(df_doublets, aes(x = DoubletEnrich_Len, y = DoubletEnrich_Flt)) +
  geom_point(alpha = 0.25, size = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red") +
  facet_wrap(~ Sample, ncol = 2) +
  theme_bw() +
  labs(title = "Doublet enrichment: lenient (a) vs filtered (b)",
       x = "DoubletEnrichment (all barcodes)", y = "DoubletEnrichment (filtered cells)")
print(p_doublet)

pdf(file.path(dir_exports, "fig_1_4_doublet_comparison.pdf"), width = 8, height = 7)
print(p_doublet)
dev.off()

#1.4.3
proj_clean <- filterDoublets(ArchRProj = proj_filt)

clean_counts <- data.frame(table(Sample = proj_clean$Sample))
print(clean_counts)
cat("Total clean cells:", nCells(proj_clean), "\n")
write.csv(clean_counts, file.path(dir_exports, "table_1_4_clean_counts.csv"), row.names = FALSE)

proj_clean <- saveArchRProject(
  ArchRProj       = proj_clean,
  outputDirectory = dir_clean,
  overwrite       = TRUE,
  load            = TRUE
)

 
if (!exists("out_root")) {
  out_root <- normalizePath(Sys.getenv("SCB_P2_OUT_DIR", unset = "outputs_project2"), mustWork = FALSE)
}
dir_clean    <- file.path(out_root, "Project2_Week1_Clean")
dir_week2    <- file.path(out_root, "Project2_Week2_Peaks")
dir_exports2 <- file.path(out_root, "exports_week2")
dir.create(dir_exports2, recursive = TRUE, showWarnings = FALSE)



proj <- loadArchRProject(path = dir_clean)
proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week2,
                         overwrite = TRUE, load = TRUE)



# 2.1.1
lsi_params <- data.frame(
  Parameter = c("useMatrix", "iterations", "resolution", "sampleCells",
                "n.start", "varFeatures", "dimsToUse", "corCutOff"),
  Value     = c("TileMatrix", "2", "0.2", "10000", "10", "25000", "1:30", "0.75")
)
print(lsi_params)
write.csv(lsi_params, file.path(dir_exports2, "table_2_1_1_lsi_parameters.csv"), row.names = FALSE)

proj <- addIterativeLSI(
  ArchRProj     = proj,
  useMatrix     = "TileMatrix",
  name          = "IterativeLSI",
  iterations    = 2,
  clusterParams = list(resolution = c(0.2), sampleCells = 10000, n.start = 10),
  varFeatures   = 25000,
  dimsToUse     = 1:30,
  corCutOff     = 0.75,
  seed          = 1,
  force         = TRUE
)

# 2.1.3
lsi_all  <- getReducedDims(proj, reducedDims = "IterativeLSI", corCutOff = 1)      
lsi_kept <- getReducedDims(proj, reducedDims = "IterativeLSI", corCutOff = 0.75)  
removed_dims <- setdiff(colnames(lsi_all), colnames(lsi_kept))

cat("Components computed:", ncol(lsi_all), "\n")
cat("Components kept (corCutOff = 0.75):", ncol(lsi_kept), "\n")
cat("Removed components:", ifelse(length(removed_dims) == 0, "none",
                                  paste(removed_dims, collapse = ", ")), "\n")

depth_log10 <- log10(getCellColData(proj)[rownames(lsi_all), "nFrags"])
my_cor      <- apply(lsi_all, 2, function(x) cor(x, depth_log10))

archr_cor <- proj@reducedDims[["IterativeLSI"]]$corToDepth$scaled
if (is.null(archr_cor)) archr_cor <- rep(NA, ncol(lsi_all))

df_cor <- data.frame(
  Component        = colnames(lsi_all),
  Index            = seq_len(ncol(lsi_all)),
  Cor_log10nFrags  = round(my_cor, 3),
  ArchR_corToDepth = round(as.numeric(archr_cor), 3),
  Removed_by_ArchR = colnames(lsi_all) %in% removed_dims
)
print(df_cor)
write.csv(df_cor, file.path(dir_exports2, "table_2_1_3_lsi_depth_correlation.csv"), row.names = FALSE)

p_lsi_cor <- ggplot(df_cor, aes(x = Index, y = Cor_log10nFrags, fill = Removed_by_ArchR)) +
  geom_col() +
  geom_point(aes(y = ArchR_corToDepth), shape = 4, size = 2, colour = "black") +
  geom_hline(yintercept = c(-0.75, 0.75), linetype = "dashed", colour = "red") +
  scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "firebrick")) +
  scale_x_continuous(breaks = seq(1, ncol(lsi_all), by = 2)) +
  theme_bw() +
  labs(title = "Correlation of LSI components with sequencing depth",
       subtitle = "bars: r with log10(nFrags), x: ArchR corToDepth, red lines: corCutOff 0.75",
       x = "LSI component", y = "Correlation", fill = "Removed by ArchR")
print(p_lsi_cor)

# 2.2.1
proj <- addUMAP(ArchRProj = proj, reducedDims = "IterativeLSI", name = "UMAP",
                nNeighbors = 30, minDist = 0.5, metric = "cosine", seed = 1, force = TRUE)
proj$log10_nFrags <- log10(proj$nFrags)

p_umap_sample <- plotEmbedding(proj, colorBy = "cellColData", name = "Sample",
                               embedding = "UMAP", size = 0.4) + ggtitle("Sample")
p_umap_cond   <- plotEmbedding(proj, colorBy = "cellColData", name = "Condition",
                               embedding = "UMAP", size = 0.4) + ggtitle("Condition")
p_umap_tss    <- plotEmbedding(proj, colorBy = "cellColData", name = "TSSEnrichment",
                               embedding = "UMAP", size = 0.4) + ggtitle("TSS enrichment")
p_umap_frags  <- plotEmbedding(proj, colorBy = "cellColData", name = "log10_nFrags",
                               embedding = "UMAP", size = 0.4) + ggtitle("log10(nFrags)")

print((p_umap_sample + p_umap_cond) / (p_umap_tss + p_umap_frags))

plotPDF(p_lsi_cor, p_umap_sample, p_umap_cond, p_umap_tss, p_umap_frags,
        name = "fig_2_dimred_umap", ArchRProj = proj, addDOC = FALSE, width = 8, height = 7)

# 3.1.1
proj <- addHarmony(ArchRProj = proj, reducedDims = "IterativeLSI", name = "Harmony",
                   groupBy = "Sample", force = TRUE)
proj <- addUMAP(ArchRProj = proj, reducedDims = "Harmony", name = "UMAPHarmony",
                nNeighbors = 30, minDist = 0.5, metric = "cosine", seed = 1, force = TRUE)

p_harm_sample <- plotEmbedding(proj, colorBy = "cellColData", name = "Sample",
                               embedding = "UMAPHarmony", size = 0.4) + ggtitle("Harmony UMAP: Sample")
p_harm_cond   <- plotEmbedding(proj, colorBy = "cellColData", name = "Condition",
                               embedding = "UMAPHarmony", size = 0.4) + ggtitle("Harmony UMAP: Condition")
print(p_harm_sample + p_harm_cond)

# 3.1.2
res <- 0.8
proj <- addClusters(input = proj, reducedDims = "IterativeLSI", method = "Seurat",
                    name = "Clusters_LSI", resolution = res, seed = 1, force = TRUE)
proj <- addClusters(input = proj, reducedDims = "Harmony", method = "Seurat",
                    name = "Clusters_Harmony", resolution = res, seed = 1, force = TRUE)

cat("LSI clusters:", length(unique(proj$Clusters_LSI)), "\n")
print(table(proj$Clusters_LSI))
cat("Harmony clusters:", length(unique(proj$Clusters_Harmony)), "\n")
print(table(proj$Clusters_Harmony))

p_clust_lsi  <- plotEmbedding(proj, colorBy = "cellColData", name = "Clusters_LSI",
                              embedding = "UMAP", size = 0.4) + ggtitle("Clusters (LSI)")
p_clust_harm <- plotEmbedding(proj, colorBy = "cellColData", name = "Clusters_Harmony",
                              embedding = "UMAPHarmony", size = 0.4) + ggtitle("Clusters (Harmony)")
print(p_clust_lsi + p_clust_harm)

# 3.1.3
get_cluster_sample_props <- function(cluster_vec, sample_vec, label) {
  tab      <- table(Cluster = cluster_vec, Sample = sample_vec)
  props    <- prop.table(tab, margin = 1)
  max_prop <- apply(props, 1, max)
  df <- data.frame(
    Cluster         = rownames(props),
    Cells           = as.numeric(rowSums(tab)),
    round(as.data.frame.matrix(props) * 100, 1),
    Dominant_Sample = colnames(props)[apply(props, 1, which.max)],
    Max_Prop_Pct    = round(max_prop * 100, 1),
    Over_80_Pct     = max_prop > 0.80,
    row.names = NULL, check.names = FALSE
  )
  df <- df[order(as.numeric(sub("^C", "", df$Cluster))), ]
  cat(label, ":", sum(df$Over_80_Pct), "of", nrow(df), "clusters have >80% cells from one sample\n")
  print(df)
  df
}

lsi_prop_df  <- get_cluster_sample_props(proj$Clusters_LSI,     proj$Sample, "Before Harmony (LSI)")
harm_prop_df <- get_cluster_sample_props(proj$Clusters_Harmony, proj$Sample, "After Harmony")
write.csv(lsi_prop_df,  file.path(dir_exports2, "table_3_1_3_sample_props_LSI.csv"),     row.names = FALSE)
write.csv(harm_prop_df, file.path(dir_exports2, "table_3_1_3_sample_props_Harmony.csv"), row.names = FALSE)

qc_clust <- "Clusters_LSI"
qc_umap  <- "UMAP"
qc_dims  <- "IterativeLSI"

single_sample_clusters <- lsi_prop_df$Cluster[lsi_prop_df$Over_80_Pct]
cat("Sample-specific clusters in", qc_clust, ":",
    ifelse(length(single_sample_clusters) == 0, "none",
           paste(single_sample_clusters, collapse = ", ")), "\n")

# 3.2.1
table2_markers <- list(
  T      = c("CD3D", "CD3E"),
  CD4    = c("IL7R", "CD4"),
  Tn     = c("CCR7", "IL7R"),
  CD8    = c("CD8A", "CD8B"),
  NK     = c("GNLY", "NKG7", "KLRD1", "KLRF1"),
  B      = c("MS4A1", "CD79A", "CD19", "PAX5"),
  PB     = c("JCHAIN", "MZB1", "XBP1"),
  CD14   = c("CD14", "LYZ", "S100A8", "S100A9"),
  CD16   = c("FCGR3A", "MS4A7", "LST1"),
  cDC    = c("CD1C", "FCER1A", "CLEC10A"),
  pDC    = c("LILRA4", "CLEC4C"),
  Neu    = c("FCGR3B", "CXCR2", "CSF3R"),
  Plt    = c("PPBP", "PF4"),
  RBC    = c("HBB", "GATA1"),
  Prolif = c("MKI67", "TOP2A"),
  HSPC   = c("CD34"),
  ISG    = c("IFI27", "ISG15", "MX1")
)
all_markers  <- unique(unlist(table2_markers))
gs_features  <- getFeatures(proj, useMatrix = "GeneScoreMatrix")
marker_genes <- all_markers[all_markers %in% gs_features]
cat("Table 2 markers not in ArchR gene annotation:",
    paste(setdiff(all_markers, marker_genes), collapse = ", "), "\n")

gene_type <- sapply(marker_genes, function(g)
  paste(names(table2_markers)[sapply(table2_markers, function(x) g %in% x)], collapse = "/"))

gs_se  <- getMatrixFromProject(proj, useMatrix = "GeneScoreMatrix")
gs_mat <- assay(gs_se)
rownames(gs_mat) <- rowData(gs_se)$name
gs_sub <- as.matrix(gs_mat[marker_genes, , drop = FALSE])
rm(gs_se, gs_mat); gc()

clust_vec <- as.character(getCellColData(proj)[colnames(gs_sub), qc_clust])

mean_mat <- sapply(split(seq_len(ncol(gs_sub)), clust_vec),
                   function(i) rowMeans(gs_sub[, i, drop = FALSE]))
clust_order <- colnames(mean_mat)[order(as.numeric(sub("^C", "", colnames(mean_mat))))]
mean_mat    <- mean_mat[, clust_order, drop = FALSE]

z_mat <- t(scale(t(mean_mat)))
z_mat[is.na(z_mat)] <- 0

clust_labels <- ifelse(clust_order %in% single_sample_clusters,
                       paste0(clust_order, " (>80%)"), clust_order)
gene_labels  <- paste0(marker_genes, " (", gene_type, ")")

df_long <- data.frame(
  Cluster       = factor(rep(clust_labels, each = nrow(mean_mat)), levels = rev(clust_labels)),
  Gene          = factor(rep(gene_labels, times = ncol(mean_mat)), levels = gene_labels),
  MeanGeneScore = as.vector(mean_mat),
  ZScore        = as.vector(z_mat)
)

p_marker_dot <- ggplot(df_long, aes(x = Gene, y = Cluster, size = MeanGeneScore, colour = ZScore)) +
  geom_point() +
  scale_colour_gradient2(low = "steelblue", mid = "white", high = "firebrick", midpoint = 0) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7)) +
  labs(title = paste0("Mean gene scores of Table 2 markers (", qc_clust, ")"),
       x = "Marker gene (cell type)", y = "Cluster", size = "Mean score", colour = "Z-score")
print(p_marker_dot)

if (length(single_sample_clusters) > 0) {
  top_ss <- do.call(rbind, lapply(single_sample_clusters, function(cl) {
    z <- sort(z_mat[, cl], decreasing = TRUE)[1:5]
    data.frame(Cluster = cl,
               Dominant_Sample = lsi_prop_df$Dominant_Sample[lsi_prop_df$Cluster == cl],
               Top5_Markers = paste0(names(z), " (", gene_type[names(z)], ", z=",
                                     round(z, 2), ")", collapse = "; "))
  }))
  print(top_ss)
  write.csv(top_ss, file.path(dir_exports2, "table_3_2_1_top_markers_sample_specific.csv"), row.names = FALSE)
}

proj <- addImputeWeights(proj, reducedDims = qc_dims)
p_umap_markers <- plotEmbedding(ArchRProj = proj, colorBy = "GeneScoreMatrix", name = marker_genes,
                                embedding = qc_umap, imputeWeights = getImputeWeights(proj))

# 3.2.2
meta_df <- as.data.frame(getCellColData(proj))
meta_df$Cluster <- factor(meta_df[[qc_clust]], levels = clust_order)
meta_df$Group_Type <- ifelse(meta_df$Cluster %in% single_sample_clusters,
                             "Sample-specific (>80%)", "Multi-sample (<=80%)")

qc_by_cluster <- aggregate(cbind(TSSEnrichment, nFrags, DoubletEnrichment) ~ Cluster + Group_Type,
                           data = meta_df, FUN = median)
qc_by_cluster <- merge(lsi_prop_df[, c("Cluster", "Cells", "Dominant_Sample", "Max_Prop_Pct")],
                       qc_by_cluster, by = "Cluster")
qc_by_cluster <- qc_by_cluster[order(as.numeric(sub("^C", "", qc_by_cluster$Cluster))), ]
print(qc_by_cluster)
write.csv(qc_by_cluster, file.path(dir_exports2, "table_3_2_2_qc_by_cluster.csv"), row.names = FALSE)

qc_by_group <- aggregate(cbind(TSSEnrichment, nFrags, DoubletEnrichment) ~ Group_Type,
                         data = meta_df, FUN = median)
print(qc_by_group)

p_qc_tss <- ggplot(meta_df, aes(x = Cluster, y = TSSEnrichment, fill = Group_Type)) +
  geom_boxplot(outlier.size = 0.3) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("TSS enrichment by cluster")
p_qc_frags <- ggplot(meta_df, aes(x = Cluster, y = log10(nFrags), fill = Group_Type)) +
  geom_boxplot(outlier.size = 0.3) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("log10(nFrags) by cluster")
p_qc_dbl <- ggplot(meta_df, aes(x = Cluster, y = DoubletEnrichment, fill = Group_Type)) +
  geom_boxplot(outlier.size = 0.3) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("Doublet enrichment by cluster")
print(p_qc_tss / p_qc_frags / p_qc_dbl)

# 3.2.3
cm_lsi_harm <- as.matrix(confusionMatrix(i = proj$Clusters_LSI, j = proj$Clusters_Harmony))
if (length(single_sample_clusters) > 0) {
  fate <- do.call(rbind, lapply(single_sample_clusters, function(cl) {
    row  <- cm_lsi_harm[cl, ]
    best <- names(which.max(row))
    data.frame(
      LSI_Cluster          = cl,
      Main_Harmony_Cluster = best,
      Pct_in_that_cluster  = round(100 * max(row) / sum(row), 1),
      Harmony_cluster_over_80pct = harm_prop_df$Over_80_Pct[harm_prop_df$Cluster == best]
    )
  }))
  print(fate)
  write.csv(fate, file.path(dir_exports2, "table_3_2_3_lsi_to_harmony.csv"), row.names = FALSE)
}

plotPDF(p_harm_sample, p_harm_cond, p_clust_lsi, p_clust_harm, p_marker_dot,
        p_qc_tss, p_qc_frags, p_qc_dbl,
        name = "fig_3_clustering_qc", ArchRProj = proj, addDOC = FALSE, width = 10, height = 7)
plotPDF(plotList = p_umap_markers, name = "fig_3_2_imputed_markers",
        ArchRProj = proj, addDOC = FALSE, width = 6, height = 6)

final_clust <- "Clusters_Harmony"
final_dims  <- "Harmony"
final_umap  <- "UMAPHarmony"

# 4.1.1
proj <- addGroupCoverages(
  ArchRProj     = proj,
  groupBy       = final_clust,
  useLabels     = TRUE,
  minCells      = 40,
  maxCells      = 500,
  maxFragments  = 25 * 10^6,
  minReplicates = 2,
  maxReplicates = 5,
  sampleRatio   = 0.8,
  force         = TRUE
)

# 4.2.1
pathToMacs2 <- findMacs2()

proj <- addReproduciblePeakSet(
  ArchRProj = proj, groupBy = final_clust, peakMethod = "Macs2",
  pathToMacs2 = pathToMacs2, reproducibility = "2",
  peaksPerCell = 500, maxPeaks = 150000, minCells = 25,
  extendSummits = 250, force = TRUE
)
peaks_macs2 <- getPeakSet(proj)
saveRDS(peaks_macs2, file.path(dir_exports2, "peaks_macs2.rds"))

frip_summary <- function(p, label) {
  md  <- as.data.frame(getCellColData(p))
  out <- data.frame(
    Sample = sort(unique(md$Sample)),
    Median = round(tapply(md$FRIP, md$Sample, median), 4),
    Mean   = round(tapply(md$FRIP, md$Sample, mean), 4)
  )
  colnames(out)[2:3] <- paste0(c("Median_FRiP_", "Mean_FRiP_"), label)
  out
}

proj <- addPeakMatrix(proj, binarize = FALSE, force = TRUE)
frip_macs2 <- frip_summary(proj, "MACS2")

proj <- addReproduciblePeakSet(
  ArchRProj = proj, groupBy = final_clust, peakMethod = "Tiles",
  reproducibility = "2", peaksPerCell = 500, maxPeaks = 150000,
  minCells = 25, force = TRUE
)
peaks_tiles <- getPeakSet(proj)
saveRDS(peaks_tiles, file.path(dir_exports2, "peaks_tiles.rds"))

proj <- addPeakMatrix(proj, binarize = FALSE, force = TRUE)
frip_tiles <- frip_summary(proj, "Tiles")

# 4.2.2
cat("NA peakType - MACS2:", sum(is.na(peaks_macs2$peakType)),
    " Tiles:", sum(is.na(peaks_tiles$peakType)), "\n")

summarize_peaks <- function(gr, method_name) {
  ann_tab <- prop.table(table(gr$peakType, useNA = "no"))
  pct <- function(x) ifelse(is.na(ann_tab[x]), 0, round(as.numeric(ann_tab[x]) * 100, 2))
  data.frame(
    Method       = method_name,
    Total_Peaks  = length(gr),
    Min_Width    = min(width(gr)),
    Median_Width = median(width(gr)),
    Mean_Width   = round(mean(width(gr)), 1),
    Max_Width    = max(width(gr)),
    Promoter_Pct = pct("Promoter"),
    Intronic_Pct = pct("Intronic"),
    Exonic_Pct   = pct("Exonic"),
    Distal_Pct   = pct("Distal")
  )
}
peak_comp_table <- rbind(summarize_peaks(peaks_macs2, "MACS2"),
                         summarize_peaks(peaks_tiles, "ArchR_Tiles"))
print(peak_comp_table)

ov_macs2_in_tiles <- sum(overlapsAny(peaks_macs2, peaks_tiles))
ov_tiles_in_macs2 <- sum(overlapsAny(peaks_tiles, peaks_macs2))
overlap_table <- data.frame(
  Direction   = c("MACS2 peaks overlapping a Tiles peak", "Tiles peaks overlapping a MACS2 peak"),
  Overlapping = c(ov_macs2_in_tiles, ov_tiles_in_macs2),
  Total       = c(length(peaks_macs2), length(peaks_tiles)),
  Percent     = round(100 * c(ov_macs2_in_tiles / length(peaks_macs2),
                              ov_tiles_in_macs2 / length(peaks_tiles)), 2)
)
print(overlap_table)

frip_comp <- merge(frip_macs2, frip_tiles, by = "Sample")
print(frip_comp)

write.csv(peak_comp_table, file.path(dir_exports2, "table_4_2_2_peak_set_comparison.csv"), row.names = FALSE)
write.csv(overlap_table,   file.path(dir_exports2, "table_4_2_2_peak_overlap.csv"),        row.names = FALSE)
write.csv(frip_comp,       file.path(dir_exports2, "table_4_2_2_frip_per_sample.csv"),     row.names = FALSE)

# 4.2.3
proj <- addPeakSet(ArchRProj = proj, peakSet = peaks_macs2, force = TRUE)
proj <- addPeakMatrix(proj, binarize = FALSE, force = TRUE)

# 4.3.1
peak_cutoff <- "FDR <= 0.05 & Log2FC >= 0.5"

markersPeaks <- getMarkerFeatures(
  ArchRProj   = proj,
  useMatrix   = "PeakMatrix",
  groupBy     = final_clust,
  bias        = c("TSSEnrichment", "log10(nFrags)"),
  testMethod  = "wilcoxon",
  maxCells    = 500,
  k           = 100,
  bufferRatio = 0.8
)

markerList    <- getMarkers(markersPeaks, cutOff = peak_cutoff)
marker_counts <- vapply(as.list(markerList), nrow, integer(1))
cells_per_cl  <- table(getCellColData(proj)[, final_clust])

marker_peak_table <- data.frame(
  Cluster      = names(marker_counts),
  Marker_Peaks = as.numeric(marker_counts),
  Total_Cells  = as.numeric(cells_per_cl[names(marker_counts)])
)
marker_peak_table <- marker_peak_table[order(as.numeric(sub("^C", "", marker_peak_table$Cluster))), ]
print(marker_peak_table)
write.csv(marker_peak_table, file.path(dir_exports2, "table_4_3_1_marker_peaks_per_cluster.csv"), row.names = FALSE)

# 4.3.2
heatmapPeaks <- plotMarkerHeatmap(seMarker = markersPeaks, cutOff = peak_cutoff, transpose = TRUE)
draw(heatmapPeaks, heatmap_legend_side = "bot", annotation_legend_side = "bot")

plotPDF(heatmapPeaks, name = "fig_4_3_2_marker_peaks_heatmap",
        ArchRProj = proj, addDOC = FALSE, width = 8, height = 6)

# 4.3.3
genes_track <- c("CD8A", "CD14", "PAX5", "TBX21", "GATA1")

p_tracks <- plotBrowserTrack(ArchRProj = proj, groupBy = final_clust, geneSymbol = genes_track,
                             upstream = 50000, downstream = 50000)
plotPDF(plotList = p_tracks, name = "fig_4_3_3_browser_tracks",
        ArchRProj = proj, addDOC = FALSE, width = 7, height = 6)

proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week2,
                         overwrite = TRUE, load = TRUE)

  


if (!exists("out_root")) {
  out_root <- normalizePath(Sys.getenv("SCB_P2_OUT_DIR", unset = "outputs_project2"), mustWork = FALSE)
}
if (!exists("data_dir")) {
  data_dir <- Sys.getenv("SCB_P2_DATA_DIR", unset = "project_2_data")
}
dir_week2    <- file.path(out_root, "Project2_Week2_Peaks")
dir_week3    <- file.path(out_root, "Project2_Week3_Final")
dir_exports3 <- file.path(out_root, "exports_week3")
dir.create(dir_exports3, recursive = TRUE, showWarnings = FALSE)


proj <- loadArchRProject(path = dir_week2)
proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week3,
                         overwrite = TRUE, load = TRUE)

chosen_clust <- "Clusters_Harmony"
chosen_dims  <- "Harmony"
chosen_umap  <- "UMAPHarmony"

rna_file  <- Sys.getenv("SCB_P2_RNA_FILE", unset = file.path(data_dir, "project1_scRNA_annotated.rds"))
rna_label <- "celltype"    

rna_donor_map <- c("557" = "557", "558" = "558", "HIP043" = "HIP043")

# 5.1
markersGS <- getMarkerFeatures(
  ArchRProj  = proj,
  useMatrix  = "GeneScoreMatrix",
  groupBy    = chosen_clust,
  bias       = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerGS_list <- getMarkers(markersGS, cutOff = "FDR <= 0.05 & Log2FC >= 0.5")

top5_gs <- data.frame(Cluster = names(markerGS_list), N_Markers = NA, Top5_Genes = NA)
for (i in seq_along(markerGS_list)) {
  df <- as.data.frame(markerGS_list[[i]])
  top5_gs$N_Markers[i] <- nrow(df)
  if (nrow(df) == 0) {
    top5_gs$Top5_Genes[i] <- "none"
  } else {
    df <- df[order(df$FDR, -df$Log2FC), ]
    top5_gs$Top5_Genes[i] <- paste(head(df$name, 5), collapse = ", ")
  }
}
top5_gs <- top5_gs[order(as.numeric(sub("C", "", top5_gs$Cluster))), ]
print(top5_gs)
write.csv(top5_gs, file.path(dir_exports3, "table_5_1_top5_marker_genes.csv"), row.names = FALSE)

# 5.2
genes5 <- c("CD8A", "MS4A1", "CD14", "GNLY", "IL7R")

p_gs_no_imp <- plotEmbedding(proj, colorBy = "GeneScoreMatrix", name = genes5,
                             embedding = chosen_umap, imputeWeights = NULL)

proj <- addImputeWeights(proj, reducedDims = chosen_dims)

p_gs_imp <- plotEmbedding(proj, colorBy = "GeneScoreMatrix", name = genes5,
                          embedding = chosen_umap, imputeWeights = getImputeWeights(proj))

plotPDF(plotList = c(p_gs_no_imp, p_gs_imp), name = "fig_5_2_magic_comparison",
        ArchRProj = proj, addDOC = FALSE, width = 6, height = 6)

# 6.1.1

rna_file <- Sys.getenv("SCB_P2_RNA_FILE",
                       unset = file.path(data_dir, "project1_scRNA_annotated.rds"))
if (!file.exists(rna_file)) {
  stop("scRNA file not found: ", rna_file,
       "\nPut project1_scRNA_annotated.rds into the data folder or set SCB_P2_RNA_FILE")
}
seRNA <- readRDS(rna_file)

rna_label <- Sys.getenv("SCB_P2_RNA_LABEL", unset = "celltype")
if (!(rna_label %in% colnames(seRNA@meta.data)) &&
    ("SingleR_label" %in% colnames(seRNA@meta.data))) {
  warning("Column '", rna_label, "' not found; using 'SingleR_label' instead.")
  rna_label <- "SingleR_label"
}
stopifnot(rna_label %in% colnames(seRNA@meta.data))

seRNA$celltype <- as.character(seRNA@meta.data[[rna_label]])
print(table(seRNA$celltype, useNA = "ifany"))

remove_types <- grep("RBC|Eryth|Platelet|Plt", unique(seRNA$celltype),
                     value = TRUE, ignore.case = TRUE)
print(remove_types)

keep_cells <- !is.na(seRNA$celltype) & !(seRNA$celltype %in% remove_types)
seRNA <- subset(seRNA, cells = colnames(seRNA)[keep_cells])
print(table(seRNA$celltype, useNA = "ifany"))

proj <- addGeneIntegrationMatrix(
  ArchRProj   = proj,
  useMatrix   = "GeneScoreMatrix",
  matrixName  = "GeneIntegrationMatrix_Un",
  reducedDims = chosen_dims,
  seRNA       = seRNA,
  addToArrow  = FALSE,
  groupRNA    = "celltype",
  nameCell    = "predictedCell_Un",
  nameGroup   = "predictedGroup_Un",
  nameScore   = "predictedScore_Un",
  force       = TRUE
)

p_un_label <- plotEmbedding(proj, colorBy = "cellColData", name = "predictedGroup_Un",
                            embedding = chosen_umap, size = 0.4) + ggtitle("Unconstrained labels")
p_un_score <- plotEmbedding(proj, colorBy = "cellColData", name = "predictedScore_Un",
                            embedding = chosen_umap, size = 0.4) + ggtitle("Unconstrained score")
print(p_un_label + p_un_score)



# 6.1.2
rna_meta  <- seRNA@meta.data
donor_col <- intersect(c("donor", "Donor", "sample", "Sample", "orig.ident"), colnames(rna_meta))[1]
cat("RNA donor column:", donor_col, "\n")
print(table(rna_meta[[donor_col]]))

rna_donors <- as.character(rna_meta[[donor_col]])
rna_cells  <- colnames(seRNA)

get_rna_cells <- function(code) {
  hit <- rna_donors == code
  if (!any(hit)) hit <- grepl(code, rna_donors)
  rna_cells[hit]
}

build_group_list <- function(map_vec) {
  SimpleList(
    D557 = SimpleList(
      ATAC = proj$cellNames[proj$Sample == "ATAC_557"],
      RNA  = get_rna_cells(map_vec["557"])
    ),
    D558 = SimpleList(
      ATAC = proj$cellNames[proj$Sample == "ATAC_558"],
      RNA  = get_rna_cells(map_vec["558"])
    ),
    Healthy = SimpleList(
      ATAC = proj$cellNames[proj$Sample %in% c("ATAC_HIP043", "ATAC_HIP045")],
      RNA  = get_rna_cells(map_vec["HIP043"])
    )
  )
}

groupList <- build_group_list(rna_donor_map)
counts_gl <- sapply(groupList, function(g) c(ATAC = length(g$ATAC), RNA = length(g$RNA)))
print(counts_gl)

if (!all(counts_gl > 0) && all(c("C2", "C3", "H4") %in% rna_donors)) {
  warning("Default RNA donor IDs had 0 cells; falling back to C2/C3/H4.")
  rna_donor_map <- c("557" = "C2", "558" = "C3", "HIP043" = "H4")
  groupList <- build_group_list(rna_donor_map)
  counts_gl <- sapply(groupList, function(g) c(ATAC = length(g$ATAC), RNA = length(g$RNA)))
  print(counts_gl)
}
stopifnot(all(counts_gl > 0))

proj <- addGeneIntegrationMatrix(
  ArchRProj   = proj,
  useMatrix   = "GeneScoreMatrix",
  matrixName  = "GeneIntegrationMatrix",
  reducedDims = chosen_dims,
  seRNA       = seRNA,
  addToArrow  = TRUE,
  groupList   = groupList,
  groupRNA    = "celltype",
  nameCell    = "predictedCell",
  nameGroup   = "predictedGroup",
  nameScore   = "predictedScore",
  force       = TRUE
)

p_con_label <- plotEmbedding(proj, colorBy = "cellColData", name = "predictedGroup",
                             embedding = chosen_umap, size = 0.4) + ggtitle("Constrained labels")
p_con_score <- plotEmbedding(proj, colorBy = "cellColData", name = "predictedScore",
                             embedding = chosen_umap, size = 0.4) + ggtitle("Constrained score")
print(p_con_label + p_con_score)

meta <- as.data.frame(getCellColData(proj))
meta$Label_Changed <- meta$predictedGroup_Un != meta$predictedGroup

int_comp <- data.frame(
  Sample           = sort(unique(meta$Sample)),
  Median_Score_Un  = round(tapply(meta$predictedScore_Un, meta$Sample, median, na.rm = TRUE), 3),
  Median_Score_Con = round(tapply(meta$predictedScore,    meta$Sample, median, na.rm = TRUE), 3),
  Frac_Changed     = round(tapply(meta$Label_Changed,     meta$Sample, mean,   na.rm = TRUE), 3)
)
print(int_comp)
cat("Overall fraction of changed labels:", round(mean(meta$Label_Changed, na.rm = TRUE), 3), "\n")
write.csv(int_comp, file.path(dir_exports3, "table_6_1_integration_scores.csv"), row.names = FALSE)

# 6.1.3
cM <- as.matrix(confusionMatrix(i = proj@cellColData[, chosen_clust], j = proj$predictedGroup))
cM <- cM[order(as.numeric(sub("C", "", rownames(cM)))), , drop = FALSE]
cM_pct <- round(cM / rowSums(cM) * 100, 1)
print(cM_pct)

clust2type <- colnames(cM)[apply(cM, 1, which.max)]
names(clust2type) <- rownames(cM)

cluster_annot <- data.frame(
  Cluster     = rownames(cM),
  Cells       = rowSums(cM),
  CellType    = clust2type,
  Pct_Top     = apply(cM_pct, 1, max),
  Second      = apply(cM_pct, 1, function(x) names(sort(x, decreasing = TRUE))[2]),
  Pct_Second  = apply(cM_pct, 1, function(x) sort(x, decreasing = TRUE)[2])
)
print(cluster_annot)
write.csv(cM_pct,        file.path(dir_exports3, "table_6_1_3_confusion_pct.csv"))
write.csv(cluster_annot, file.path(dir_exports3, "table_6_1_3_cluster_annotation.csv"), row.names = FALSE)

proj$Cluster_CellType <- unname(clust2type[proj@cellColData[, chosen_clust]])

hm_cm <- Heatmap(cM_pct, name = "% of cluster", cluster_rows = FALSE, cluster_columns = FALSE,
                 column_title = "Predicted label (constrained)", row_title = "Cluster")
draw(hm_cm)

# 6.2
all_types <- sort(unique(c(meta$predictedGroup, as.character(rna_meta$celltype))))
atac_donor <- sub("ATAC_", "", meta$Sample)

df_props <- NULL
for (d in names(rna_donor_map)) {
  rna_d <- rna_cells %in% get_rna_cells(rna_donor_map[d])
  a <- factor(meta$predictedGroup[atac_donor == d], levels = all_types)
  r <- factor(as.character(rna_meta$celltype)[rna_d], levels = all_types)
  df_props <- rbind(df_props, data.frame(
    Donor     = d,
    CellType  = all_types,
    ATAC_Prop = round(as.numeric(prop.table(table(a))), 4),
    RNA_Prop  = round(as.numeric(prop.table(table(r))), 4)
  ))
}
df_props$Diff <- round(df_props$ATAC_Prop - df_props$RNA_Prop, 4)
print(df_props[order(df_props$Donor, -abs(df_props$Diff)), ])
write.csv(df_props, file.path(dir_exports3, "table_6_2_proportions_atac_vs_rna.csv"), row.names = FALSE)

p_props <- ggplot(df_props, aes(x = RNA_Prop, y = ATAC_Prop, colour = CellType)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.5) +
  geom_text(aes(label = CellType), size = 2.5, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE) +
  facet_wrap(~ Donor) +
  theme_bw() +
  labs(title = "Cell type proportions: scATAC (predicted) vs scRNA",
       x = "scRNA-seq proportion", y = "scATAC-seq proportion")
print(p_props)

# 6.3.1
genes3 <- c("CD8A", "MS4A1", "CD14")

proj <- addImputeWeights(proj, reducedDims = chosen_dims)

p_gim <- plotEmbedding(proj, colorBy = "GeneIntegrationMatrix", name = genes3,
                       embedding = chosen_umap, imputeWeights = getImputeWeights(proj))
p_gsm <- plotEmbedding(proj, colorBy = "GeneScoreMatrix", name = genes3,
                       embedding = chosen_umap, imputeWeights = getImputeWeights(proj))

# 6.3.2
table3_genes <- c("CD3D", "CD4", "CD8A", "CCR7", "IL7R",
                  "GATA3", "TBX21", "RORC", "FOXP3", "CD28",
                  "NKG7", "GNLY", "NCAM1", "FCGR3A", "MS4A1",
                  "PAX5", "CD79A", "MZB1", "CD14", "LYZ",
                  "CSF1R", "IRF8", "HLA-DRA", "CD34", "GATA1")

gs_se  <- getMatrixFromProject(proj, useMatrix = "GeneScoreMatrix")
gim_se <- getMatrixFromProject(proj, useMatrix = "GeneIntegrationMatrix")
gs_mat  <- assay(gs_se);  rownames(gs_mat)  <- rowData(gs_se)$name
gim_mat <- assay(gim_se); rownames(gim_mat) <- rowData(gim_se)$name

cells    <- intersect(colnames(gs_mat), colnames(gim_mat))
genes_ok <- table3_genes[table3_genes %in% rownames(gs_mat) & table3_genes %in% rownames(gim_mat)]
cat("Table 3 genes missing:", setdiff(table3_genes, genes_ok), "\n")

gs_t3  <- as.matrix(gs_mat[genes_ok, cells])
gim_t3 <- as.matrix(gim_mat[genes_ok, cells])
clust_cells <- proj@cellColData[cells, chosen_clust]
rm(gs_se, gim_se, gs_mat, gim_mat); gc()

cor_t3 <- data.frame(Gene = genes_ok, SingleCell_Cor = NA, ClusterMean_Cor = NA)
for (i in seq_along(genes_ok)) {
  g <- genes_ok[i]
  cor_t3$SingleCell_Cor[i]  <- cor(gs_t3[g, ], gim_t3[g, ])
  cor_t3$ClusterMean_Cor[i] <- cor(tapply(gs_t3[g, ],  clust_cells, mean),
                                   tapply(gim_t3[g, ], clust_cells, mean))
}
cor_t3[, 2:3] <- round(cor_t3[, 2:3], 3)
cor_t3 <- cor_t3[order(-cor_t3$ClusterMean_Cor), ]
print(cor_t3)
write.csv(cor_t3, file.path(dir_exports3, "table_6_3_2_genescore_vs_expression.csv"), row.names = FALSE)

p_cor <- ggplot(cor_t3, aes(x = SingleCell_Cor, y = ClusterMean_Cor, label = Gene)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(colour = "steelblue", size = 2.5) +
  geom_text(size = 3, vjust = -0.8, check_overlap = TRUE) +
  theme_bw() +
  labs(title = "Gene score vs integrated expression",
       x = "Correlation across single cells", y = "Correlation across cluster means")
print(p_cor)

plotPDF(p_un_label, p_un_score, p_con_label, p_con_score, hm_cm, p_props, p_cor,
        name = "fig_6_integration", ArchRProj = proj, addDOC = FALSE, width = 9, height = 7)
plotPDF(plotList = c(p_gim, p_gsm), name = "fig_6_3_1_gim_vs_gsm",
        ArchRProj = proj, addDOC = FALSE, width = 6, height = 6)

# 7.1.1
proj <- addMotifAnnotations(ArchRProj = proj, motifSet = "cisbp", name = "Motif", force = TRUE)

# 7.1.2
proj <- addBgdPeaks(proj, force = TRUE)
proj <- addDeviationsMatrix(proj, peakAnnotation = "Motif", force = TRUE)

plotVarDev <- getVarDeviations(proj, name = "MotifMatrix", plot = TRUE)
print(plotVarDev)

var_dev <- as.data.frame(getVarDeviations(proj, name = "MotifMatrix", plot = FALSE))
print(head(var_dev, 10))
write.csv(head(var_dev, 30), file.path(dir_exports3, "table_7_1_2_top_variable_motifs.csv"), row.names = FALSE)

top2 <- paste0("z:", head(var_dev$name, 2))
p_top2 <- plotEmbedding(proj, colorBy = "MotifMatrix", name = top2,
                        embedding = chosen_umap, imputeWeights = getImputeWeights(proj))

# 7.1.3
all_motifs <- getFeatures(proj, useMatrix = "MotifMatrix")
tfs  <- c("SPI1", "CEBPB", "PAX5", "EBF1", "TBX21", "EOMES", "IRF8")
tf_z <- grep(paste0("^z:(", paste(tfs, collapse = "|"), ")_"), all_motifs, value = TRUE)
print(tf_z)

p_tf_violin <- plotGroups(proj, groupBy = chosen_clust, colorBy = "MotifMatrix",
                          name = tf_z, imputeWeights = NULL,
                          plotAs = "violin", alpha = 0.4, addBoxPlot = TRUE)

# 7.2.1
motif_se <- getMatrixFromProject(proj, useMatrix = "MotifMatrix")
z_mat    <- assay(motif_se, "z")
z_clust  <- proj@cellColData[colnames(z_mat), chosen_clust]
rm(motif_se); gc()

irf8_feat  <- grep("^IRF8_", rownames(z_mat), value = TRUE)[1]
irf8_means <- tapply(z_mat[irf8_feat, ], z_clust, mean)
irf8_by_cluster <- data.frame(
  Cluster  = names(irf8_means),
  CellType = clust2type[names(irf8_means)],
  Mean_Z   = round(as.numeric(irf8_means), 3)
)
irf8_by_cluster <- irf8_by_cluster[order(-irf8_by_cluster$Mean_Z), ]
print(irf8_by_cluster)
write.csv(irf8_by_cluster, file.path(dir_exports3, "table_7_2_1_irf8_by_cluster.csv"), row.names = FALSE)

top_irf8_cl <- irf8_by_cluster$Cluster[1]
fam <- grep("^(IRF|SPI|SPIB)", rownames(z_mat), value = TRUE)
fam_means <- sort(rowMeans(z_mat[fam, z_clust == top_irf8_cl, drop = FALSE]), decreasing = TRUE)
fam_table <- data.frame(Motif = names(fam_means), Mean_Z = round(fam_means, 3))
print(head(fam_table, 10))
write.csv(fam_table, file.path(dir_exports3, "table_7_2_1_irf_ets_family_top_cluster.csv"), row.names = FALSE)

# 7.2.2
pax5_feat <- grep("^PAX5_", rownames(z_mat), value = TRUE)[1]

df_pax5 <- data.frame(
  Cluster    = clust_cells,
  Motif_Z    = z_mat[pax5_feat, cells],
  GeneScore  = gs_t3["PAX5", ],
  Expression = gim_t3["PAX5", ]
)
pax5_sum <- aggregate(cbind(Motif_Z, GeneScore, Expression) ~ Cluster, data = df_pax5, FUN = mean)
pax5_sum$CellType <- clust2type[pax5_sum$Cluster]
pax5_sum <- pax5_sum[order(as.numeric(sub("C", "", pax5_sum$Cluster))), ]
print(pax5_sum)
write.csv(pax5_sum, file.path(dir_exports3, "table_7_2_2_pax5_by_cluster.csv"), row.names = FALSE)

pax5_long <- data.frame(
  Cluster = rep(paste0(pax5_sum$Cluster, " (", pax5_sum$CellType, ")"), 3),
  Measure = rep(c("Motif_Z", "GeneScore", "Expression"), each = nrow(pax5_sum)),
  Value   = c(pax5_sum$Motif_Z, pax5_sum$GeneScore, pax5_sum$Expression)
)
pax5_long$Cluster <- factor(pax5_long$Cluster, levels = unique(pax5_long$Cluster))

p_pax5 <- ggplot(pax5_long, aes(x = Cluster, y = Value, fill = Measure)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~ Measure, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "PAX5 per cluster", x = "Cluster", y = "Mean value")
print(p_pax5)

plotPDF(plotVarDev, p_pax5, name = "fig_7_motifs_pax5",
        ArchRProj = proj, addDOC = FALSE, width = 9, height = 7)
plotPDF(plotList = c(p_top2, p_tf_violin), name = "fig_7_motif_umaps_violins",
        ArchRProj = proj, addDOC = FALSE, width = 6, height = 6)

# 8.1
proj <- addPeak2GeneLinks(ArchRProj = proj, reducedDims = chosen_dims,
                          useMatrix = "GeneIntegrationMatrix")

p2g <- getPeak2GeneLinks(proj, corCutOff = 0.45, resolution = 1, returnLoops = FALSE)

p2g_counts <- data.frame(
  Links = nrow(p2g),
  Peaks = length(unique(p2g$idxATAC)),
  Genes = length(unique(p2g$idxRNA))
)
print(p2g_counts)
write.csv(p2g_counts, file.path(dir_exports3, "table_8_1_p2g_counts.csv"), row.names = FALSE)

# 8.2
p_p2g_heat <- plotPeak2GeneHeatmap(proj, groupBy = "predictedGroup", corCutOff = 0.45, k = 6)
draw(p_p2g_heat, heatmap_legend_side = "bot", annotation_legend_side = "bot")

plotPDF(p_p2g_heat, name = "fig_8_2_p2g_heatmap",
        ArchRProj = proj, addDOC = FALSE, width = 10, height = 8)

# 8.3
target_gene <- "MS4A1"

p2g_peaks <- metadata(p2g)$peakSet
p2g_genes <- metadata(p2g)$geneSet

links_gene   <- p2g[p2g_genes$name[p2g$idxRNA] == target_gene, ]
linked_peaks <- p2g_peaks[links_gene$idxATAC]

gene_gr  <- getGenes(proj)
gene_gr  <- gene_gr[which(gene_gr$symbol == target_gene)]
gene_tss <- resize(gene_gr, width = 1, fix = "start")

peak_mid <- start(resize(linked_peaks, width = 1, fix = "center"))
dist_tss <- peak_mid - start(gene_tss)
if (as.character(strand(gene_gr)) == "-") dist_tss <- -dist_tss

links_table <- data.frame(
  Chr         = as.character(seqnames(linked_peaks)),
  Start       = start(linked_peaks),
  End         = end(linked_peaks),
  PeakType    = linked_peaks$peakType,
  Dist_to_TSS = dist_tss,
  Correlation = round(links_gene$Correlation, 3),
  FDR         = signif(links_gene$FDR, 3)
)
links_table <- links_table[order(abs(links_table$Dist_to_TSS)), ]
cat(target_gene, "- linked peaks:", nrow(links_table), "\n")
print(links_table)
write.csv(links_table, file.path(dir_exports3, paste0("table_8_3_links_", target_gene, ".csv")), row.names = FALSE)

win <- if (length(dist_tss) > 0) max(50000, max(abs(dist_tss)) + 10000) else 50000

p2g_loops <- getPeak2GeneLinks(proj, corCutOff = 0.45, resolution = 1, returnLoops = TRUE)

p_track <- plotBrowserTrack(proj, groupBy = chosen_clust, geneSymbol = target_gene,
                            upstream = win, downstream = win, loops = p2g_loops)

plotPDF(plotList = p_track, name = paste0("fig_8_3_p2g_track_", target_gene),
        ArchRProj = proj, addDOC = FALSE, width = 8, height = 7)

proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week3,
                         overwrite = TRUE, load = TRUE)



if (!exists("out_root")) {
  out_root <- normalizePath(Sys.getenv("SCB_P2_OUT_DIR", unset = "outputs_project2"), mustWork = FALSE)
}
dir_week3    <- file.path(out_root, "Project2_Week3_Final")
dir_week4    <- file.path(out_root, "Project2_Week4_Final")
dir_exports4 <- file.path(out_root, "exports_week4")
dir.create(dir_exports4, recursive = TRUE, showWarnings = FALSE)


proj <- loadArchRProject(path = dir_week3)
proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week4,
                         overwrite = TRUE, load = TRUE)




chosen_clust <- "Clusters_Harmony"
chosen_dims  <- "Harmony"
chosen_umap  <- "UMAPHarmony"

print(table(proj$Condition))
print(table(proj$predictedGroup))

da_cutoff <- "FDR <= 0.1 & abs(Log2FC) >= 0.5"

# 9.1.1
markers_all <- getMarkerFeatures(
  ArchRProj  = proj,
  useMatrix  = "PeakMatrix",
  groupBy    = "Condition",
  useGroups  = "COVID-19",
  bgdGroups  = "Healthy",
  bias       = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon",
  maxCells   = 2000
)

fdr_all <- assays(markers_all)$FDR[, 1]
lfc_all <- assays(markers_all)$Log2FC[, 1]

p_ma_all  <- plotMarkers(markers_all, name = "COVID-19", cutOff = da_cutoff, plotAs = "MA") +
  ggtitle("All cells: COVID vs healthy (MA)")
p_vol_all <- plotMarkers(markers_all, name = "COVID-19", cutOff = da_cutoff, plotAs = "Volcano") +
  ggtitle("All cells: COVID vs healthy (volcano)")
print(p_ma_all + p_vol_all)

# 9.1.2
comp_sample <- prop.table(table(proj$Sample, proj$predictedGroup), margin = 1)
comp_cond   <- prop.table(table(proj$Condition, proj$predictedGroup), margin = 1)
print(round(comp_sample * 100, 1))
print(round(comp_cond * 100, 1))
write.csv(round(as.data.frame.matrix(comp_sample) * 100, 2),
          file.path(dir_exports4, "table_9_1_2_composition_per_sample_pct.csv"))
write.csv(round(as.data.frame.matrix(comp_cond) * 100, 2),
          file.path(dir_exports4, "table_9_1_2_composition_per_condition_pct.csv"))

df_comp <- as.data.frame(comp_sample)
colnames(df_comp) <- c("Sample", "CellType", "Fraction")

p_comp <- ggplot(df_comp, aes(x = Sample, y = Fraction, fill = CellType)) +
  geom_col() +
  theme_bw() +
  labs(title = "Cell type composition per sample", y = "Fraction of cells")
print(p_comp)

#9.2
mono_types <- grep("CD14|CD16|Mono", unique(proj$predictedGroup), value = TRUE, ignore.case = TRUE)
print(mono_types)  


proj_mono <- proj[proj$predictedGroup %in% mono_types]
cat("Monocytes:", nCells(proj_mono), "\n")

mono_labels <- as.data.frame.matrix(table(proj_mono$Sample, proj_mono$predictedGroup))
print(mono_labels)
write.csv(mono_labels, file.path(dir_exports4, "table_9_2_1_monocyte_labels_per_sample.csv"))

markers_mono <- getMarkerFeatures(
  ArchRProj  = proj_mono,
  useMatrix  = "PeakMatrix",
  groupBy    = "Condition",
  useGroups  = "COVID-19",
  bgdGroups  = "Healthy",
  bias       = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon",
  maxCells   = 2000
)

fdr_mono <- assays(markers_mono)$FDR[, 1]
lfc_mono <- assays(markers_mono)$Log2FC[, 1]

up_mono   <- which(fdr_mono <= 0.1 & lfc_mono >= 0.5)
down_mono <- which(fdr_mono <= 0.1 & lfc_mono <= -0.5)

da_counts <- data.frame(
  Comparison   = c("All cells", "Monocytes"),
  Up_in_COVID  = c(sum(fdr_all <= 0.1 & lfc_all >= 0.5, na.rm = TRUE), length(up_mono)),
  Up_in_Healthy = c(sum(fdr_all <= 0.1 & lfc_all <= -0.5, na.rm = TRUE), length(down_mono))
)
print(da_counts)
write.csv(da_counts, file.path(dir_exports4, "table_9_da_peak_counts.csv"), row.names = FALSE)

p_ma_mono  <- plotMarkers(markers_mono, name = "COVID-19", cutOff = da_cutoff, plotAs = "MA") +
  ggtitle("Monocytes: COVID vs healthy (MA)")
p_vol_mono <- plotMarkers(markers_mono, name = "COVID-19", cutOff = da_cutoff, plotAs = "Volcano") +
  ggtitle("Monocytes: COVID vs healthy (volcano)")
print(p_ma_mono + p_vol_mono)

plotPDF(p_ma_all, p_vol_all, p_comp, p_ma_mono, p_vol_mono,
        name = "fig_9_differential_accessibility", ArchRProj = proj,
        addDOC = FALSE, width = 8, height = 6)

# 9.3
peak_se  <- getMatrixFromProject(proj_mono, useMatrix = "PeakMatrix")
peak_mat <- assay(peak_se)
peak_mat <- peak_mat[, colnames(peak_mat) %in% proj_mono$cellNames]

cell_sample <- as.character(proj_mono@cellColData[colnames(peak_mat), "Sample"])
samples     <- sort(unique(cell_sample))

pb  <- sapply(samples, function(s) Matrix::rowSums(peak_mat[, cell_sample == s, drop = FALSE]))
cpm <- t(t(pb) / colSums(pb)) * 1e6

peak_rr  <- rowRanges(peak_se)
key_mat  <- paste(seqnames(peak_rr), start(peak_rr), end(peak_rr))
mk_rd    <- rowData(markers_mono)
key_mark <- paste(mk_rd$seqnames, mk_rd$start, mk_rd$end)

sig_rows <- match(key_mark[c(up_mono, down_mono)], key_mat)
sig_rows <- sig_rows[!is.na(sig_rows)]
cat("Significant peaks found in peak matrix:", length(sig_rows), "\n")
rm(peak_mat); gc()

healthy_cpm <- rowMeans(cpm[, c("ATAC_HIP043", "ATAC_HIP045")])
lfc_557 <- log2(cpm[sig_rows, "ATAC_557"] + 1) - log2(healthy_cpm[sig_rows] + 1)
lfc_558 <- log2(cpm[sig_rows, "ATAC_558"] + 1) - log2(healthy_cpm[sig_rows] + 1)

donor_check <- data.frame(
  N_Peaks       = length(sig_rows),
  Pearson_r     = round(cor(lfc_557, lfc_558), 3),
  Frac_SameSign = round(mean(sign(lfc_557) == sign(lfc_558)), 3)
)
print(donor_check)
write.csv(donor_check, file.path(dir_exports4, "table_9_3_donor_consistency.csv"), row.names = FALSE)

p_donor <- ggplot(data.frame(LFC_557 = lfc_557, LFC_558 = lfc_558), aes(x = LFC_557, y = LFC_558)) +
  geom_point(alpha = 0.3, size = 0.8) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red") +
  theme_bw() +
  labs(title = "Monocyte DA peaks: log2FC per COVID donor vs healthy",
       subtitle = paste0("r = ", donor_check$Pearson_r,
                         ", same sign = ", donor_check$Frac_SameSign * 100, "%"),
       x = "log2FC ATAC_557 vs healthy", y = "log2FC ATAC_558 vs healthy")
print(p_donor)

# 9.4
if (length(up_mono) == 0 || length(down_mono) == 0) {
  stop("No significant monocyte peaks in one direction - check the cut-offs in 9.2")
}

enr_covid <- peakAnnoEnrichment(seMarker = markers_mono, ArchRProj = proj_mono,
                                peakAnnotation = "Motif", cutOff = "FDR <= 0.1 & Log2FC >= 0.5")
enr_healthy <- peakAnnoEnrichment(seMarker = markers_mono, ArchRProj = proj_mono,
                                  peakAnnotation = "Motif", cutOff = "FDR <= 0.1 & Log2FC <= -0.5")

make_enr_table <- function(enr) {
  df <- data.frame(
    Motif      = rownames(enr),
    mlog10Padj = round(assays(enr)$mlog10Padj[, 1], 3),
    Enrichment = round(assays(enr)$Enrichment[, 1], 3)
  )
  df <- df[order(-df$mlog10Padj), ]
  df$Rank <- seq_len(nrow(df))
  df
}

df_enr_covid   <- make_enr_table(enr_covid)
df_enr_healthy <- make_enr_table(enr_healthy)
print(head(df_enr_covid, 20))
print(head(df_enr_healthy, 20))
write.csv(head(df_enr_covid, 50),   file.path(dir_exports4, "table_9_4_motifs_covid_top50.csv"),   row.names = FALSE)
write.csv(head(df_enr_healthy, 50), file.path(dir_exports4, "table_9_4_motifs_healthy_top50.csv"), row.names = FALSE)

nfkb <- "^(NFKB1|NFKB2|RELA|RELB|REL)_"
nfkb_table <- rbind(
  cbind(Set = "COVID",   df_enr_covid[grepl(nfkb, df_enr_covid$Motif), ]),
  cbind(Set = "Healthy", df_enr_healthy[grepl(nfkb, df_enr_healthy$Motif), ])
)
print(nfkb_table)
write.csv(nfkb_table, file.path(dir_exports4, "table_9_4_nfkb_ranks.csv"), row.names = FALSE)

plot_enr <- function(df, title) {
  ggplot(df, aes(x = Rank, y = mlog10Padj)) +
    geom_point(size = 1, colour = "grey40") +
    geom_text(data = head(df, 10), aes(label = Motif), size = 2.5, hjust = -0.1, check_overlap = TRUE) +
    theme_bw() +
    labs(title = title, x = "Rank", y = "-log10(adj. p)")
}
p_enr_covid   <- plot_enr(df_enr_covid,   "Motifs enriched in COVID monocyte peaks")
p_enr_healthy <- plot_enr(df_enr_healthy, "Motifs enriched in healthy monocyte peaks")
print(p_enr_covid + p_enr_healthy)

plotPDF(p_donor, p_enr_covid, p_enr_healthy,
        name = "fig_9_donor_and_motif_enrichment", ArchRProj = proj,
        addDOC = FALSE, width = 8, height = 6)

# 10.1
proj_mono <- addGroupCoverages(ArchRProj = proj_mono, groupBy = "Condition",
                               minReplicates = 2, maxReplicates = 5, force = TRUE)

motif_pos <- getPositions(proj_mono, name = "Motif")

fp_motifs <- unique(c(
  df_enr_covid$Motif[1],
  df_enr_healthy$Motif[1],
  grep("^NFKB1_", names(motif_pos), value = TRUE)[1],
  grep("^SPI1_",  names(motif_pos), value = TRUE)[1],
  grep("^FOSL1_", names(motif_pos), value = TRUE)[1]
))
print(fp_motifs)

seFoot <- getFootprints(ArchRProj = proj_mono, positions = motif_pos[fp_motifs], groupBy = "Condition")

# 10.2
plotFootprints(seFoot, ArchRProj = proj_mono, normMethod = "None",
               plotName = "fig_10_footprints_none", addDOC = FALSE, smoothWindow = 5)
plotFootprints(seFoot, ArchRProj = proj_mono, normMethod = "Subtract",
               plotName = "fig_10_footprints_subtract", addDOC = FALSE, smoothWindow = 5)
plotFootprints(seFoot, ArchRProj = proj_mono, normMethod = "Divide",
               plotName = "fig_10_footprints_divide", addDOC = FALSE, smoothWindow = 5)

rd <- rowData(seFoot)
dip_table <- NULL
for (m in fp_motifs) {
  mat  <- assays(seFoot)[[m]]
  x    <- rd$x[rd$type == "footprint"]
  fp   <- mat[rd$type == "footprint", , drop = FALSE]
  bias <- mat[rd$type == "bias", , drop = FALSE]
  centre <- abs(x) <= 5
  flank  <- abs(x) >= 200
  for (g in colnames(mat)) {
    raw_ratio  <- mean(fp[centre, g])   / mean(fp[flank, g])
    bias_ratio <- mean(bias[centre, g]) / mean(bias[flank, g])
    dip_table <- rbind(dip_table, data.frame(
      Motif = m, Group = g,
      Raw_Centre_vs_Flank  = round(raw_ratio, 3),
      Bias_Centre_vs_Flank = round(bias_ratio, 3),
      Raw_divided_by_Bias  = round(raw_ratio / bias_ratio, 3)
    ))
  }
}
print(dip_table)
write.csv(dip_table, file.path(dir_exports4, "table_10_2_footprint_dip.csv"), row.names = FALSE)

# 11.1
proj <- addCoAccessibility(ArchRProj = proj, reducedDims = chosen_dims)

coA <- getCoAccessibility(proj, corCutOff = 0.5, resolution = 1, returnLoops = FALSE)
n_pairs <- sum(coA$queryHits < coA$subjectHits)    
cat("Co-accessible peak pairs (r > 0.5):", n_pairs, "\n")

coA_loops <- getCoAccessibility(proj, corCutOff = 0.5, resolution = 1, returnLoops = TRUE)

genes_coA <- c("MS4A1", "CD14")
p_coA_tracks <- plotBrowserTrack(proj, groupBy = chosen_clust, geneSymbol = genes_coA,
                                 upstream = 50000, downstream = 50000, loops = coA_loops)
plotPDF(plotList = p_coA_tracks, name = "fig_11_coaccessibility_tracks",
        ArchRProj = proj, addDOC = FALSE, width = 8, height = 7)

# 11.2
target_gene <- "MS4A1"

gene_gr  <- getGenes(proj)
gene_gr  <- gene_gr[which(gene_gr$symbol == target_gene)]
gene_tss <- resize(gene_gr, width = 1, fix = "start")
prom     <- promoters(gene_tss, upstream = 2000, downstream = 100)

coA_peaks    <- metadata(coA)$peakSet
prom_idx     <- which(overlapsAny(coA_peaks, prom))
partner_idx  <- setdiff(unique(coA$subjectHits[coA$queryHits %in% prom_idx]), prom_idx)
coA_partners <- coA_peaks[partner_idx]

p2g <- getPeak2GeneLinks(proj, corCutOff = 0.45, resolution = 1, returnLoops = FALSE)
p2g_genes <- metadata(p2g)$geneSet
p2g_peaks <- metadata(p2g)$peakSet
p2g_target_peaks <- p2g_peaks[p2g$idxATAC[p2g_genes$name[p2g$idxRNA] == target_gene]]

n_both <- sum(overlapsAny(coA_partners, p2g_target_peaks))

overlap_summary <- data.frame(
  Gene           = target_gene,
  Promoter_Peaks = length(prom_idx),
  CoAccessible   = length(coA_partners),
  Peak2Gene      = length(p2g_target_peaks),
  Both           = n_both,
  Only_CoAccess  = length(coA_partners) - n_both,
  Only_Peak2Gene = sum(!overlapsAny(p2g_target_peaks, coA_partners)),
  CoA_Pairs_Total = n_pairs
)
print(overlap_summary)
write.csv(overlap_summary, file.path(dir_exports4, "table_11_coacc_vs_p2g.csv"), row.names = FALSE)

proj <- saveArchRProject(ArchRProj = proj, outputDirectory = dir_week4,
                         overwrite = TRUE, load = TRUE)
                         