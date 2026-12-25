###############################################################################
### Loading in libraries and necessary data ###

# Load in necessary libraries 
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggthemes)
library(leidenbase)
library(scales)

# Set seed 
set.seed(1)

# Import counts file (i.e. gene counts per cell_barcode), genes file (i.e. barcode for every gene), and cell file (i.e. barcode for every cell)
counts_raw     <- readMM("C:/RU Medical Epigenomics/Omics_in_Practice/fresh_68k_pbmc_donor_a_raw_gene_bc_matrices/matrices_mex/hg19/matrix.mtx")
gene_vector    <- read.delim("C:/RU Medical Epigenomics/Omics_in_Practice/fresh_68k_pbmc_donor_a_raw_gene_bc_matrices/matrices_mex/hg19/genes.tsv", 
  header = FALSE)
cells_raw      <- readLines("C:/RU Medical Epigenomics/Omics_in_Practice/fresh_68k_pbmc_donor_a_raw_gene_bc_matrices/matrices_mex/hg19/barcodes.tsv")

#############################################################################
### Filter and clean data, and create Seurat object ###
# Verify dimensions and preview the objects
dim(counts_raw)
length(gene_vector)
length(cells_raw)

head(gene_vector)
head(cells_raw)

# Select Ensembl IDs (V1) from gene_vector (matches human hg19 annotations starting with ENSG)
genes_filtered <- gene_vector[grepl("^ENSG", gene_vector$V1), , drop = FALSE]

# Convert the cells_raw character vector into a clean data frame with a barcode column
cells_clean <- data.frame(barcode = cells_raw, stringsAsFactors = FALSE)

# Link to Matrix
rownames(counts_raw) <- genes_filtered$V1
colnames(counts_raw) <- cells_clean$barcode

# Verify that row and column names were assigned properly
head(rownames(counts_raw))
head(colnames(counts_raw))

# Inspect a small subset of the sparse matrix 
as.matrix(counts_raw[1:10, 1:10])

# Convert directly into a Seurat object (automatically filters out empty droplets)
seurat_obj <- CreateSeuratObject(
  counts = counts_raw,
  project = "PBMC_68k",
  min.cells = 3,      # Keep genes expressed in at least 3 cells
  min.features = 200  # Keep cells with at least 200 detected genes
)

# Inspect the newly created Seurat object
seurat_obj

###############################################################################
### Perform QC and filter data ###

# Determine mitochondrial gene percentage first #
# Match Ensembl IDs (V1) where the corresponding gene symbol (V2) starts with "MT-" 
mt_ensembl <- genes_filtered$V1[grep("^MT-", genes_filtered$V2, ignore.case = TRUE)]

# Keep only mitochondrial genes that passed the min.cells filter in seurat_obj
mt_genes <- intersect(mt_ensembl, rownames(seurat_obj))

# Calculate mitochondrial percentage per cell
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, features = mt_genes)

# Create the violin plot for quality control
# Define consistent Dark2 colors for the 3 QC metrics
qc_colors <- c("nFeature_RNA" = "#1B9E77", "nCount_RNA" = "#7570B3", "percent.mt" = "#D95F02")
qc_titles <- c("nFeature_RNA" = "Detected genes per cell", "nCount_RNA" = "Total UMI counts per cell", "percent.mt" = "Mitochondrial reads (%)")

qc_plots <- lapply(names(qc_colors), function(feat) {
  VlnPlot(
    seurat_obj,
    features = feat,
    pt.size = 0.0,
    alpha = 0.15,
    cols = qc_colors[feat]
  ) +
    labs(title = qc_titles[feat], x = NULL, y = feat) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5, color = "#111111"),
      axis.title.y = element_text(size = 9.5, face = "bold", color = "#222222"),
      axis.text = element_text(size = 9, color = "#333333"),
      legend.position = "none",
      panel.grid.major.y = element_line(color = "#F0F0F0", linewidth = 0.4)
    )
})

phi <- (1 + sqrt(5)) / 2

p_sc_qc <- wrap_plots(qc_plots, ncol = 3) +
  plot_annotation(
    title = "Single-cell RNA-seq quality control metrics across filtered cells",
    subtitle = paste0("Distribution of detected genes, UMI counts, and mitochondrial transcript percentage (n = ", ncol(seurat_obj), " cells)"),
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(p_sc_qc)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_QC.svg", width = 11.4, height = 11.4 / phi)
print(p_sc_qc)
dev.off()

# Visualize distribution
# Calculate Pearson correlation between total UMI counts and detected genes
r_val <- round(cor(seurat_obj$nCount_RNA, seurat_obj$nFeature_RNA), 2)
phi <- (1 + sqrt(5)) / 2

# Build clean FeatureScatter with rasterized points so the SVG stays lightweight
p_sc_scatter <- FeatureScatter(
  seurat_obj,
  feature1 = "nCount_RNA",
  feature2 = "nFeature_RNA",
  pt.size = 0.8,
  raster = TRUE,
  cols = "#1B9E77"
) +
  geom_smooth(method = "lm", se = FALSE, color = "#111111", linetype = "dashed", linewidth = 0.6) +
  scale_x_continuous(labels = label_comma(), expand = expansion(mult = 0.05)) +
  scale_y_continuous(labels = label_comma(), expand = expansion(mult = 0.05)) +
  labs(
    title = "Total UMI counts and detected genes scale linearly across single cells",
    subtitle = paste0("Quality control check for library complexity and doublet exclusion (Pearson r = ", r_val, ", n = ", ncol(seurat_obj), " cells)"),
    x = "Total UMI counts per cell (nCount_RNA)",
    y = "Detected genes per cell (nFeature_RNA)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
    plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 12), color = "#555555"),
    axis.title = element_text(size = 11, face = "bold", color = "#222222"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 9.5, color = "#333333"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.4),
    legend.position = "none",
    plot.margin = margin(16, 20, 16, 16)
  )

print(p_sc_scatter)

# Export as sharp vector graphic to your Figures directory
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_FeatureScatter.svg", width = 11.4, height = 11.4 / phi)
print(p_sc_scatter)
dev.off()

# Filter scRNA dataset based on summary QC thresholds
scRNA_analysis <- subset(
  seurat_obj,
  subset = nFeature_RNA > 200 &
    nFeature_RNA <= 1200 &
    nCount_RNA <= 3000 &
    percent.mt <= 5
)

# Check how many cells and features remain after filtering
scRNA_analysis

################################################################################
### Perform UMAP analysis by normalization, feature selection, scaling, and PCA ###

# Perform log normalization
scRNA_analysis <- NormalizeData(scRNA_analysis, normalization.method = "LogNormalize")

# Find variable features (i.e. most variable genes for clustering downstream)
scRNA_analysis <- FindVariableFeatures(scRNA_analysis, selection.method = "vst", nfeatures = 2000)

# Scale the data
scRNA_analysis <- ScaleData(scRNA_analysis)

# Run a principal component analysis on the data
scRNA_analysis <- RunPCA(scRNA_analysis)

# Visualize the variance explained by each PC to determine the optimal number of dimensions
# Set the chosen PC cutoff used for clustering/UMAP
chosen_pcs <- 15
phi <- (1 + sqrt(5)) / 2

elbow_df <- data.frame(
  PC = 1:20,
  Stdev = Stdev(scRNA_analysis)[1:20]
)

p_sc_elbow <- ggplot(elbow_df, aes(x = PC, y = Stdev)) +
  geom_line(color = "#1B9E77", linewidth = 0.75, alpha = 0.7) +
  geom_point(shape = 21, size = 3.2, stroke = 0.9, color = "#1B9E77", fill = alpha("#1B9E77", 0.35)) +
  scale_x_continuous(breaks = seq(0, 20, by = 2), expand = expansion(mult = c(0.03, 0.05))) +
  labs(
    title = "Principal component variance elbow plot guides dimensionality selection",
    subtitle = "Standard deviation explained across the top 20 principal components (scRNA-seq PCA)",
    x = "Principal component (PC)",
    y = "Standard deviation"
  ) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
    plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 12), color = "#555555"),
    axis.title = element_text(size = 11, face = "bold", color = "#222222"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 9.5, color = "#333333"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.4),
    plot.margin = margin(16, 20, 16, 16)
  )

print(p_sc_elbow)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_ElbowPlot.svg", width = 11.4, height = 11.4 / phi)
print(p_sc_elbow)
dev.off()

# Clustering and UMAP dimensionality reduction (adjust dims based on the ElbowPlot if needed)
scRNA_analysis <- FindNeighbors(scRNA_analysis, dims = 1:30)
scRNA_analysis <- FindClusters(scRNA_analysis, resolution = 0.5, algorithm = 4)
scRNA_analysis <- RunUMAP(scRNA_analysis, dims = 1:30)

# Visualize the resulting clusters on the UMAP
n_clusters <- length(unique(Idents(scRNA_analysis)))
umap_cols  <- colorRampPalette(brewer.pal(8, "Dark2"))(n_clusters)
phi <- (1 + sqrt(5)) / 2

p_sc_umap_raw <- DimPlot(
  scRNA_analysis,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  label.size = 3.8,
  pt.size = 0.6,
  raster = TRUE,
  cols = umap_cols
) +
  labs(
    title = "Unsupervised graph-based clustering identifies distinct single-cell populations",
    subtitle = paste0("UMAP projection of ", ncol(scRNA_analysis), " cells colored by Seurat cluster identity (n = ", n_clusters, " clusters)"),
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
    plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 12), color = "#555555"),
    axis.title = element_text(size = 11, face = "bold", color = "#222222"),
    axis.text = element_text(size = 9.5, color = "#333333"),
    legend.position = "right",
    legend.text = element_text(size = 9),
    plot.margin = margin(16, 20, 16, 16)
  )

print(p_sc_umap_raw)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_UMAP_Clusters.svg", width = 11.4, height = 11.4 / phi)
print(p_sc_umap_raw)
dev.off()

# Save Seurat object #
saveRDS(scRNA_analysis, "C:/RU Medical Epigenomics/Omics_in_Practice/scRNA_analysis.R")

################################################################################
### Annotate the different cell types ###
# Find differential expressed marker genes for every cluster
cluster_markers <- FindAllMarkers(
  scRNA_analysis,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# Add readable gene symbols from genes_filtered (matching V1 Ensembl ID to V2 symbol)
cluster_markers$gene_symbol <- genes_filtered$V2[match(cluster_markers$gene, genes_filtered$V1)]

# Extract the top 15 marker genes per cluster based on avg_log2FC
top15_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(n = 15, order_by = avg_log2FC)

# Create a wide table where each column is a cluster and rows 1-15 are the top marker genes
top15_table <- top15_markers %>%
  group_by(cluster) %>%
  mutate(rank = row_number()) %>%
  dplyr::select(cluster, rank, gene_symbol) %>%
  pivot_wider(names_from = cluster, values_from = gene_symbol, names_prefix = "Cluster_")

# Define color palette (13 distinct colors with standardized capitalization)
professional_colors <- c(
  "Naive T-cells"           = "#4E79A7",
  "CD4+ memory T-cells"     = "#76B7B2",
  "CD8+ memory T-cells"     = "#F28E2B",
  "CD8+ naive T-cells"      = "#E15759",
  "Cytotoxic CD8+ T-cells"  = "#B07AA1",
  "NK cells"                = "#59A14F",
  "B-cells"                 = "#EDC948",
  "CD14+ Monocytes"         = "#9C755F",
  "CD16+ Monocytes"         = "#FF9DA7",
  "Dendritic cells"         = "#1B9E77",
  "Platelets"               = "#D95F02",
  "Progenitor cells"        = "#7570B3",
  "Plasma cells"            = "#E7298A"
)

# Reset clusters and rename them to cell type annotations (preserving 1:13 order)
Idents(scRNA_analysis) <- "seurat_clusters"
new_cluster_ids <- names(professional_colors)
names(new_cluster_ids) <- as.character(1:13)
scRNA_analysis <- RenameIdents(scRNA_analysis, new_cluster_ids)
scRNA_analysis$cell_type <- Idents(scRNA_analysis)

# Extract UMAP coordinates and calculate cluster medians for label placement
umap_coords <- as.data.frame(Embeddings(scRNA_analysis, reduction = "umap"))
colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
umap_coords$cell_type <- Idents(scRNA_analysis)

label_positions <- umap_coords |>
  group_by(cell_type) |>
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2),
    .groups = "drop"
  )

phi <- (1 + sqrt(5)) / 2

# Build Annotated UMAP matching Manuscript Style
p_sc_umap <- DimPlot(
  scRNA_analysis,
  reduction = "umap",
  cols = professional_colors,
  pt.size = 0.5,
  alpha = 1,
  label = FALSE,
  raster = TRUE
) +
  geom_label_repel(
    data = label_positions,
    aes(x = UMAP_1, y = UMAP_2, label = cell_type),
    size = 3.1,
    fontface = "bold",
    color = "#111111",
    fill = alpha("white", 0.88),
    label.size = 0.25,
    label.padding = unit(0.16, "lines"),
    box.padding = 0.6,
    point.padding = 0.5,
    force = 20,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "#444444",
    segment.size = 0.35,
    seed = 42
  ) +
  labs(
    title = "Single-cell transcriptomic atlas resolves 13 distinct immune and progenitor populations",
    subtitle = paste0("UMAP projection of the 68k PBMC reference dataset (n = ", format(ncol(scRNA_analysis), big.mark = ","), " cells annotated by canonical marker expression)"),
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Cell Type"
  ) +
  guides(color = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
    plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 12), color = "#555555"),
    axis.title = element_text(size = 11, face = "bold", color = "#222222"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 9.5, color = "#333333"),
    legend.position = "right",
    legend.title = element_text(size = 9.5, face = "bold", color = "#111111"),
    legend.text = element_text(size = 8.8, color = "#222222"),
    legend.key.height = unit(0.42, "cm"),
    plot.margin = margin(16, 20, 16, 16)
  )

print(p_sc_umap)

# Export as sharp SVG to your Figures directory
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure11_scRNA_Annotated_UMAP.svg", width = 11.4, height = 11.4 / phi)
print(p_sc_umap)
dev.off()

################################################################################
### Visualize the marker genes used to annotate your data, indicating how and why the given annotations were chosen ###

# Restore clean cell type identities and order them for the diagonal pattern
Idents(scRNA_analysis) <- scRNA_analysis$cell_type
Idents(scRNA_analysis) <- factor(Idents(scRNA_analysis), levels = rev(levels(scRNA_analysis$cell_type)))

# Define selected marker genes
selected_markers <- c(
  "CCR7",           # Naive T-cells
  "IL7R",           # CD4+ memory T-cells
  "GZMK",           # CD8+ memory T-cells
  "RP11-291B21.2",  # CD8+ naive T-cells
  "GZMH",           # Cytotoxic CD8+ T-cells
  "SPON2",          # NK cells
  "VPREB3",         # B-cells
  "LGALS2",         # CD14+ Monocytes
  "VMO1",           # CD16+ Monocytes
  "LILRA4",         # Dendritic cells
  "CMTM5",          # Platelets
  "HOXA9",          # Progenitor cells
  "TNFRSF17"        # Plasma cells
)

# Map gene symbols to Ensembl IDs present in scRNA_analysis
matched_idx   <- match(selected_markers, genes_filtered$V2)
valid         <- !is.na(matched_idx) & (genes_filtered$V1[matched_idx] %in% rownames(scRNA_analysis))
marker_ids    <- genes_filtered$V1[matched_idx[valid]]
marker_labels <- selected_markers[valid]

# Generate a clean DotPlot for Supplementary Materials
p_sc_dotplot <- DotPlot(
  scRNA_analysis,
  features = marker_ids,
  cols = c("lightgrey", "#1D4E89"),
  dot.scale = 6
) +
  scale_x_discrete(labels = marker_labels) +
  RotatedAxis() +
  labs(
    title = "Canonical marker gene expression validates annotated PBMC cell types",
    x = "Marker Genes",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 12.5, color = "#111111"),
    axis.title.x = element_text(face = "bold", margin = margin(t = 8)),
    axis.text.x = element_text(face = "bold.italic", angle = 45, hjust = 1),
    axis.text.y = element_text(face = "bold", color = "#222222"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.4)
  )

print(p_sc_dotplot)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_Marker_DotPlot.svg", width = 10.5, height = 6.5)
print(p_sc_dotplot)
dev.off()

# Create feature plots indicating the expression of every given marker gene
# Define marker genes paired with their corresponding cell types
marker_info <- data.frame(
  symbol = c(
    "CCR7", "IL7R", "GZMK", "RP11-291B21.2", "GZMH",
    "SPON2", "VPREB3", "LGALS2", "VMO1", "LILRA4",
    "CMTM5", "HOXA9", "TNFRSF17"
  ),
  cell_type = c(
    "Naive T-cells", "CD4+ memory T-cells", "CD8+ memory T-cells",
    "CD8+ naive T-cells", "Cytotoxic CD8+ T-cells", "NK cells",
    "B-cells", "CD14+ Monocytes", "CD16+ Monocytes",
    "Dendritic cells", "Platelets", "Progenitor cells",
    "Plasma cells"
  ),
  stringsAsFactors = FALSE
)

# Match gene symbols to Ensembl IDs present in scRNA_analysis
marker_info$ensembl <- genes_filtered$V1[match(marker_info$symbol, genes_filtered$V2)]
marker_info <- marker_info[!is.na(marker_info$ensembl) & marker_info$ensembl %in% rownames(scRNA_analysis), ]

# Generate individual FeaturePlots with rasterized points so the SVG stays lightweight
plot_list <- lapply(seq_len(nrow(marker_info)), function(i) {
  FeaturePlot(
    scRNA_analysis,
    features = marker_info$ensembl[i],
    pt.size = 0.4,
    order = TRUE,
    raster = TRUE,
    raster.dpi = c(600, 600),
    cols = c("#E5E5E5", "#1D4E89")
  ) +
    labs(title = paste0(marker_info$symbol[i], " (", marker_info$cell_type[i], ")")) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, color = "#111111"),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.key.width = unit(0.25, "cm"),
      legend.key.height = unit(0.45, "cm"),
      legend.text = element_text(size = 7.5)
    )
})

# Combine all 13 FeaturePlots into a 4-column grid with main header
combined_feature_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_annotation(
    title = "Spatial UMAP expression of canonical lineage markers across 68k PBMCs",
    subtitle = "Normalized expression of cluster-defining marker genes validating cell type annotations",
    theme = theme(
      plot.title = element_text(size = 13, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 16, 14, 14)
    )
  )

print(combined_feature_plot)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Figure_scRNA_Marker_FeaturePlots.svg", width = 13.5, height = 11.5)
print(combined_feature_plot)
dev.off()

################################################################################
### Visualize the expression of the TFOI on the UMAP ###
# Retrieve Ensembl ID for PHB2
tfoi_symbol  <- "PHB2"
tfoi_ensembl <- genes_filtered$V1[match(tfoi_symbol, genes_filtered$V2)]

# Exact standardized color palette matching Figure 11 (Annotated UMAP)
professional_colors <- c(
  "Naive T-cells"           = "#4E79A7",
  "CD4+ memory T-cells"     = "#76B7B2",
  "CD8+ memory T-cells"     = "#F28E2B",
  "CD8+ naive T-cells"      = "#E15759",
  "Cytotoxic CD8+ T-cells"  = "#B07AA1",
  "NK cells"                = "#59A14F",
  "B-cells"                 = "#EDC948",
  "CD14+ Monocytes"         = "#9C755F",
  "CD16+ Monocytes"         = "#FF9DA7",
  "Dendritic cells"         = "#1B9E77",
  "Platelets"               = "#D95F02",
  "Progenitor cells"        = "#7570B3",
  "Plasma cells"            = "#E7298A"
)

# Restore clean cell type identities and order by mean PHB2 expression
Idents(scRNA_analysis) <- scRNA_analysis$cell_type
avg_expr <- AverageExpression(scRNA_analysis, features = tfoi_ensembl, assays = "RNA")$RNA
ordered_types <- names(sort(avg_expr[1, ], decreasing = FALSE))
Idents(scRNA_analysis) <- factor(Idents(scRNA_analysis), levels = ordered_types)

# Panel A: Crisp vector UMAP FeaturePlot (pt.size = 0.25, no blurry rasterization)
p_panel_a <- FeaturePlot(
  scRNA_analysis,
  features = tfoi_ensembl,
  pt.size = 0.25,
  order = TRUE,
  raster = FALSE
) +
  scale_color_gradientn(
    colors = c("#E8ECEF", "#9ECAE1", "#2171B5", "#08306B"),
    name = "Normalized\nExpression"
  ) +
  coord_fixed(ratio = 1) +
  labs(
    title = expression(bold("A. Spatial distribution of ") * bolditalic("PHB2")),
    subtitle = "Normalized log-expression across 68k PBMCs",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, hjust = 0, color = "#111111"),
    plot.subtitle = element_text(size = 9, color = "#555555", hjust = 0),
    axis.title = element_text(size = 10, face = "bold", color = "#222222"),
    axis.text = element_text(size = 9, color = "#333333"),
    legend.position = c(0.12, 0.76),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "#CCCCCC", linewidth = 0.35),
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8)
  )

# Panel B: Horizontal Violin + Mean diamond plot ordered by expression
plot_data <- FetchData(scRNA_analysis, vars = c(tfoi_ensembl, "ident"))
colnames(plot_data) <- c("Expression", "CellType")

p_panel_b <- ggplot(plot_data, aes(x = Expression, y = CellType, fill = CellType)) +
  geom_violin(scale = "width", trim = TRUE, color = "#222222", linewidth = 0.35, alpha = 0.85) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.3, fill = "white", color = "#111111", stroke = 0.65) +
  scale_fill_manual(values = professional_colors) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(
    title = expression(bold("B. ") * bolditalic("PHB2") * bold(" expression across cell types")),
    subtitle = "Ranked by mean expression (white diamonds = mean)",
    x = "Normalized Expression",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, hjust = 0, color = "#111111"),
    plot.subtitle = element_text(size = 9, color = "#555555", hjust = 0),
    axis.title.x = element_text(size = 10, face = "bold", color = "#222222", margin = margin(t = 6)),
    axis.text.y = element_text(color = "#111111", face = "bold", size = 9.2),
    axis.text.x = element_text(size = 9, color = "#333333"),
    panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
    legend.position = "none"
  )

# Combine side-by-side with consistent Manuscript Header & Golden Ratio
phi <- (1 + sqrt(5)) / 2

final_figure <- (p_panel_a | p_panel_b) +
  plot_layout(widths = c(1.25, 1)) +
  plot_annotation(
    title = "PHB2 exhibits highest expression in proliferating progenitor and plasma cell populations",
    subtitle = "Single-cell expression profiling of PHB2 across 13 annotated PBMC lineages (68k PBMC dataset)",
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(final_figure)

# Export both as ultra-sharp 600 DPI PNG (best for Word with gradient legends) and SVG
library(ragg)
agg_png("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure12_scRNA_PHB2_Expression.png",
        width = 290, height = 290 / phi, units = "mm", res = 600)
print(final_figure)
dev.off()

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure12_scRNA_PHB2_Expression.svg",
        width = 11.4, height = 11.4 / phi)
print(final_figure)
dev.off()

################################################################################
### do a pseudobulk analysis ###
# Compute average normalized expression per cell type 
pseudobulk_avg <- AverageExpression(
  scRNA_analysis,
  group.by = "cell_type",
  assays = "RNA",
  layer = "data"
)$RNA

# Convert to data frame and map Ensembl IDs (V1) to readable gene symbols (V2)
pseudobulk_df <- as.data.frame(pseudobulk_avg)
pseudobulk_df$ensembl_id  <- rownames(pseudobulk_df)
pseudobulk_df$gene_symbol <- genes_filtered$V2[match(pseudobulk_df$ensembl_id, genes_filtered$V1)]

# Remove rows without a valid gene symbol and aggregate duplicate symbols by mean
pseudobulk_clean <- pseudobulk_df %>%
  filter(!is.na(gene_symbol) & gene_symbol != "") %>%
  dplyr::select(-ensembl_id) %>%
  group_by(gene_symbol) %>%
  summarise(across(everything(), mean), .groups = "drop")

# Load your complete concordant PHB2-bound multi-omics table 
top_concordant <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/top_concordant_genes.rds")

all_concordant_df <- top_concordant %>%
  mutate(
    regulation = ifelse(rna_log2FC > 0, "Concordant UP", "Concordant DOWN")
  ) %>%
  dplyr::select(gene_symbol, regulation, PHB2_score, rna_log2FC, protein_fc, rna_padj, protein_q)

# Join ALL concordant genes with the scRNA-seq pseudobulk table
pseudobulk_all_concordant <- pseudobulk_clean %>%
  inner_join(all_concordant_df, by = "gene_symbol")

# Check how many of the genes were matched in the scRNA-seq dataset
nrow(pseudobulk_all_concordant)

# Compute row-wise Z-scores across the 13 PBMC cell types for all genes
cell_type_cols <- setdiff(colnames(pseudobulk_clean), "gene_symbol")

pseudobulk_zscore_all <- pseudobulk_all_concordant %>%
  rowwise() %>%
  mutate(
    row_mean = mean(c_across(all_of(cell_type_cols))),
    row_sd   = sd(c_across(all_of(cell_type_cols)))
  ) %>%
  mutate(across(
    all_of(cell_type_cols),
    ~ ifelse(row_sd == 0, 0, (.x - row_mean) / row_sd)
  )) %>%
  ungroup() %>%
  dplyr::select(-row_mean, -row_sd)

# Reshape to long format for plotting
long_all_concordant <- pseudobulk_zscore_all %>%
  pivot_longer(
    cols = all_of(cell_type_cols),
    names_to = "CellType",
    values_to = "Z_score"
  )

# Plot a summary comparison across cell types for all genes
p_all_targets <- ggplot(long_all_concordant, aes(x = reorder(CellType, Z_score, FUN = median), y = Z_score, fill = regulation)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, color = "grey20", linewidth = 0.35) +
  facet_wrap(~ regulation, ncol = 1) +
  scale_fill_manual(values = c("Concordant UP" = "#B2182B", "Concordant DOWN" = "#2166AC")) +
  labs(
    title = expression(bold("PBMC Cell-Type Activity of All Concordant ") * bolditalic("PHB2") * bold("-Bound Target Genes")),
    subtitle = paste0("Row-scaled scRNA-seq pseudobulk expression across n = ", nrow(pseudobulk_all_concordant), " multi-omics targets"),
    x = NULL,
    y = "Relative Expression (Row Z-score)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.5, color = "grey40"),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "grey15"),
    strip.text = element_text(face = "bold", size = 10.5),
    strip.background = element_rect(fill = "grey94", color = NA),
    legend.position = "none"
  )

print(p_all_targets)

# Find the Ensembl ID for PHB2 (fallback to gene symbol if needed)
phb2_id <- genes_filtered$V1[genes_filtered$V2 == "PHB2"]
if (length(phb2_id) == 0 || !(phb2_id %in% rownames(scRNA_analysis))) {
  phb2_id <- "PHB2"
}

# Calculate average pseudobulk expression of PHB2 per cell type and order by expression
avg_phb2 <- AverageExpression(
  scRNA_analysis,
  features = phb2_id,
  group.by = "cell_type",
  slot = "data"
)$RNA

phb2_ref <- data.frame(
  CellType  = colnames(avg_phb2),
  PHB2_expr = as.numeric(avg_phb2[1, ])
) |>
  arrange(PHB2_expr) |>
  mutate(
    CellType = factor(CellType, levels = CellType),
    PHB2_Z   = if (sd(PHB2_expr) == 0) rep(0, n()) else as.numeric(scale(PHB2_expr))
  )

max_z_a <- max(abs(phb2_ref$PHB2_Z), na.rm = TRUE)

# Panel A: Endogenous PHB2 expression across PBMC lineages
p_ref <- ggplot(phb2_ref, aes(x = "PHB2\n(Target)", y = CellType, fill = PHB2_Z)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(
    aes(label = sprintf("%.2f", PHB2_expr), color = abs(PHB2_Z) > (0.65 * max_z_a)),
    size = 3.2, fontface = "bold", show.legend = FALSE
  ) +
  scale_color_manual(values = c("FALSE" = "#111111", "TRUE" = "white")) +
  scale_fill_gradient2(
    low = "#377EB8",
    mid = "#F7F7F7",
    high = "#D95F02",
    midpoint = 0,
    limits = c(-max_z_a, max_z_a),
    name = "PHB2\nZ-score"
  ) +
  labs(
    title = expression(bold("A. Baseline ") * bolditalic("PHB2")),
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, hjust = 0.5, color = "#111111"),
    axis.text.y = element_text(face = "bold", color = "#111111", size = 9.5),
    axis.text.x = element_text(face = "bold", color = "#222222", size = 9),
    panel.grid = element_blank(),
    legend.position = "none"
  )

# Aggregate Z-scores across concordant PHB2-bound target genes (preserving y-axis order)
summary_activity_labeled <- long_all_concordant |>
  group_by(CellType, regulation) |>
  summarise(
    mean_Z = mean(Z_score, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    CellType = factor(CellType, levels = levels(phb2_ref$CellType)),
    regulation_label = recode(
      regulation,
      "Concordant DOWN" = "Suppressed by Drug\n(Concordant DOWN)",
      "Concordant UP"   = "Induced by Drug\n(Concordant UP)"
    ),
    regulation_label = factor(
      regulation_label,
      levels = c("Suppressed by Drug\n(Concordant DOWN)", "Induced by Drug\n(Concordant UP)")
    )
  )

max_z_b <- max(abs(summary_activity_labeled$mean_Z), na.rm = TRUE)

# Panel B: Baseline activity of drug-responsive PHB2 target gene sets
p_targets <- ggplot(summary_activity_labeled, aes(x = regulation_label, y = CellType, fill = mean_Z)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(
    aes(label = sprintf("%+.2f", mean_Z), color = abs(mean_Z) > (0.65 * max_z_b)),
    size = 3.2, fontface = "bold", show.legend = FALSE
  ) +
  scale_color_manual(values = c("FALSE" = "#111111", "TRUE" = "white")) +
  scale_fill_gradient2(
    low = "#377EB8",
    mid = "#F7F7F7",
    high = "#D95F02",
    midpoint = 0,
    limits = c(-max_z_b, max_z_b),
    name = "Mean Target\nZ-score"
  ) +
  labs(
    title = "B. Drug-responsive PHB2 target sets",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5, color = "#111111"),
    axis.text.y = element_blank(),
    axis.text.x = element_text(face = "bold", color = "#222222", size = 9),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8.5)
  )

# Combine panels with consistent Manuscript Header & Golden Ratio
phi <- (1 + sqrt(5)) / 2

clear_integration_plot <- (p_ref | p_targets) +
  plot_layout(widths = c(1, 2.2)) +
  plot_annotation(
    title = "Baseline expression of PHB2 and drug-responsive target gene sets varies across PBMC lineages",
    subtitle = "Healthy PBMC pseudobulk expression of PHB2 (A, values = mean log-expression) and 221 concordant K562 target genes (B, D4 vs. 0h)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.5, hjust = 0, color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, hjust = 0, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(clear_integration_plot)

# Export as 600 DPI PNG (best for Word with gradient legends) and SVG
agg_png("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure13_PBMC_Susceptibility_Integration.png",
        width = 290, height = 290 / phi, units = "mm", res = 600)
print(clear_integration_plot)
dev.off()

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure13_PBMC_Susceptibility_Integration.svg",
        width = 11.4, height = 11.4 / phi)
print(clear_integration_plot)
dev.off()

################################################################################
### Check to which cell type the RNA data compares the most before and after drug treatment ###

# Load annotated BRB-seq table (positive = D4 Drug-Perturbed vs. 0h Control)
rna_d4_vs_0h <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R") |>
  filter(!is.na(padj) & !is.na(symbol) & symbol != "") |>
  group_by(symbol) |>
  slice_min(padj, n = 1, with_ties = FALSE) |>
  ungroup() |>
  filter(padj < 0.05) |>
  transmute(
    gene_symbol     = symbol,
    log2FC_D4_vs_0h = log2FoldChange,
    rna_padj        = padj
  )

# Vectorized row-wise Z-score scaling across the 13 PBMC cell types
cell_type_cols <- setdiff(colnames(pseudobulk_clean), "gene_symbol")
pb_mat   <- as.matrix(pseudobulk_clean[, cell_type_cols])
row_means <- rowMeans(pb_mat, na.rm = TRUE)
row_sds   <- apply(pb_mat, 1, sd, na.rm = TRUE)

keep_rows <- !is.na(row_sds) & row_sds > 0
pb_z_mat  <- (pb_mat[keep_rows, ] - row_means[keep_rows]) / row_sds[keep_rows]

pseudobulk_scaled_all <- bind_cols(
  tibble(gene_symbol = pseudobulk_clean$gene_symbol[keep_rows]),
  as_tibble(pb_z_mat)
)

# Join significant BRB-seq DEGs with the row-scaled PBMC pseudobulk table
bulk_sc_joined <- pseudobulk_scaled_all |>
  inner_join(rna_d4_vs_0h, by = "gene_symbol")

# Compute Pearson correlation (r) and p-values for each PBMC cluster
cor_results <- lapply(cell_type_cols, function(ct) {
  test <- cor.test(bulk_sc_joined[[ct]], bulk_sc_joined$log2FC_D4_vs_0h, method = "pearson")
  tibble(
    CellType = ct,
    r        = as.numeric(test$estimate),
    p_val    = test$p.value,
    sig      = ifelse(test$p.value < 0.05, "*", "")
  )
}) |>
  bind_rows() |>
  mutate(
    CellType = factor(CellType, levels = CellType[order(r)])
  )

phi <- (1 + sqrt(5)) / 2

# Build diverging bar chart matching Manuscript Style
similarity_plot <- ggplot(cor_results, aes(x = r, y = CellType, fill = r)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "#222222", linewidth = 0.5) +
  geom_col(width = 0.68, color = "#111111", linewidth = 0.4, alpha = 0.9) +
  geom_text(
    aes(
      label = sprintf("%+.2f%s", r, sig),
      hjust = ifelse(r >= 0, -0.18, 1.18)
    ),
    size = 3.2, fontface = "bold", color = "#111111"
  ) +
  annotate(
    "text", x = -0.08, y = Inf,
    label = "\u2190 Resembles 0h Control",
    vjust = -0.7, color = "#377EB8", fontface = "bold", size = 3.4
  ) +
  annotate(
    "text", x = 0.08, y = Inf,
    label = "Resembles D4 Drug-Perturbed \u2192",
    vjust = -0.7, color = "#D95F02", fontface = "bold", size = 3.4
  ) +
  scale_fill_gradient2(
    low = "#377EB8", mid = "#F7F7F7", high = "#D95F02",
    midpoint = 0, limits = c(-0.15, 0.15), oob = squish
  ) +
  scale_x_continuous(
    limits = c(-0.17, 0.17),
    breaks = c(-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15),
    labels = c("-0.15", "-0.10", "-0.05", "0.00", "0.05", "0.10", "0.15")
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = "PBMC lineages diverge in transcriptional similarity to 0h control and Day 4 drug-perturbed states",
    subtitle = paste0("Pearson correlation (r) between PBMC cluster Z-scores and BRB-seq log2FC (D4 / 0h; n = ", nrow(bulk_sc_joined), " DEGs, *p < 0.05)"),
    x = "Pearson Correlation Coefficient (r)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0, color = "#111111", margin = margin(b = 3)),
    plot.subtitle = element_text(size = 9.5, hjust = 0, color = "#555555", margin = margin(b = 20)),
    axis.text.y = element_text(face = "bold", color = "#111111", size = 9.5),
    axis.text.x = element_text(color = "#333333", size = 9.5),
    axis.title.x = element_text(face = "bold", size = 10.5, color = "#222222", margin = margin(t = 8)),
    panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
    plot.margin = margin(16, 20, 16, 16),
    legend.position = "none"
  )

print(similarity_plot)

# Export as sharp vector graphic
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure14_PBMC_Transcriptomic_Similarity.svg", width = 11.4, height = 11.4 / phi)
print(similarity_plot)
dev.off()

