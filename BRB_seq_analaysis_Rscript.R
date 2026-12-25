library(Seurat)
library(ggplot2)
library(patchwork)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("DESeq2")

library(DESeq2)
library(viridis)
library(RColorBrewer)
library(grid)
library(gridExtra)
##############################################################################
# Source for the code: Alithea genomics: BRB-seq pipeline – downstream analysis best practices ("https://alitheagenomics.com/brb-seq-pipeline-downstream-analysis-best-practices/")

# Set the seed 
set.seed(42)

# Utilize data.table package to read in the brb-seq gene count matrix into R
library(data.table)
data.raw <- fread("C:/RU Medical Epigenomics/Omics_in_Practice/umi_counts.txt", sep="\t", header = T, data.table = F)
rownames(data.raw) <- data.raw[,1]
data.raw <- data.raw[,-1]

# Compute depth per sample
data.meta <- data.frame(samples =colnames(data.raw), depth = colSums(data.raw))

# Change column names to numerical values for clearer distinction in the PCA analysis
colnames(data.raw) <- c('D3_R3','D7_R1','D8_R2',
                        'D4_R3', 'D7_R2', '0h_R2',
                        'D7_R3', 'D8_R1', 'D1_R1',
                        'D3_R1', 'D3_R2', 'D2_R3', 
                        '0h_R3', '6h_R3', 'D1_R2',
                        'D2_R1', 'D4_R2', '6h_R1',
                        'D1_R3', 'D2_R2', 'D4_R1',
                        'D8_R3', '0h_R1', '6h_R2')

# Normalization using limma-voom
library(limma)
data.norm <- voom(counts = data.raw, normalize.method = "quantile")$E

# Perform the PCA
pca <- prcomp(t(data.norm), center = TRUE, scale. = FALSE)
data.pca <- data.frame(pca$x)

# Add sample labels
data.pca$Sample <- colnames(data.raw)

# Calculate % explained variance
var_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

# Plot
library(ggplot2)
library(ggrepel)

# Clean data & enforce strict chronological order for sequential color gradient
time_order <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")

data.pca <- data.pca %>%
  mutate(
    Timepoint = factor(sub("_.*", "", Sample), levels = time_order),
    repel_label = ""  # Empty labels for individual points so ggrepel avoids them
  )

# Calculate centroids and combine with points so labels repel from ALL data points
centroids <- data.pca %>%
  group_by(Timepoint) %>%
  summarise(PC1 = mean(PC1, na.rm = TRUE), PC2 = mean(PC2, na.rm = TRUE), .groups = "drop") %>%
  mutate(repel_label = as.character(Timepoint))

repel_data <- bind_rows(
  data.pca %>% dplyr::select(Timepoint, PC1, PC2, repel_label),
  centroids
)

seq_palette <- brewer.pal(8, "Dark2")
phi <- (1 + sqrt(5)) / 2

ggplot(data.pca, aes(x = PC1, y = PC2)) +
  # Low-salience origin reference lines
  geom_hline(yintercept = 0, linetype = "dashed", color = "#CCCCCC", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#CCCCCC", linewidth = 0.4) +
  
  # Data points: solid border + semi-transparent fill for density effect
  geom_point(
    aes(color = Timepoint, fill = Timepoint),
    shape = 21,
    size = 3.8,
    stroke = 1.1,
    show.legend = FALSE
  ) +
  
  geom_label_repel(
    data = repel_data,
    aes(x = PC1, y = PC2, label = repel_label, color = Timepoint),
    fill = alpha("white", 0.8),
    label.size = 0,           # Removes the box border for cleaner negative space
    label.padding = unit(0.15, "lines"),
    fontface = "bold",
    size = 3.6,
    box.padding = 0.7,
    point.padding = 0.5,
    force = 3,                # Stronger push away from points (fixes D1 overlap)
    min.segment.length = 0.4,
    segment.color = "#888888",
    segment.size = 0.35,
    max.overlaps = Inf,
    seed = 42,
    show.legend = FALSE
  ) +
  
  scale_color_manual(values = seq_palette) +
  scale_fill_manual(values = alpha(seq_palette, 0.35)) +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  
  # Declarative title stating the key biological takeaway + methodological subtitle
  labs(
    title = "Transcriptomic profiles shift progressively across differentiation timepoints",
    subtitle = "PCA of voom-normalized BRB-seq samples",
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)")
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

# Save PCA plot to PC
# Save as SVG (vector graphic - infinite sharpness in Word, zero pixelation)
phi <- (1 + sqrt(5)) / 2

svg(
  filename = "C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure1_PCA.svg",
  width = 11.4,          # in inches (~290 mm)
  height = 11.4 / phi    # Golden Ratio
)
print(last_plot())
dev.off()


##############################################################################
###### DESeq analysis ###### Source: https://olvtools.com/en/documents/deseq2
# Read in data again
data.DESeq <- fread("C:/RU Medical Epigenomics/Omics_in_Practice/umi_counts.txt", sep="\t", header = T, data.table = F)
rownames(data.DESeq) <- data.DESeq[,1]
data.DESeq <- data.DESeq[,-1]

# Compute depth per sample
DESeq.meta <- data.frame(samples =colnames(data.DESeq), depth = colSums(data.DESeq))

# Change column names to numerical values for clearer distinction in the PCA analysis
colnames(data.DESeq) <- c('D3_R3','D7_R1','D8_R2',
                        'D4_R3', 'D7_R2', '0h_R2',
                        'D7_R3', 'D8_R1', 'D1_R1',
                        'D3_R1', 'D3_R2', 'D2_R3', 
                        '0h_R3', '6h_R3', 'D1_R2',
                        'D2_R1', 'D4_R2', '6h_R1',
                        'D1_R3', 'D2_R2', 'D4_R1',
                        'D8_R3', '0h_R1', '6h_R2')

# Make coldata dataframe indicating the different conditions of the raw count table
coldata <- data.frame(condition = factor(c('D3', 'D7', 'D8',
                                           'D4', 'D7', '0h',
                                           'D7', 'D8', 'D1',
                                           'D3', 'D3', 'D2', 
                                           '0h', '6h', 'D1',
                                           'D2', 'D4', '6h',
                                           'D1', 'D2', 'D4',
                                           'D8', '0h', '6h')))

# Make a DESeq dataset from the raw count matrix
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = data.DESeq, colData = coldata, design = ~ condition)

# Run the DESeq analysis
dds <- DESeq(dds)

### To visualize the volcano plot this source was used as a baseline: https://www.biostars.org/p/282295/ 
# Call ENSG library
library(org.Hs.eg.db)

# specify which timepoints to compare (e.g., D4 versus 0h)
res <- results(dds, contrast = c("condition", "D4", "0h"))
topT <- na.omit(as.data.frame(res)) # Remove genes with NA p-values
topT$gene <- rownames(topT) # Extract gene names from rownames

# Convert ALL ENSG IDs in topT to official gene symbols
clean_ensg <- sub("\\..*", "", topT$gene)
topT$symbol <- mapIds(org.Hs.eg.db, keys = clean_ensg, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
topT$symbol <- ifelse(is.na(topT$symbol), topT$gene, topT$symbol) # Keep ENSG if no symbol exists

saveRDS(topT, "C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")
topT <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")

# Classify differential expression status
topT <- topT %>%
  mutate(
    status = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE                              ~ "Not significant"
    ),
    status = factor(status, levels = c("Downregulated", "Not significant", "Upregulated")),
    neg_log10_padj = -log10(padj)
  )

# Select top 10 annotated DEGs per direction (excluding raw ENSG IDs & PHB2)
top_up_ids <- topT %>%
  filter(status == "Upregulated", symbol != "PHB2", !grepl("^ENSG", symbol), !is.na(symbol)) %>%
  arrange(padj) %>%
  slice_head(n = 10) %>%
  pull(symbol)

top_down_ids <- topT %>%
  filter(status == "Downregulated", symbol != "PHB2", !grepl("^ENSG", symbol), !is.na(symbol)) %>%
  arrange(padj) %>%
  slice_head(n = 10) %>%
  pull(symbol)

target_symbols <- c(top_up_ids, top_down_ids)

repel_deg_data <- topT %>%
  filter(status != "Not significant", symbol != "PHB2") %>%
  mutate(plot_label = ifelse(symbol %in% target_symbols, symbol, ""))

tfoi <- topT %>%
  filter(symbol == "PHB2") %>%
  mutate(plot_label = "PHB2")

volcano_colors <- c(
  "Downregulated"   = "#377EB8",
  "Not significant" = "#BDBDBD",
  "Upregulated"     = "#D95F02"
)

phi <- (1 + sqrt(5)) / 2

# Build Volcano Plot
p_volcano <- ggplot(topT, aes(x = log2FoldChange, y = neg_log10_padj)) +
  
  # Threshold reference lines
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#888888", linewidth = 0.45) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#888888", linewidth = 0.45) +
  
  # Non-significant background genes
  geom_point(
    data = filter(topT, status == "Not significant"),
    aes(color = status, fill = status),
    shape = 21, size = 1.8, stroke = 0.3, alpha = 0.45
  ) +
  
  # Significant DEGs (solid border + semi-transparent fill)
  geom_point(
    data = filter(topT, status != "Not significant", symbol != "PHB2"),
    aes(color = status, fill = status),
    shape = 21, size = 2.3, stroke = 0.7
  ) +
  
  # Target Feature of Interest (PHB2)
  geom_point(
    data = tfoi,
    color = "#111111", fill = "#FFD700",
    shape = 21, size = 3.0, stroke = 1.0
  ) +
  
  # Clean haloed DEG labels (split left/right so left labels never cross into the center)
  geom_text_repel(
    data = filter(repel_deg_data, log2FoldChange < 0),
    aes(label = plot_label),
    xlim = c(NA, -1.05),       # Keeps all downregulated labels strictly to the left of x = -1
    color = "#111111", bg.color = "white", bg.r = 0.15, size = 3.0,
    box.padding = 0.5, point.padding = 0.35, force = 3,
    min.segment.length = 0, segment.color = "#666666", segment.size = 0.35,
    max.overlaps = Inf, seed = 42
  ) +
  geom_text_repel(
    data = filter(repel_deg_data, log2FoldChange > 0),
    aes(label = plot_label),
    color = "#111111", bg.color = "white", bg.r = 0.15, size = 3.0,
    box.padding = 0.5, point.padding = 0.35, force = 3,
    min.segment.length = 0, segment.color = "#666666", segment.size = 0.35,
    max.overlaps = Inf, seed = 42
  ) +
  
  # PHB2 label placed directly to the left in the now-guaranteed empty center
  geom_segment(
    data = tfoi,
    aes(x = log2FoldChange, y = neg_log10_padj, xend = log2FoldChange - 0.52, yend = neg_log10_padj + 22),
    color = "#111111", linewidth = 0.45
  ) +
  geom_label(
    data = tfoi,
    aes(x = log2FoldChange - 0.52, y = neg_log10_padj + 22, label = plot_label),
    color = "#111111", fill = "#FFF8DC", fontface = "bold",
    size = 3.1, label.size = 0.4, label.padding = unit(0.18, "lines")
  ) +
  
  scale_color_manual(name = NULL, values = volcano_colors) +
  scale_fill_manual(name = NULL, values = alpha(volcano_colors, 0.35)) +
  
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  coord_cartesian(clip = "off") +
  
  # Objective, cautious title without overclaiming on PHB2
  labs(
    title = "Drug treatment induces widespread transcriptional changes at Day 4",
    subtitle = "Differential gene expression at Day 4 vs. 0h (|log2FC| > 1, adjusted p < 0.05; top 10 DEGs and PHB2 highlighted)",
    x = expression(bold(Log[2]~"fold change (D4 / 0h)")),
    y = expression(bold(-Log[10]~"adjusted p-value"))
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 1 / phi,
    plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
    plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 8), color = "#555555"),
    axis.title = element_text(size = 11, face = "bold", color = "#222222"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 9.5, color = "#333333"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.4),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 9.5, face = "bold"),
    legend.margin = margin(b = 4),
    plot.margin = margin(16, 20, 16, 16)
  )

print(p_volcano)

# Export as sharp SVG matching Figure 1 dimensions
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure2_Volcano_0h_vs_D4.svg", width = 11.4, height = 11.4 / phi)
print(p_volcano)
dev.off()


##############################################################################
### to do this for all time points ###:
# Define the timepoints to compare against 0h
timepoints <- c("6h", "D1", "D2", "D3", "D4", "D7", "D8")

# Loop through all timepoints and combine results into one dataframe
all_res <- do.call(rbind, lapply(timepoints, function(tp) {
  res <- results(dds, contrast = c("condition", "0h", tp))
  df <- na.omit(as.data.frame(res))
  df$gene <- rownames(df)
  df$comparison <- paste0("0h vs ", tp)
  return(df)
}))

all_res$comparison <- factor(all_res$comparison, levels = paste0("0h vs ", timepoints))

# Convert ALL ENSG IDs to official gene symbols
clean_ensg <- sub("\\..*", "", all_res$gene)
symbol_map <- mapIds(org.Hs.eg.db, keys = unique(clean_ensg), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
all_res$symbol <- symbol_map[clean_ensg]
all_res$symbol <- ifelse(is.na(all_res$symbol), all_res$gene, all_res$symbol)

# Classify significance per gene
all_res$status <- "Not significant"
all_res$status[all_res$padj < 0.05 & all_res$log2FoldChange > 1]  <- "Upregulated"
all_res$status[all_res$padj < 0.05 & all_res$log2FoldChange < -1] <- "Downregulated"

# Select top 15 upregulated and top 15 downregulated genes PER comparison (cleaner for multi-panel plots)
top_genes <- do.call(rbind, lapply(split(all_res, all_res$comparison), function(df) {
  up <- head(subset(df, status == "Upregulated")[order(subset(df, status == "Upregulated")$padj), ], 15)
  down <- head(subset(df, status == "Downregulated")[order(subset(df, status == "Downregulated")$padj), ], 15)
  return(rbind(up, down))
}))

# Combine top_genes and PHB2 into ONE dataframe so ggrepel prevents overlap between ALL labels
tfoi <- subset(all_res, symbol == "PHB2")
top_genes <- subset(top_genes, symbol != "PHB2")

top_genes$is_tfoi <- FALSE
tfoi$is_tfoi <- TRUE
all_labels <- rbind(top_genes, tfoi)


# Create the multi-panel volcano plot
ggplot(all_res, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
  geom_point(alpha = 0.5, size = 1.0) +
  geom_point(data = tfoi, color = "black", fill = "#FFD700", shape = 21, size = 2.4, stroke = 0.8) +
  geom_text_repel(
    data = top_genes,
    aes(label = symbol),
    color = "black",
    size = 2.1,
    ylim = c(25, NA),      
    box.padding = 0.25,
    point.padding = 0.15,
    min.segment.length = 0,
    segment.color = "grey40",
    segment.size = 0.25,
    max.overlaps = Inf
  ) +
  geom_label_repel(
    data = tfoi,
    aes(label = symbol),
    color = "black",
    fill = "#FFF8DC",
    fontface = "bold",
    size = 2.1,
    label.padding = unit(0.12, "lines"),
    ylim = c(8, 24),       
    box.padding = 0.2,
    point.padding = 0.15,
    min.segment.length = 0,
    segment.color = "black",
    segment.size = 0.35
  ) +
  facet_wrap(~ comparison, nrow = 2) +
  scale_color_manual(name = NULL, values = c("Not significant" = "grey75", "Upregulated" = "#D95F02", "Downregulated" = "#377EB8")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  xlab(expression(Log~fold~change)) +
  ylab(expression(-Log~padj)) +
  ggtitle("Volcano plots: 0h vs all timepoints") +
  theme_bw() +
  theme(legend.position = "bottom")



##############################################################################
##### Creation of heatmaps with pheatmap #####
# Extract variance-stabilized normalized counts from your DESeq2 object
vsd_mat <- assay(vst(dds, blind = TRUE))

# Reuse your existing symbol_map from the volcano plot step to name the rows
symbols <- symbol_map[sub("\\..*", "", rownames(vsd_mat))]
rownames(vsd_mat) <- ifelse(is.na(symbols), rownames(vsd_mat), symbols)

# Collect the top 30 DEGs (lowest padj) from EACH comparison against 0h
timepoints <- c("6h", "D1", "D2", "D3", "D4", "D7", "D8")

top_per_tp <- unlist(lapply(timepoints, function(tp) {
  res_tp <- na.omit(as.data.frame(results(dds, contrast = c("condition", "0h", tp))))
  res_tp$symbol <- symbol_map[sub("\\..*", "", rownames(res_tp))]
  res_tp$symbol <- ifelse(is.na(res_tp$symbol), rownames(res_tp), res_tp$symbol)
  head(res_tp[order(res_tp$padj), "symbol"], 30)
}))

# Combine all unique top DEGs across all timepoints and include PHB2
selected_genes <- unique(c(top_per_tp, "PHB2"))

# Match against your matrix
present <- intersect(selected_genes, rownames(vsd_mat))

# Compute row z-scores so each gene is shown relative to its own average
heat_mat <- vsd_mat[present, , drop = FALSE]
heat_z <- t(scale(t(heat_mat)))
heat_z <- heat_z[complete.cases(heat_z), , drop = FALSE]

# Sort columns chronologically from 0h to D8 (including R1, R2, R3 order)
time_order <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
sample_time <- factor(sub("_.*", "", colnames(heat_z)), levels = time_order)
col_order <- order(sample_time, colnames(heat_z))

heat_z <- heat_z[, col_order]

# Highlight PHB2 clearly among dense row labels
custom_row_labels <- ifelse(
  rownames(heat_z) == "PHB2",
  expression(bold("\u25C0 PHB2")),
  rownames(heat_z)
)

# Prepare Timepoint annotation matching Figure 1 (PCA) Dark2 palette
time_levels <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
ann_col <- data.frame(
  Timepoint = factor(sample_time[col_order], levels = time_levels),
  row.names = colnames(heat_z)
)

dark2_colors <- setNames(brewer.pal(8, "Dark2"), time_levels)
ann_colors <- list(Timepoint = dark2_colors)

col_gaps <- cumsum(table(ann_col$Timepoint))
col_gaps <- col_gaps[-length(col_gaps)]

heat_palette <- colorRampPalette(c("#377EB8", "#F7F7F7", "#D95F02"))(100)

# Build Heatmap silently (without main title so we can add a true title + subtitle)
p_heat <- pheatmap(
  heat_z,
  color = heat_palette,
  breaks = seq(-2, 2, length.out = 101),
  border_color = NA,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  cutree_rows = 4,
  gaps_col = col_gaps,
  treeheight_row = 35,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  annotation_names_col = FALSE,
  show_colnames = TRUE,
  angle_col = 45,
  fontsize_col = 8.5,
  labels_row = custom_row_labels,
  fontsize_row = 6.8,
  legend_breaks = c(-2, -1, 0, 1, 2),
  legend_labels = c("-2 (Low)", "-1", "0 (Mean)", "1", "2 (High)"),
  silent = TRUE
)

# Create consistent Title (Message) + Subtitle matching Figures 1 & 2
title_grob <- textGrob(
  "Drug treatment triggers four distinct co-expression waves across timepoints",
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 13.5, fontface = "bold", col = "#111111")
)

subtitle_grob <- textGrob(
  paste0("Row-scaled expression (Z-score) of union top 30 DEGs across all timepoints and PHB2 (n = ", nrow(heat_z), ")"),
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 10, col = "#555555")
)

header_grob <- arrangeGrob(
  title_grob,
  subtitle_grob,
  ncol = 1,
  heights = unit.c(unit(1.4, "lines"), unit(1.2, "lines"))
)

final_heat <- arrangeGrob(
  header_grob,
  p_heat$gtable,
  ncol = 1,
  heights = unit.c(unit(3.2, "lines"), unit(1, "null"))
)

# Draw on screen
grid.newpage()
grid.draw(final_heat)

# Export as sharp SVG matching Figure 1 & 2 Golden Ratio dimensions
phi <- (1 + sqrt(5)) / 2
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure3_Heatmap_DEGs_PHB2.svg", width = 11.4, height = 11.4 / phi)
grid.newpage()
grid.draw(final_heat)
dev.off()

##############################################################################
### pheatmap for genes of interest ###
# Prepare normalized matrix (reusing symbol_map)
vsd_mat <- assay(vst(dds, blind = FALSE))
symbols <- symbol_map[sub("\\..*", "", rownames(vsd_mat))]
rownames(vsd_mat) <- ifelse(is.na(symbols), rownames(vsd_mat), symbols)

# Define the 3 gene sets (all including PHB2)
gene_sets <- list(
  "1_Nucleus_and_Chromatin_ChIPseq" = c(
    "PHB2", "PHB", "TFCP2", "MBD2", "RNF2", "MYC", "MYOD1", "MEF2A", "MEF2C", "MEF2D", 
    "HDAC1", "DNMT3A", "ESR1", "ESR2", "AR", "KPNA1", "KPNA2", "KPNA3", "KPNA4", 
    "ARFGEF3", "PGRMC1", "HES1", "TP53", "CDKN1A", "SMAD4", "STAT3", "TARDBP", "HNRNPA1"
  ),
  "2_Mitochondria_and_Mitophagy" = c(
    "PHB2", "PHB", "OPA1", "NDUFS1", "DNAJC19", "TAFAZZIN", "HAX1", "P4HB", "PINK1", "PRKN", 
    "OPTN", "CALCOCO2", "AURKA", "GOLPH3", "ULK1", "ZFYVE1", "WIPI1", "PARL", "PGAM5",
    "MAP1LC3A", "MAP1LC3B", "OMA1", "CYCS", "CASP9", "BAX", "BAK1", "STOML2", "LIX1", 
    "PARP1", "AIFM1", "PMAIP1", "BCL2L11", "BBC3", "BCL2", "RCHY1", "TYMS"
  ),
  "3_Signaling_and_Proteomics" = c(
    "PHB2", "AKT1", "HRAS", "KRAS", "NRAS", "RAF1", "BRAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3",
    "EGFR", "IGF1R", "ERBB2", "MTOR", "RAD21", "PLK1", "PAK4", "YWHAH", "CDC42", "RSU1",
    "MITF", "RHOA", "DIAPH1", "TNFRSF1A", "CD14", "TLR4", "RACK1", "ITGB1", "PTK2", 
    "WEE1", "CCNB1", "CDC25C", "EIF4E", "ATP7A", "CCND1", "VEGFA", "TGFB1", "CCN2", 
    "IL11", "GALNT14", "IGFBP6", "SLAMF1", "SLAMF7", "ABL1", "PKM", "KEAP1", "NFE2L2", 
    "TNFAIP8L1", "TMBIM6"
  )
)

# Helper function to plot each thematic heatmap
plot_theme_heatmap <- function(genes, plot_title) {
  present <- intersect(unique(genes), rownames(vsd_mat))
  heat_z <- t(scale(t(vsd_mat[present, , drop = FALSE])))
  heat_z <- heat_z[complete.cases(heat_z), , drop = FALSE]
  
  # Chronological column order
  time_order <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
  sample_time <- factor(sub("_.*", "", colnames(heat_z)), levels = time_order)
  col_order <- order(sample_time, colnames(heat_z))
  heat_z <- heat_z[, col_order]
  
  ann_col <- data.frame(Timepoint = sample_time[col_order], row.names = colnames(heat_z))
  ann_colors <- list(Timepoint = c(
    "0h" = "#FCC6BB", "6h" = "#FAA18F", "D1" = "#F87C63", "D2" = "#F54927",
    "D3" = "#F4320B", "D4" = "#C82909", "D7" = "#9C2007", "D8" = "#701705"
  ))
  
  custom_row_labels <- ifelse(rownames(heat_z) == "PHB2", expression(bold("PHB2")), rownames(heat_z))
  
  pheatmap(
    heat_z,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    breaks = seq(-2, 2, length.out = 101),
    border_color = NA,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_colnames = TRUE,
    labels_row = custom_row_labels,
    fontsize_row = 8.5,
    legend_breaks = c(-2, -1, 0, 1, 2),
    legend_labels = c("-2 (Low)", "-1", "0 (Mean)", "1", "2 (High)"),
    main = paste0(plot_title, " (n = ", nrow(heat_z), ")")
  )
}

# Run each plot one by one (click the blue arrows in RStudio Plots pane to switch between them)
plot_theme_heatmap(gene_sets[[1]], "Nucleus & Chromatin Regulators (ChIP-seq candidates)")
plot_theme_heatmap(gene_sets[[2]], "Mitochondria, Mitophagy & Apoptosis")
plot_theme_heatmap(gene_sets[[3]], "Signaling, Cell Cycle & Disease Regulators")


