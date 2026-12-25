##############################################################################
### Read in necessary data and general libraries ###
# load necessary libraries
library(tidyverse)
library(data.table)
library(ggplot2)
library(ggrepel)

# load in necessary bulk-RNAseq and proteome data
rna <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")
protein_raw <- fread("C:/RU Medical Epigenomics/Omics_in_Practice/Prot_Results.txt")

# Retrieve protein expression levels of PHB2 using grepl
phb2_data <- protein_raw |>
  filter(grepl("PHB2", Genes)) 

# Look at alle columns in this row
glimpse(phb2_data)

# Remove first 2 rows of protein table
protein <- protein_raw[3:nrow(protein_raw),]

# Save protein data file
saveRDS(protein, "C:/RU Medical Epigenomics/Omics_in_Practice/processed_protseq_data.R")

##############################################################################
## Create PCA plot ###

# Extract and clean the 6 intensity columns
pca_matrix <- protein |>
  dplyr::select(starts_with("int_DMSO")) |>
  mutate(across(everything(), ~ as.numeric(gsub(",", ".", .)))) |>
  drop_na() |>
  filter(apply(across(everything()), 1, var) > 0)

# Run Principal Component Analysis
pca_res <- prcomp(t(pca_matrix), center = TRUE, scale. = TRUE)
var_explained <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

# Prepare dataframe with clean timepoint labels matching Figure 1 (0h & D4)
pca_df <- as.data.frame(pca_res$x) |>
  rownames_to_column(var = "Sample") |>
  mutate(
    Timepoint = factor(
      ifelse(grepl("drug", Sample), "D4", "0h"),
      levels = c("0h", "D4")
    ),
    repel_label = ""
  )

# Calculate group centroids for direct group labeling (matching Figure 1)
centroids <- pca_df |>
  group_by(Timepoint) |>
  summarise(PC1 = mean(PC1, na.rm = TRUE), PC2 = mean(PC2, na.rm = TRUE), .groups = "drop") |>
  mutate(repel_label = as.character(Timepoint))

repel_data <- bind_rows(
  pca_df |> dplyr::select(Timepoint, PC1, PC2, repel_label),
  centroids
)

# Consistent colorblind-safe palette (ColorBrewer Dark2: Green = 0h, Orange = D4)
cond_colors <- c("0h" = "#1B9E77", "D4" = "#D95F02")
phi <- (1 + sqrt(5)) / 2

# Build Proteomics PCA Plot matching Figure 1
p_prot_pca <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  
  # Low-salience origin reference lines
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.4) +
  
  # Sample points: solid border + semi-transparent fill (matching Figure 1)
  geom_point(
    aes(colour = Timepoint, fill = Timepoint),
    shape = 21, size = 3.8, stroke = 1.1, show.legend = FALSE
  ) +
  
  # Clean group centroid labels matching Figure 1
  geom_label_repel(
    data = repel_data,
    aes(x = PC1, y = PC2, label = repel_label, colour = Timepoint),
    fill = alpha("white", 0.85),
    label.size = 0,
    label.padding = unit(0.15, "lines"),
    fontface = "bold",
    size = 3.8,
    box.padding = 0.7,
    point.padding = 0.5,
    min.segment.length = 0.4,
    segment.color = "#888888",
    segment.size = 0.35,
    max.overlaps = Inf,
    seed = 42,
    show.legend = FALSE
  ) +
  
  scale_colour_manual(values = cond_colors) +
  scale_fill_manual(values = alpha(cond_colors, 0.35)) +
  
  # Generous negative space around outer replicate points
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  
  # Declarative title & clear subtitle
  labs(
    title = "Proteomic profiles at Day 4 (Drug) clearly separate from baseline 0 hour (DMSO) along PC1",
    subtitle = paste0("PCA of scaled protein intensities across 0h DMSO control and Day 4 drug-treated replicates (n = ", nrow(pca_matrix), " proteins)"),
    x = paste0("PC1 (", var_explained[1], "% variance)"),
    y = paste0("PC2 (", var_explained[2], "% variance)")
  ) +
  
  # Matching manuscript theme & Golden Ratio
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

print(p_prot_pca)

# Export as sharp SVG to your Figures directory
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure4_Proteomics_PCA.svg", width = 11.4, height = 11.4 / phi)
print(p_prot_pca)
dev.off()

##############################################################################
### Create volcano plot ###
# Prepare data with statistical cutoffs (FDR q-value < 0.05 & |log2FC| > 1)
volcano_data <- protein |>
  mutate(
    diff = -as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    neg_log_p = as.numeric(gsub(",", ".", `-Log Student's T-test p-value DMSO_Drug`)),
    q_val = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`)),
    
    # Extract primary gene symbol (fallback to Protein ID if missing)
    clean_gene = sub(";.*", "", Genes),
    clean_gene = ifelse(clean_gene == "" | is.na(clean_gene), sub(";.*", "", Protein), clean_gene),
    
    # Classify consistent with 0h (DMSO) vs. D4 (Drug) naming
    status = case_when(
      q_val < 0.05 & diff > 1  ~ "Higher in D4 (Drug)",
      q_val < 0.05 & diff < -1 ~ "Higher in 0h (DMSO)",
      TRUE                     ~ "Not significant"
    ),
    status = factor(status, levels = c("Higher in 0h (DMSO)", "Not significant", "Higher in D4 (Drug)")),
    
    
    is_phb2 = grepl("\\bPHB2\\b", Genes)
  ) |>
  filter(!is.na(diff) & !is.na(neg_log_p))

# Select top 10 most significant proteins per group (excluding PHB2)
top_hits <- volcano_data |>
  filter(status != "Not significant", !is_phb2) |>
  group_by(status) |>
  arrange(desc(neg_log_p), desc(abs(diff))) |>
  slice_head(n = 10) |>
  ungroup()

phb2_data <- volcano_data |> filter(is_phb2)

# Exact -Log10(p) threshold where FDR q-value crosses 0.05
p_cutoff <- volcano_data |>
  filter(q_val < 0.05) |>
  summarise(min_p = min(neg_log_p, na.rm = TRUE)) |>
  pull(min_p)

# Colorblind-safe palette aligned with Figure 4 (Orange = D4/Drug, Green = 0h/DMSO)
prot_volcano_colors <- c(
  "Higher in D4 (Drug)" = "#D95F02",
  "Not significant"     = "#BDBDBD",
  "Higher in 0h (DMSO)" = "#1B9E77"
)

phi <- (1 + sqrt(5)) / 2

# Build Proteomics Volcano Plot matching Manuscript Style
p_prot_volcano <- ggplot(volcano_data, aes(x = diff, y = neg_log_p)) +
  
  # Statistical threshold reference lines (low salience)
  geom_hline(yintercept = p_cutoff, linetype = "dashed", colour = "#888888", linewidth = 0.45) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "#888888", linewidth = 0.45) +
  
  # Non-significant background proteins
  geom_point(
    data = filter(volcano_data, status == "Not significant", !is_phb2),
    aes(colour = status, fill = status),
    shape = 21, size = 1.8, stroke = 0.3, alpha = 0.45
  ) +
  
  # Significant proteins (solid border + semi-transparent fill for density effect)
  geom_point(
    data = filter(volcano_data, status != "Not significant", !is_phb2),
    aes(colour = status, fill = status),
    shape = 21, size = 2.3, stroke = 0.7
  ) +
  
  # Target Feature of Interest (PHB2) - matching Figure 2 exact size & style
  geom_point(
    data = phb2_data,
    colour = "#111111", fill = "#FFD700",
    shape = 21, size = 3.0, stroke = 1.0
  ) +
  
  # Clean vertically aligned labels outside the left/right point clouds
  geom_text_repel(
    data = filter(top_hits, diff < 0),
    aes(label = clean_gene),
    colour = "#0E5A43",        # Dark shade of 0h Green for high contrast
    bg.color = "white", bg.r = 0.12,
    size = 2.8, fontface = "bold.italic",
    xlim = c(-9.2, -3.5),
    hjust = 1,
    direction = "y",
    force = 4, box.padding = 0.3, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#1B9E77", segment.alpha = 0.75,
    max.overlaps = Inf, seed = 42
  ) +
  geom_text_repel(
    data = filter(top_hits, diff > 0),
    aes(label = clean_gene),
    colour = "#8C3B00",        # Dark shade of D4 Orange for high contrast
    bg.color = "white", bg.r = 0.12,
    size = 2.8, fontface = "bold.italic",
    xlim = c(3.5, 8.8),
    hjust = 0,
    direction = "y",
    force = 4, box.padding = 0.3, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#D95F02", segment.alpha = 0.75,
    max.overlaps = Inf, seed = 42
  ) +
  
  # PHB2 callout badge placed cleanly in the open central space above the baseline
  geom_segment(
    data = phb2_data,
    aes(x = diff, y = neg_log_p, xend = diff - 0.45, yend = neg_log_p + 0.75),
    colour = "#111111", linewidth = 0.45
  ) +
  geom_label(
    data = phb2_data,
    aes(x = diff - 0.45, y = neg_log_p + 0.75, label = "PHB2"),
    colour = "#111111", fill = "#FFF8DC", fontface = "bold",
    size = 3.1, label.size = 0.4, label.padding = unit(0.18, "lines")
  ) +
  
  scale_colour_manual(name = NULL, values = prot_volcano_colors) +
  scale_fill_manual(name = NULL, values = alpha(prot_volcano_colors, 0.35)) +
  
  scale_x_continuous(breaks = seq(-8, 8, by = 2), limits = c(-9.2, 8.8), expand = expansion(mult = 0.02)) +
  scale_y_continuous(breaks = seq(0, 8, by = 2), expand = expansion(mult = c(0.03, 0.10))) +
  coord_cartesian(clip = "off") +
  
  # Consistent declarative title & methodological subtitle
  labs(
    title = "Widespread differential protein abundance occurs between 0h (DMSO) and Day 4 (Drug)",
    subtitle = "Student's t-test comparing D4 Drug vs. 0h DMSO (dashed lines: |log2FC| > 1 and FDR q < 0.05; top 10 proteins per group and PHB2 highlighted)",
    x = expression(bold(Log[2]~"fold change (D4 Drug - 0h DMSO)")),
    y = expression(bold(-Log[10]~"p-value"))
  ) +
  
  # Matching manuscript theme & Golden Ratio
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

print(p_prot_volcano)

# Export as sharp SVG to your Figures directory
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure5_Proteomics_Volcano.svg", width = 11.4, height = 11.4 / phi)
print(p_prot_volcano)
dev.off()
##############################################################################
### Merge RNA and protein data ###
# Merge rna and protein data by gene names where in rna they are called symbol and in protein they are called Genes
merged <- inner_join(rna, protein, by = c("symbol" = "Genes"))


# Perform checks if the merge was succesfull
print(dim(rna)) # Print dimensions of the rna table

print(dim(protein)) # Print dimensions of the protein table

print(dim(merged)) # Print dimensiosn of the merged table

print(length(intersect(rna$symbol, protein$Genes))) # Print the amount of overlapping genes

print(subset(merged, symbol == "PHB2")) # Check if PHB2 is present in the data

# Save the merged dataset
write.csv(merged,"C:/RU Medical Epigenomics/Omics_in_Practice/merged_results.csv",row.names=FALSE)

##############################################################################
# Clean proteomics fold-change and classify concordance based on statistical significance (FDR < 0.05) + direction
merged <- merged |>
  mutate(
    log2FoldChange = -log2FoldChange,
    protein_fc     = -as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    prot_qval      = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`)),
    # Concordant = statistically significant in BOTH omics layers (FDR < 0.05) in the same direction
    concordance = case_when(
      padj < 0.05 & prot_qval < 0.05 & log2FoldChange > 0 & protein_fc > 0 ~ "Concordant Up (FDR < 0.05)",
      padj < 0.05 & prot_qval < 0.05 & log2FoldChange < 0 & protein_fc < 0 ~ "Concordant Down (FDR < 0.05)",
      TRUE ~ "Discordant / Non-significant"
    ),
    concordance = factor(
      concordance,
      levels = c("Concordant Down (FDR < 0.05)", "Discordant / Non-significant", "Concordant Up (FDR < 0.05)")
    )
  ) |>
  filter(!is.na(log2FoldChange) & !is.na(protein_fc))

# Perform Spearman rank correlation test (with aligned directions)
correlation_rna_prot_data <- cor.test(
  merged$log2FoldChange,
  merged$protein_fc,
  method = "spearman",
  exact = FALSE
)

capture.output(
  correlation_rna_prot_data,
  file = "C:/RU Medical Epigenomics/Omics_in_Practice/RNA_protein_correlation.txt"
)

rho_val <- round(correlation_rna_prot_data$estimate, 2)
p_text  <- ifelse(
  correlation_rna_prot_data$p.value < 2.2e-16,
  "p < 2.2e-16",
  paste0("p = ", signif(correlation_rna_prot_data$p.value, 2))
)

# Isolate PHB2 and top concordant hits for clean labeling
# (Checks 'symbol' or 'Genes' column depending on your merged dataframe structure)
gene_col <- if ("symbol" %in% colnames(merged)) merged$symbol else sub(";.*", "", merged$Genes)
merged$plot_symbol <- gene_col

phb2_corr <- merged |> filter(grepl("\\bPHB2\\b", plot_symbol))

top_concordant <- merged |>
  filter(concordance != "Discordant / Non-significant", !grepl("\\bPHB2\\b", plot_symbol), !is.na(plot_symbol)) |>
  mutate(combined_mag = abs(log2FoldChange) + abs(protein_fc)) |>
  group_by(concordance) |>
  arrange(desc(combined_mag)) |>
  slice_head(n = 6) |>
  ungroup()

corr_colors <- c(
  "Concordant Down (FDR < 0.05)"    = "#377EB8",
  "Discordant / Non-significant" = "#BDBDBD",
  "Concordant Up (FDR < 0.05)"      = "#D95F02"
)

phi <- (1 + sqrt(5)) / 2

# Build Multi-Omics Correlation Scatterplot
p_corr <- ggplot(merged, aes(x = log2FoldChange, y = protein_fc)) +
  
  # Background points (dense border + semi-transparent fill creates natural density heatmap)
  geom_point(
    data = filter(merged, concordance == "Discordant / Non-significant"),
    aes(colour = concordance, fill = concordance),
    shape = 21, size = 1.8, stroke = 0.3, alpha = 0.35
  ) +
  
  # Concordant multi-omics hits (high salience)
  geom_point(
    data = filter(merged, concordance != "Discordant / Non-significant"),
    aes(colour = concordance, fill = concordance),
    shape = 21, size = 2.4, stroke = 0.75
  ) +
  
  # Linear trend line with subtle confidence band
  geom_smooth(
    method = "lm", se = TRUE,
    colour = "#111111", fill = "#111111", alpha = 0.12, linewidth = 0.7
  ) +
  
  # PHB2 highlight (matching Figures 2 & 5)
  geom_point(
    data = phb2_corr,
    colour = "#111111", fill = "#FFD700",
    shape = 21, size = 3.0, stroke = 1.0
  ) +
  
  # Clean labels for top concordant genes/proteins
  geom_text_repel(
    data = top_concordant,
    aes(label = plot_symbol),
    colour = "#111111", bg.color = "white", bg.r = 0.15,
    size = 2.9, fontface = "bold.italic",
    box.padding = 0.45, point.padding = 0.3,
    min.segment.length = 0, segment.colour = "#666666", segment.size = 0.3,
    max.overlaps = Inf, seed = 42
  ) +
  
  # PHB2 callout badge
  geom_label_repel(
    data = phb2_corr,
    aes(label = "PHB2"),
    colour = "#111111", fill = "#FFF8DC", fontface = "bold",
    size = 3.1, label.size = 0.4, label.padding = unit(0.18, "lines"),
    box.padding = 0.6, point.padding = 0.4,
    min.segment.length = 0, segment.colour = "#111111", segment.size = 0.45,
    seed = 42
  ) +
  
  scale_colour_manual(name = NULL, values = corr_colors) +
  scale_fill_manual(name = NULL, values = alpha(corr_colors, 0.35)) +
  
  scale_x_continuous(expand = expansion(mult = 0.06)) +
  scale_y_continuous(expand = expansion(mult = 0.06)) +
  
  # Cautious declarative title + Spearman stats in subtitle
  labs(
    title = "Transcriptomic and proteomic fold changes show a positive correlation at Day 4",
    subtitle = paste0(
      "Comparison of mRNA and protein log2 fold changes (D4 Drug vs. 0h DMSO; Spearman \u03C1 = ",
      rho_val, ", ", p_text, ", n = ", nrow(merged), " matched features)"
    ),
    x = expression(bold("mRNA " * Log[2] * " fold change (D4 / 0h)")),
    y = expression(bold("Protein " * Log[2] * " fold change (D4 / 0h)"))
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

print(p_corr)

# Export as sharp SVG to your Figures directory
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure6_RNA_Protein_Correlation.svg", width = 11.4, height = 11.4 / phi)
print(p_corr)
dev.off()

###############################################################################
### Create heatmap ###
# Clean proteomics table and extract numeric intensities & statistics
prot_clean <- protein |>
  mutate(
    diff      = as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    neg_log_p = as.numeric(gsub(",", ".", `-Log Student's T-test p-value DMSO_Drug`)),
    q_val     = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`)),
    
    # Primary gene symbol (fallback to Protein ID if missing)
    clean_gene = sub(";.*", "", Genes),
    clean_gene = ifelse(clean_gene == "" | is.na(clean_gene), sub(";.*", "", Protein), clean_gene),
    is_phb2    = grepl("\\bPHB2\\b", Genes)
  ) |>
  mutate(across(starts_with("int_DMSO"), ~ as.numeric(gsub(",", ".", .)))) |>
  filter(!is.na(diff), !is.na(q_val)) |>
  drop_na(starts_with("int_DMSO"))

# Select top 30 upregulated (D4 > 0h) + top 30 downregulated (D4 < 0h) + PHB2
top_prot_up <- prot_clean |>
  filter(q_val < 0.05, diff > 1, !is_phb2) |>
  arrange(desc(neg_log_p), desc(abs(diff))) |>
  slice_head(n = 30)

top_prot_down <- prot_clean |>
  filter(q_val < 0.05, diff < -1, !is_phb2) |>
  arrange(desc(neg_log_p), desc(abs(diff))) |>
  slice_head(n = 30)

phb2_row <- prot_clean |>
  filter(is_phb2) |>
  slice_head(n = 1)

selected_prot <- bind_rows(top_prot_up, top_prot_down, phb2_row) |>
  distinct(clean_gene, .keep_all = TRUE)

# Build Z-score matrix with clean column ordering (0h first, then D4)
dmso_cols <- grep("^int_DMSO_[0-9]+$", colnames(selected_prot), value = TRUE)
drug_cols <- grep("^int_DMSO_drug_", colnames(selected_prot), value = TRUE)
ordered_cols <- c(sort(dmso_cols), sort(drug_cols))

selected_prot <- as.data.frame(selected_prot)
prot_mat <- as.matrix(selected_prot[, ordered_cols])
rownames(prot_mat) <- selected_prot$clean_gene

# Clean column names to match 0h / D4 convention across all figures
colnames(prot_mat) <- gsub("int_DMSO_drug_", "D4_", colnames(prot_mat))
colnames(prot_mat) <- gsub("int_DMSO_", "0h_", colnames(prot_mat))

# Row-wise Z-score scaling
prot_z <- t(scale(t(prot_mat)))

# Highlight PHB2 clearly among row labels (Salience)
custom_row_labels <- ifelse(
  rownames(prot_z) == "PHB2",
  expression(bold("\u25C0 PHB2")),
  rownames(prot_z)
)

# Column annotation matching Figures 1, 3, 4 & 5
ann_col <- data.frame(
  Timepoint = factor(ifelse(grepl("^D4", colnames(prot_z)), "D4", "0h"), levels = c("0h", "D4")),
  row.names = colnames(prot_z)
)

ann_colors <- list(
  Timepoint = c("0h" = "#1B9E77", "D4" = "#D95F02")
)

heat_palette <- colorRampPalette(c("#377EB8", "#F7F7F7", "#D95F02"))(100)

# Build Heatmap silently
p_prot_heat <- pheatmap(
  prot_z,
  color = heat_palette,
  breaks = seq(-2, 2, length.out = 101),
  border_color = NA,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  cutree_rows = 2,                    # Separates 0h-enriched vs. D4-enriched protein modules
  gaps_col = length(dmso_cols),       # Visual separation between 0h and D4 replicates
  treeheight_row = 35,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  annotation_names_col = FALSE,
  show_colnames = TRUE,
  angle_col = 45,
  fontsize_col = 9,
  labels_row = custom_row_labels,
  fontsize_row = 7.2,
  legend_breaks = c(-2, -1, 0, 1, 2),
  legend_labels = c("-2 (Low)", "-1", "0 (Mean)", "1", "2 (High)"),
  silent = TRUE
)

# Add consistent Title (Message) + Subtitle matching Figure 3
title_grob <- textGrob(
  "Hierarchical clustering separates top differentially abundant proteins between 0h and Day 4",
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 13.5, fontface = "bold", col = "#111111")
)

subtitle_grob <- textGrob(
  paste0("Row-scaled protein intensities (Z-score) of top 30 upregulated and downregulated proteins (FDR < 0.05, |log2FC| > 1) and PHB2 (n = ", nrow(prot_z), ")"),
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 10, col = "#555555")
)

header_grob <- arrangeGrob(
  title_grob,
  subtitle_grob,
  ncol = 1,
  heights = unit.c(unit(1.4, "lines"), unit(1.2, "lines"))
)

final_prot_heat <- arrangeGrob(
  header_grob,
  p_prot_heat$gtable,
  ncol = 1,
  heights = unit.c(unit(3.2, "lines"), unit(1, "null"))
)

# Draw on screen
grid.newpage()
grid.draw(final_prot_heat)

# Export as sharp SVG to your Figures directory
phi <- (1 + sqrt(5)) / 2
svg("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure7_Proteomics_Heatmap.svg", width = 11.4, height = 11.4 / phi)
grid.newpage()
grid.draw(final_prot_heat)
dev.off()








