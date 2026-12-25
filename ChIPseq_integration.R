##############################################################################
### Load in necessary libraries and datasets ###
# load necessary libraries
library(tidyverse)
library(data.table)
library(ggplot2)
library(ggrepel)
library(eulerr)
library(patchwork)
library(stringr)
library(grid)
library(gridExtra)
library(svglite)

# load in ChIP-seq data
ChIP <- fread(
  "C:/RU Medical Epigenomics/Omics_in_Practice/PHB2_gene_scores.tsv"
)
colnames(ChIP) <- c("Gene", "PHB2_score")

# load in RNA-seq data
rna <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")

# load in prot-seq data
protein <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/processed_protseq_data.R")


##############################################################################
### Create data sets where genes from the PHB2 Chip-seq experiment overlap in the RNA-seq, Prot-seq and all three data sets ###

# Create clean gene keys preventing subsequent errors
chip_clean <- ChIP |> # First clean the chipseq gene names
  mutate(clean_gene = str_trim(Gene)) |>
  filter(!is.na(clean_gene), clean_gene != "") |>
  distinct(clean_gene, .keep_all = TRUE)

rna_clean <- rna |> # Second clean the rnaseq gene names
  mutate(clean_gene = str_trim(symbol)) |>
  filter(!is.na(clean_gene), clean_gene != "")

protein_clean <- protein |> # Third clean the protseq gene names
  mutate(clean_gene = str_trim(sub(";.*", "", Genes))) |>
  filter(!is.na(clean_gene), clean_gene != "")

# Create Table 1: ChIP-seq genes overlapping with the RNA dataset 
rna_in_chip <- rna_clean |>
  semi_join(chip_clean, by = "clean_gene") |>
  select(-clean_gene)

# Create Table 2: ChIP-seq genes overlapping with the Protein dataset
protein_in_chip <- protein_clean |>
  semi_join(chip_clean, by = "clean_gene") |>
  select(-clean_gene)

# Create Table 3: ChIP-seq genes overlapping with both RNA and Protein datasets
overlap_all_three <- chip_clean |>
  inner_join(rna_clean, by = "clean_gene") |>
  inner_join(protein_clean, by = "clean_gene", suffix = c("_rna", "_protein"))

# Check row counts for all three new tables
cat("Overlap ChIP + RNA:", nrow(rna_in_chip), "\n")
cat("Overlap ChIP + Protein:", nrow(protein_in_chip), "\n")
cat("Overlap ChIP + RNA + Protein:", nrow(overlap_all_three), "\n")


##############################################################################
### Creation of Venn and Euler diagrams ###
# Extract unique, clean gene sets from all three platforms
set_chip <- ChIP |>
  mutate(clean_gene = str_trim(Gene)) |>
  filter(!is.na(clean_gene), clean_gene != "") |>
  pull(clean_gene) |>
  unique()

set_rna <- rna |>
  mutate(clean_gene = str_trim(symbol)) |>
  filter(!is.na(clean_gene), clean_gene != "") |>
  pull(clean_gene) |>
  unique()

set_protein <- protein |>
  mutate(clean_gene = str_trim(sub(";.*", "", Genes))) |>
  filter(!is.na(clean_gene), clean_gene != "") |>
  pull(clean_gene) |>
  unique()

all_detected_genes <- unique(c(set_chip, set_rna, set_protein))

# Compute area-proportional Euler fit
gene_lists <- list(
  "Bulk RNA-seq"  = set_rna,
  "Proteomics"    = set_protein,
  "PHB2 ChIP-seq" = set_chip
)

euler_fit <- euler(gene_lists, shape = "circle")

# Consistent colorblind-safe palette (ColorBrewer Dark2)
euler_cols   <- c("#1B9E77", "#7570B3", "#D95F02")
label_shades <- c("#0E5A43", "#4A467A", "#8C3B00")

# Create legend labels including total gene counts per platform
legend_labels <- c(
  paste0("Bulk RNA-seq (n = ", format(length(set_rna), big.mark = ","), ")"),
  paste0("Proteomics (n = ", format(length(set_protein), big.mark = ","), ")"),
  paste0("PHB2 ChIP-seq (n = ", format(length(set_chip), big.mark = ","), ")")
)

# Build Euler plot with labels included
p_euler <- plot(
  euler_fit,
  fills = list(fill = euler_cols, alpha = 0.25),
  edges = list(col = euler_cols, lwd = 2.0),
  labels = list(font = 2, cex = 0.9, col = label_shades),
  quantities = list(type = c("counts", "percent"), cex = 0.8, col = "#111111"),
  legend = list(
    labels = legend_labels,
    side = "right",
    cex = 0.95
  )
)

# Shift the top "PHB2 ChIP-seq" label and its leader line to the right and slightly down
diag_children <- p_euler$children$canvas.grob$children$diagram.grob.1$children

lbl_idx <- grep("tag.label.3", names(diag_children))
if (length(lbl_idx) == 1) {
  diag_children[[lbl_idx]]$x <- diag_children[[lbl_idx]]$x + unit(0.22, "npc")
  diag_children[[lbl_idx]]$y <- diag_children[[lbl_idx]]$y - unit(0.06, "npc")
}

qty_idx <- grep("tag.quantity.3", names(diag_children))
if (length(qty_idx) == 1) {
  diag_children[[qty_idx]]$x <- diag_children[[qty_idx]]$x + unit(0.22, "npc")
  diag_children[[qty_idx]]$y <- diag_children[[qty_idx]]$y - unit(0.06, "npc")
}

seg_idx <- grep("tag.line.3", names(diag_children))
if (length(seg_idx) == 1) {
  diag_children[[seg_idx]]$x1 <- diag_children[[seg_idx]]$x1 + unit(0.22, "npc")
  diag_children[[seg_idx]]$y1 <- diag_children[[seg_idx]]$y1 - unit(0.06, "npc")
}

p_euler$children$canvas.grob$children$diagram.grob.1$children <- diag_children

# Add consistent Manuscript Header (Title + Subtitle)
title_grob <- textGrob(
  "Core multi-omics overlap identifies 1,480 genes shared across transcriptomics, proteomics, and PHB2 binding",
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 12.5, fontface = "bold", col = "#111111")
)

subtitle_grob <- textGrob(
  paste0("Area-proportional Euler diagram of detected genes across platforms (n = ",
         format(length(all_detected_genes), big.mark = ","), " unique genes in total)"),
  x = unit(0.02, "npc"), just = "left",
  gp = gpar(fontsize = 9.5, col = "#555555")
)

header_grob <- arrangeGrob(
  title_grob,
  subtitle_grob,
  ncol = 1,
  heights = unit.c(unit(1.4, "lines"), unit(1.2, "lines"))
)

final_euler <- arrangeGrob(
  header_grob,
  p_euler,
  ncol = 1,
  heights = unit.c(unit(3.8, "lines"), unit(1, "null"))
)

# Draw on screen and export as sharp SVG
grid.newpage()
grid.draw(final_euler)

phi <- (1 + sqrt(5)) / 2
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure9_MultiOmics_Euler.svg", width = 13.5, height = 13.5 / phi)
grid.newpage()
grid.draw(final_euler)
dev.off()

###############################################################################
### Creation of Euler diagram for RNA up/down and PHB2 ###
# Filter significant UP and DOWN genes from RNA-seq (padj < 0.05)
set_rna_up <- rna_clean |>
  filter(!is.na(padj), padj < 0.05, log2FoldChange > 0) |>
  pull(clean_gene) |>
  unique()

set_rna_down <- rna_clean |>
  filter(!is.na(padj), padj < 0.05, log2FoldChange < 0) |>
  pull(clean_gene) |>
  unique()

# Check exact counts and overlaps
cat("RNA Significantly UP:", length(set_rna_up), "\n")
cat("RNA Significantly DOWN:", length(set_rna_down), "\n")
cat("Overlap PHB2 + RNA UP:", length(intersect(set_chip, set_rna_up)), "\n")
cat("Overlap PHB2 + RNA DOWN:", length(intersect(set_chip, set_rna_down)), "\n")

# Compute exact area-proportional Euler fit
de_gene_lists <- list(
  "RNA Sig. UP"   = set_rna_up,
  "RNA Sig. DOWN" = set_rna_down,
  "PHB2 ChIP-seq" = set_chip
)

euler_de_fit <- euler(de_gene_lists, shape = "ellipse")

# Check goodness-of-fit (stress should be < 0.05)
print(euler_de_fit$stress)

# Plot Euler diagram
euler_DErna <- plot(
  euler_de_fit,
  fills = list(
    fill = c("#D55E00", "#0072B2", "#E69F00"), 
    alpha = 0.25
  ),
  edges = list(
    col = c("#D55E00", "#0072B2", "#E69F00"),
    lwd = 2
  ),
  labels = list(
    font = 2,
    cex = 1.0,
    col = c("#7A3500", "#003D61", "#8C5E00")   # High-contrast darker shades
  ),
  quantities = list(
    type = c("counts", "percent"),
    cex = 0.85,
    col = "grey15"
  ),
  legend = list(
    side = "right",
    cex = 0.95
  ),
  main = list(
    label = "PHB2 Binding vs. Differentially Expressed RNA (padj < 0.05)",
    cex = 1.1,
    font = 2
  )
)

print(euler_DErna)
###############################################################################
### Creation of Euler diagram for Protein up/down and PHB2 ###
# Clean numeric values and filter significant UP and DOWN proteins (q < 0.05)
protein_de <- protein_clean |>
  mutate(
    protein_fc = -as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    protein_q  = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`))
  ) |>
  filter(!is.na(protein_q), !is.na(protein_fc))

set_protein_up <- protein_de |>
  filter(protein_q < 0.05, protein_fc > 0) |>
  pull(clean_gene) |>
  unique()

set_protein_down <- protein_de |>
  filter(protein_q < 0.05, protein_fc < 0) |>
  pull(clean_gene) |>
  unique()

# Check exact counts and overlaps
cat("Protein Significantly UP:", length(set_protein_up), "\n")
cat("Protein Significantly DOWN:", length(set_protein_down), "\n")
cat("Overlap PHB2 + Protein UP:", length(intersect(set_chip, set_protein_up)), "\n")
cat("Overlap PHB2 + Protein DOWN:", length(intersect(set_chip, set_protein_down)), "\n")

# Compute exact area-proportional Euler fit
prot_de_lists <- list(
  "Protein Sig. UP"   = set_protein_up,
  "Protein Sig. DOWN" = set_protein_down,
  "PHB2 ChIP-seq"     = set_chip
)

euler_prot_fit <- euler(prot_de_lists, shape = "ellipse")

# Check goodness-of-fit (stress should be < 0.05)
print(euler_prot_fit$stress)

# Plot Euler diagram
euler_DEprot <- plot(
  euler_prot_fit,
  fills = list(
    fill = c("#CC79A7", "#56B4E9", "#E69F00"), 
    alpha = 0.25
  ),
  edges = list(
    col = c("#CC79A7", "#56B4E9", "#E69F00"),
    lwd = 2
  ),
  labels = list(
    font = 2,
    cex = 1.0,
    col = c("#7A1C4B", "#004B75", "#8C5E00")   
  ),
  quantities = list(
    type = c("counts", "percent"),
    cex = 0.85,
    col = "grey15"
  ),
  legend = list(
    side = "right",
    cex = 0.95
  ),
  main = list(
    label = "PHB2 Binding vs. Differentially Expressed Proteins (q < 0.05)",
    cex = 1.1,
    font = 2
  )
)

print(euler_DEprot)
# Look for genes that are present in UP and DOWN
both_up_and_down <- intersect(set_protein_up, set_protein_down)
print(both_up_and_down)

# Look at the original row names for the protein labels for these genes to see the reason behind them being present in both UP and DOWN
protein_de |>
  filter(clean_gene %in% both_up_and_down) |>
  select(Genes, clean_gene, protein_fc, protein_q) |>
  arrange(clean_gene, protein_q) |>
  View()


################################################################################
### Look for the genes that are both up and down in RNA & Protein and have the overlapt with ChIP-seq ###

# First for Concordantly upregulated genes
# Identify genes that are significantly UP in BOTH RNA-seq and Proteomics
set_concordant_up <- intersect(set_rna_up, set_protein_up)

# Check exact counts and overlap with PHB2
cat("Concordant UP (RNA + Protein):", length(set_concordant_up), "\n")
cat("Overlap PHB2 + Concordant UP:", length(intersect(set_chip, set_concordant_up)), "\n")

# Optional: inspect the exact genes that are PHB2-bound AND concordantly UP
phb2_concordant_up_genes <- intersect(set_chip, set_concordant_up)
print(phb2_concordant_up_genes)

# Compute exact area-proportional Euler fit
concordant_up_lists <- list(
  "Concordant UP (RNA + Protein)" = set_concordant_up,
  "PHB2 ChIP-seq"                 = set_chip
)

euler_conc_up_fit <- euler(concordant_up_lists, shape = "ellipse")

# Check goodness-of-fit (stress should be < 0.05)
print(euler_conc_up_fit$stress)

# Plot Euler diagram
euler_concordant_UP <- plot(
  euler_conc_up_fit,
  fills = list(
    fill = c("#D55E00", "#E69F00"), 
    alpha = 0.25
  ),
  edges = list(
    col = c("#D55E00", "#E69F00"),
    lwd = 2
  ),
  labels = list(
    font = 2,
    cex = 1.0,
    col = c("#7A3500", "#8C5E00")   
  ),
  quantities = list(
    type = c("counts", "percent"),
    cex = 0.85,
    col = "grey15"
  ),
  legend = list(
    side = "right",
    cex = 0.95
  ),
  main = list(
    label = "PHB2 Binding vs. Concordantly Upregulated Genes (RNA & Protein)",
    cex = 1.1,
    font = 2
  )
)

print(euler_concordant_UP)

# Second for the concordantly down regulated genes
# Identify genes that are significantly DOWN in BOTH RNA-seq and Proteomics
set_concordant_down <- intersect(set_rna_down, set_protein_down)

# Check exact counts and overlap with PHB2
cat("Concordant DOWN (RNA + Protein):", length(set_concordant_down), "\n")
cat("Overlap PHB2 + Concordant DOWN:", length(intersect(set_chip, set_concordant_down)), "\n")

# Optional: inspect the exact genes that are PHB2-bound AND concordantly DOWN
phb2_concordant_down_genes <- intersect(set_chip, set_concordant_down)
print(phb2_concordant_down_genes)

# Compute exact area-proportional Euler fit
concordant_down_lists <- list(
  "Concordant DOWN (RNA + Protein)" = set_concordant_down,
  "PHB2 ChIP-seq"                   = set_chip
)

euler_conc_down_fit <- euler(concordant_down_lists, shape = "ellipse")

# Check goodness-of-fit (stress should be < 0.05)
print(euler_conc_down_fit$stress)

# Plot Euler diagram
euler_concordant_DOWN <- plot(
  euler_conc_down_fit,
  fills = list(
    fill = c("#0072B2", "#E69F00"), 
    alpha = 0.25
  ),
  edges = list(
    col = c("#0072B2", "#E69F00"),
    lwd = 2
  ),
  labels = list(
    font = 2,
    cex = 1.0,
    col = c("#003D61", "#8C5E00")
  ),
  quantities = list(
    type = c("counts", "percent"),
    cex = 0.85,
    col = "grey15"
  ),
  legend = list(
    side = "right",
    cex = 0.95
  ),
  main = list(
    label = "PHB2 Binding vs. Concordantly Downregulated Genes (RNA + Protein)",
    cex = 1.1,
    font = 2
  )
)

print(euler_concordant_DOWN)

###############################################################################
### Combine all four Euler diagrams into one 2x2 figure ###
# Define missing euler_prot_fit_clean safely from existing sets
euler_prot_fit_clean <- if (exists("euler_prot_fit")) {
  euler_prot_fit
} else {
  euler(
    list("Protein UP" = set_prot_up, "Protein DOWN" = set_prot_down, "PHB2 ChIP-seq" = set_chip),
    shape = "circle"
  )
}

# Clean Euler function that automatically appends (n = ...) to every legend label
make_clean_euler <- function(fit_obj, fill_cols, edge_cols, quant_cex = 0.68, leg_cex = 0.78, show_pct = TRUE) {
  q_type <- if (show_pct) c("counts", "percent") else "counts"
  
  # Calculate total size per set directly from the Euler fit object
  set_names <- rownames(fit_obj$ellipses)
  set_totals <- sapply(seq_along(set_names), function(i) {
    idx <- grep(paste0("(^|&)", set_names[i], "($|&)"), names(fit_obj$original.values))
    sum(fit_obj$original.values[idx])
  })
  leg_labels <- paste0(set_names, " (n = ", format(set_totals, big.mark = ","), ")")
  
  plot(
    fit_obj,
    fills = list(fill = fill_cols, alpha = 0.25),
    edges = list(col = edge_cols, lwd = 1.8),
    labels = FALSE,
    quantities = list(
      type = q_type,
      cex = quant_cex,
      font = 2,
      col = "#111111"
    ),
    legend = list(
      labels = leg_labels,
      side = "right",
      cex = leg_cex
    ),
    main = NULL
  )
}

# Prevent white overlap artifact in 2-set Euler plots
euler_conc_up_clean <- euler(
  list("Concordant UP" = set_concordant_up, "PHB2 ChIP-seq" = set_chip),
  shape = "circle"
)
euler_conc_down_clean <- euler(
  list("Concordant DOWN" = set_concordant_down, "PHB2 ChIP-seq" = set_chip),
  shape = "circle"
)

# ColorBrewer Dark2 palette matching Figure 9 (PHB2 ChIP-seq = #D95F02 Orange!)
col_up   <- "#1B9E77"  # Dark2 Green
col_down <- "#7570B3"  # Dark2 Purple
col_chip <- "#D95F02"  # Dark2 Orange (identical to Figure 9)

euler_DErna           <- make_clean_euler(euler_de_fit,          c(col_up, col_down, col_chip), c(col_up, col_down, col_chip), quant_cex = 0.70, show_pct = FALSE)
euler_DEprot          <- make_clean_euler(euler_prot_fit_clean,  c(col_up, col_down, col_chip), c(col_up, col_down, col_chip), quant_cex = 0.68, show_pct = FALSE)
euler_concordant_UP   <- make_clean_euler(euler_conc_up_clean,   c(col_up, col_chip),           c(col_up, col_chip),           quant_cex = 0.70, show_pct = FALSE)
euler_concordant_DOWN <- make_clean_euler(euler_conc_down_clean, c(col_down, col_chip),         c(col_down, col_chip),         quant_cex = 0.68, show_pct = FALSE)

# Scale circles to 88% inside each panel so bottom edges never clip
style_euler_panel <- function(euler_grob, panel_title) {
  title_bar <- ggplot() +
    labs(title = panel_title) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 10.5, family = "sans", color = "#111111",
                                hjust = 0.02, margin = margin(t = 6, b = 2)),
      plot.background = element_rect(fill = "white", color = NA)
    )
  
  padded_grob <- grid::grobTree(euler_grob, vp = grid::viewport(width = 0.88, height = 0.88))
  body_plot <- wrap_elements(full = padded_grob)
  
  wrap_elements(
    (title_bar / body_plot) + plot_layout(heights = c(0.13, 1))
  ) +
    theme(plot.background = element_rect(color = "#DCDCDC", fill = "white", linewidth = 0.6))
}

panel_a_boxed <- style_euler_panel(euler_DErna,           "A. Transcriptome: PHB2 occupancy vs. DE RNA (padj < 0.05)")
panel_b_boxed <- style_euler_panel(euler_DEprot,          "B. Proteome: PHB2 occupancy vs. DE Proteins (q < 0.05)")
panel_c_boxed <- style_euler_panel(euler_concordant_UP,   "C. Concordant Upregulation: RNA & Protein UP vs. PHB2")
panel_d_boxed <- style_euler_panel(euler_concordant_DOWN, "D. Concordant Downregulation: RNA & Protein DOWN vs. PHB2")

plot_top_row <- (panel_a_boxed | plot_spacer() | panel_b_boxed) +
  plot_layout(widths = c(1, 0.03, 1))

plot_bottom_row <- (panel_c_boxed | plot_spacer() | panel_d_boxed) +
  plot_layout(widths = c(1, 0.03, 1))

phi <- (1 + sqrt(5)) / 2

plot_final_2x2 <- (plot_top_row / plot_spacer() / plot_bottom_row) +
  plot_layout(heights = c(1, 0.04, 1)) +
  plot_annotation(
    title = "PHB2 chromatin occupancy intersects with bidirectional and concordant multi-omics expression changes",
    subtitle = "Area-proportional Euler diagrams showing overlap between PHB2 ChIP-seq peaks (K562) and significantly altered genes/proteins (D4 vs. 0h)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.5, color = "#111111", margin = margin(t = 5, b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure10_MultiOmics_Euler_2x2.svg", width = 12.5, height = 12.5 / phi)
print(plot_final_2x2)
dev.off()

###############################################################################
### Create a clean table of the 236 PHB2-bound concordant genes ###

# Combine the 95 UP and 141 DOWN PHB2-bound gene lists
phb2_concordant_236 <- bind_rows(
  tibble(gene_symbol = phb2_concordant_up_genes,   direction = "Concordant_UP"),
  tibble(gene_symbol = phb2_concordant_down_genes, direction = "Concordant_DOWN")
)

# Merge with multi-omics statistics into a clean summary table
table_phb2_concordant_236 <- phb2_concordant_236 |>
  left_join(
    evidence |>
      select(
        gene_symbol,
        PHB2_score,
        rna_log2FC,
        rna_padj,
        protein_fc,
        protein_q
      ),
    by = "gene_symbol"
  ) |>
  arrange(direction, rna_padj)

# Inspect the table in RStudio
View(table_phb2_concordant_236)

cat("Concordant UP (95):", paste(sort(phb2_concordant_up_genes), collapse = ", "), "\n\n")
cat("Concordant DOWN (141):", paste(sort(phb2_concordant_down_genes), collapse = ", "), "\n")

