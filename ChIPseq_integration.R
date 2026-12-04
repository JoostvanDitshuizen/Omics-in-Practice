##############################################################################
### Load in necessary libraries and datasets ###
# load necessary libraries
library(tidyverse)
library(data.table)
library(ggplot2)
library(ggrepel)
library(eulerr)
library(patchwork)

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
# Extract unique, clean gene sets from all three original datasets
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

# Define the total background (union of all detected genes across all 3 platforms)
all_detected_genes <- unique(c(set_chip, set_rna, set_protein))
cat("Total unique genes across all 3 platforms (Background union):", length(all_detected_genes), "\n")

# Compute exact area-proportional Euler fit
gene_lists <- list(
  "Bulk RNA-seq" = set_rna,
  "Proteomics"   = set_protein,
  "PHB2 ChIP-seq" = set_chip
)

euler_fit <- euler(gene_lists, shape = "ellipse") 

# Check goodness-of-fit (stress should be < 0.05)
print(euler_fit$stress)

# Plot Euler diagram (Okabe-Ito colourblind-friendly palette)
plot(
  euler_fit,
  fills = list(
    fill = c("#009E73", "#CC79A7", "#E69F00"), 
    alpha = 0.25
  ),
  edges = list(
    col = c("#009E73", "#CC79A7", "#E69F00"),
    lwd = 2
  ),
  labels = list(
    font = 2,
    cex = 1.0,
    col = c("#004D36", "#7A1C4B", "#8C5E00")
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
    label = paste0("Multi-Omics Gene Overlap (Total Detected Universe = ", 
                   format(length(all_detected_genes), big.mark = ","), " genes)"),
    cex = 1.1,
    font = 2
  )
)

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

###############################################################################
### Creation of Euler diagram for Protein up/down and PHB2 ###
# Clean numeric values and filter significant UP and DOWN proteins (q < 0.05)
protein_de <- protein_clean |>
  mutate(
    protein_fc = as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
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

