# load necessary libraries
library(tidyverse)
library(data.table)


# load in necessary bulk-RNAseq and proteome data
rna <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")
prot_raw <- fread("C:/RU Medical Epigenomics/Omics_in_Practice/Prot_Results.txt")

# Remove first 2 rows of protein table
prot_raw <- prot_raw[3:nrow(prot_raw),]

# Change column names to logical names and change character to numeric values where needed
prot <- prot_raw |>
  transmute(
    protein_group = Protein.Group,
    protein_name = Protein.Names,
    gene_symbol = str_trim(Genes),
    protein_description = First.Protein.Description,
    
    int_DMSO_1,
    int_DMSO_2,
    int_DMSO_3,
    int_DMSO_drug_1,
    int_DMSO_drug_2,
    int_DMSO_drug_3,
    
    protein_sig_flag = `Student's T-test Significant DMSO_Drug`,
    protein_neglog10p = `-Log Student's T-test p-value DMSO_Drug`,
    protein_q = `Student's T-test q-value DMSO_Drug`,
    protein_log2FC = `Student's T-test Difference DMSO_Drug`,
    protein_t = `Student's T-test Test statistic DMSO_Drug`
  ) |>
  mutate(
    protein_p = 10^(-as.numeric(gsub(",", ".", protein_neglog10p))),
    protein_q = as.numeric(gsub(",", ".", protein_q)),
    protein_log2FC = as.numeric(gsub(",", ".", protein_log2FC)),
    protein_t = as.numeric(gsub(",", ".", protein_t))
  )


# Make all measured samples numeric instead of character
prot <- prot |>
  mutate(
    across(
      c(int_DMSO_1,
        int_DMSO_2,
        int_DMSO_3,
        int_DMSO_drug_1,
        int_DMSO_drug_2,
        int_DMSO_drug_3),
      as.numeric))


# Verify the contrast mathematically
prot <- prot |>
  mutate(mean_nodrug = rowMeans(pick(int_DMSO_1:int_DMSO_3), na.rm = TRUE),
         mean_drug = rowMeans(pick(int_DMSO_drug_1:int_DMSO_drug_3), na.rm = TRUE),
         calculated_difference = mean_drug - mean_nodrug,
         difference_error = calculated_difference - protein_log2FC)
summary(prot$difference_error)
stopifnot(max(abs(prot$difference_error), na.rm = TRUE) < 0.01)


# Flag ambiguous and duplicate mappings
prot <- prot |>
  mutate(is_ambiguous = str_detect(gene_symbol, '[;,]'),
         is_blank_gene = is.na(gene_symbol) | gene_symbol == '')
prot_one <- prot |>
  filter(!is_ambiguous, !is_blank_gene) |>
  add_count(gene_symbol, name = 'protein_rows_per_gene') |>
  filter(protein_rows_per_gene == 1)


# Prepare RNA and merge
rna2 <- rna |>
  transmute(gene_id = gene,
            gene_symbol = str_trim(symbol),
            baseMean,
            rna_log2FC = log2FoldChange,
            rna_padj = padj)

matched <- inner_join(rna2, prot_one, by = 'gene_symbol')


# Classify and Export
alpha <- 0.05
rna_lfc_cut <- 1
protein_lfc_cut <- 0 # replace if the course prespecifies a cutoff
matched <- matched |>
  mutate(
    rna_sig = !is.na(rna_padj) & rna_padj < alpha & abs(rna_log2FC) >= rna_lfc_cut,
    protein_sig = !is.na(protein_q) & protein_q < alpha & abs(protein_log2FC) >= protein_lfc_cut,
    same_direction = sign(rna_log2FC) == sign(protein_log2FC),
    category = case_when(
      rna_sig & protein_sig & same_direction ~ 'both, same direction',
      rna_sig & protein_sig & !same_direction ~ 'both, opposite direction',
      rna_sig & !protein_sig ~ 'RNA only',
      !rna_sig & protein_sig ~ 'protein only',
      TRUE ~ 'neither'))

write_tsv(matched, 'C:/RU Medical Epigenomics/Omics_in_Practice/rna_protein_matched.tsv')
count(matched, category) |> write_tsv('C:/RU Medical Epigenomics/Omics_in_Practice/category_counts.tsv')


# Perform spearman and pearson correlation tests to correlate rna & protein log2fc
spearman_cor <- cor.test(matched$rna_log2FC, matched$protein_log2FC, method = 'spearman', exact = FALSE)
pearson_cor <- cor.test(matched$rna_log2FC, matched$protein_log2FC, method = 'pearson')

# Save to computer
capture.output(
  spearman_cor,
  file = "C:/RU Medical Epigenomics/Omics_in_Practice/spearman_cor.txt"
)

capture.output(
  pearson_cor,
  file = "C:/RU Medical Epigenomics/Omics_in_Practice/pearson_cor.txt"
)


# Make scatterplot correlating both
  ## Scatter 1 ##
ggplot(matched, aes(rna_log2FC, protein_log2FC, colour = category)) +
  geom_hline(yintercept = 0, colour = 'grey75') +
  geom_vline(xintercept = 0, colour = 'grey75') +
  geom_point(alpha = 0.75) +
  labs(x = 'RNA log2 fold change: drug − nodrug',
       y = 'Protein difference: drug − nodrug',
       colour = 'Classification') +
  theme_minimal(base_size = 12)

# Save the scatterplot
ggsave('C:/RU Medical Epigenomics/Omics_in_Practice/rna_protein_scatter.png', width = 7, height = 5.5, dpi = 300)

## Scatter 2 ##
# Set factor levels to place 'neither' at the bottom of the plotting order
matched_plot <- matched |>
  mutate(category = factor(category, levels = c(
    "neither",
    "RNA only",
    "protein only",
    "both, same direction",
    "both, opposite direction"
  ))) |>
  arrange(category) # Ensures 'neither' is drawn first (in the background)

#  Generate the improved scatterplot
ggplot(matched_plot, aes(rna_log2FC, protein_log2FC, colour = category)) +
  # Reference lines (1:1 diagonal + zero axes)
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey80") +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  
  # Points with custom size and transparency per category
  geom_point(aes(alpha = category, size = category)) +
  
  # High-contrast, colourblind-friendly palette (Okabe-Ito based)
  scale_colour_manual(values = c(
    "neither" = "grey85",
    "RNA only" = "#E69F00",                 # Orange
    "protein only" = "#56B4E9",             # Sky blue
    "both, same direction" = "#009E73",     # Bluish green
    "both, opposite direction" = "#D55E00"  # Vermilion / red-orange
  )) +
  
  # Make 'neither' small and transparent, and highlight significant categories
  scale_alpha_manual(values = c(
    "neither" = 0.3,
    "RNA only" = 0.75,
    "protein only" = 0.75,
    "both, same direction" = 0.9,
    "both, opposite direction" = 0.95
  ), guide = "none") +
  
  scale_size_manual(values = c(
    "neither" = 0.8,
    "RNA only" = 1.4,
    "protein only" = 1.4,
    "both, same direction" = 1.8,
    "both, opposite direction" = 2.0
  ), guide = "none") +
  
  # Equal aspect ratio on both axes and clearer tick marks
  coord_fixed(ratio = 1) +
  scale_x_continuous(breaks = seq(-8, 6, by = 2)) +
  scale_y_continuous(breaks = seq(-8, 6, by = 2)) +
  
  # Clean layout and legend styling
  labs(x = "RNA log2 fold change: drug − nodrug",
       y = "Protein difference: drug − nodrug",
       colour = "Classification") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  ) +
  # Enlarge legend dots for better visibility
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))


# Save the second scatterplot
ggsave('C:/RU Medical Epigenomics/Omics_in_Practice/rna_protein_scatter2.png', width = 7, height = 5.5, dpi = 300)



# Create list for online pathway analysis
rna_up <- rna2 |> filter(rna_padj < .05, rna_log2FC > 0) |> distinct(gene_symbol)
rna_down <- rna2 |> filter(rna_padj < .05, rna_log2FC < 0) |> distinct(gene_symbol)
prot_up <- prot_one |> filter(protein_q < .05, protein_log2FC > 0) |> distinct(gene_symbol)
prot_down <- prot_one |> filter(protein_q < .05, protein_log2FC < 0) |> distinct(gene_symbol)
write_lines(rna_up$gene_symbol, 'C:/RU Medical Epigenomics/Omics_in_Practice/rna_up.txt')
write_lines(rna_down$gene_symbol, 'C:/RU Medical Epigenomics/Omics_in_Practice/rna_down.txt')
write_lines(prot_up$gene_symbol, 'C:/RU Medical Epigenomics/Omics_in_Practice/protein_up.txt')
write_lines(prot_down$gene_symbol, 'C:/RU Medical Epigenomics/Omics_in_Practice/protein_down.txt')


# Read in the DAVID analysis files
DAVID_rna_up <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/DAVIDChartReport_rna_up_2026-11-26.csv")

DAVID_protein_up <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/DAVIDChartReport_protein_up_2026-11-26.csv")

DAVID_rna_down <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/DAVIDChartReport_rna_down_2026-11-26.csv")

DAVID_protein_down <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/DAVIDChartReport_protein_down_2026-11-26.csv")


# KEGG files
DAVID_rna_up_KEGG <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/kegg_patwhay_rna_up_background.csv")

DAVID_protein_up_KEGG <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/kegg_patwhay_protein_up_background.csv")

DAVID_rna_down_KEGG <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/kegg_patwhay_rna_down_background.csv")

DAVID_protein_down_KEGG <- read.csv("C:/RU Medical Epigenomics/Omics_in_Practice/kegg_patwhay_protein_down_background.csv")

