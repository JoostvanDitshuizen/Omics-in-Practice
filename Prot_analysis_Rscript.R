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
  select(starts_with("int_DMSO")) |>
  mutate(across(everything(), ~ as.numeric(gsub(",", ".", .)))) |>
  # Remove proteins with missing values (NA) or zero variance across all 6 samples
  drop_na() |>
  filter(apply(across(everything()), 1, var) > 0)

# Run Principal Component Analysis 
pca_res <- prcomp(t(pca_matrix), center = TRUE, scale. = TRUE)

# Calculate percentage of variance explained by PC1 and PC2
var_explained <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

# Prepare data frame for ggplot2
pca_df <- as.data.frame(pca_res$x) |>
  rownames_to_column(var = "Sample") |>
  mutate(
    Condition = ifelse(grepl("drug", Sample), "Drug", "DMSO"),
    # Create clean, readable replicate labels (e.g., DMSO 1, Drug 1)
    Clean_Label = gsub("int_DMSO_drug_", "Drug ", Sample),
    Clean_Label = gsub("int_DMSO_", "DMSO ", Clean_Label)
  )

# Generate the PCA Plot in the exact same visual style
ggplot(pca_df, aes(x = PC1, y = PC2, colour = Condition, fill = Condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75", linewidth = 0.4) +
  
  # Make up the sample points 
  geom_point(shape = 21, size = 4.5, stroke = 1.2) +
  
  # Clean, non-overlapping replicate labels in matching darker shades
  geom_text_repel(
    aes(label = Clean_Label, colour = Condition),
    size = 3.5, fontface = "bold",
    box.padding = 0.6, point.padding = 0.4,
    min.segment.length = 0, segment.size = 0.3, show.legend = FALSE
  ) +
  
  # Utilize colourblind-friendly Green & Magenta palette
  scale_colour_manual(values = c(
    "DMSO" = "#009E73", 
    "Drug" = "#CC79A7"  
  )) +
  scale_fill_manual(values = c(
    "DMSO" = alpha("#009E73", 0.25),
    "Drug" = alpha("#CC79A7", 0.25)
  )) +
  
  # Axis labels showing exact explained variance (%)
  labs(
    x = paste0("PC1 (", var_explained[1], "% variance)"),
    y = paste0("PC2 (", var_explained[2], "% variance)"),
    colour = "Condition",
    fill = "Condition"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

##############################################################################
### Create volcano plot ###
# Prepare data with statistical cutoffs (FDR q-value < 0.05 & |log2FC| > 1)
volcano_data <- protein |>
  mutate(
    diff = as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    neg_log_p = as.numeric(gsub(",", ".", `-Log Student's T-test p-value DMSO_Drug`)),
    q_val = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`)),
    
  # Extract primary gene symbol or if not present protein ID
    clean_gene = sub(";.*", "", Genes),
    clean_gene = ifelse(clean_gene == "" | is.na(clean_gene), sub(";.*", "", Protein), clean_gene),
    
  # Classify based on statistical FDR (q < 0.05) and fold-change threshold (|log2FC| > 1)
    status = case_when(
      q_val < 0.05 & diff > 1  ~ "Higher in DMSO (q < 0.05, |log2FC| > 1)",
      q_val < 0.05 & diff < -1 ~ "Higher in Drug (q < 0.05, |log2FC| > 1)",
      TRUE ~ "Not significant"
    ),
    
  # Identify target proteins (TFOIs)
    tfoi_label = case_when(
      grepl("\\bPHB2\\b", Genes) ~ "PHB2",
      grepl("\\bTFDP1\\b", Genes) ~ "TFDP1",
      TRUE ~ NA_character_
    )
  ) |>
  filter(!is.na(diff) & !is.na(neg_log_p))

# Select top 10 most significant proteins per group
top_hits <- volcano_data |>
  filter(status != "Not significant", is.na(tfoi_label)) |>
  group_by(status) |>
  arrange(desc(neg_log_p), desc(abs(diff))) |>
  slice_head(n = 10) |>
  ungroup()

# Determine the exact -Log10(p) threshold where q-value crosses 0.05
p_cutoff <- volcano_data |>
  filter(q_val < 0.05) |>
  summarise(min_p = min(neg_log_p, na.rm = TRUE)) |>
  pull(min_p)

# Generate the Volcano Plot using ggplot
ggplot(volcano_data, aes(x = diff, y = neg_log_p)) +
  # Statistical threshold lines
  geom_hline(yintercept = p_cutoff, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  
  # Indicate non-significant data points 
  geom_point(
    data = filter(volcano_data, status == "Not significant"),
    aes(colour = status, fill = status),
    shape = 21, size = 1.8, stroke = 0.4
  ) +
  
  # indicate significant data points using
  geom_point(
    data = filter(volcano_data, status != "Not significant"),
    aes(colour = status, fill = status),
    shape = 21, size = 2.2, stroke = 0.6
  ) +
  
  # Slightly thicker ring on the Top 20 labeled points for clarity
  geom_point(
    data = top_hits,
    aes(colour = status),
    shape = 21, size = 2.4, stroke = 1.0, fill = NA, show.legend = FALSE
  ) +
  
  # Create labels for top 10 Higher in Drug and prevent overlapping 
  geom_text_repel(
    data = filter(top_hits, diff < 0),
    aes(label = clean_gene),
    colour = "#7A1C4B",
    size = 2.6, fontface = "bold.italic",
    xlim = c(-8.8, -3.2), # Placed strictly outside the main data cloud
    hjust = 1,            # Right-aligned text towards the connecting lines
    direction = "y",      # Spreads labels vertically to prevent line crossings
    force = 4, box.padding = 0.3, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#7A1C4B", segment.alpha = 0.75,
    max.overlaps = Inf
  ) +
  
  # Create labels for top 10 Higher in DMSO labels and prevent overlapping
  geom_text_repel(
    data = filter(top_hits, diff > 0),
    aes(label = clean_gene),
    colour = "#004D36",
    size = 2.6, fontface = "bold.italic",
    xlim = c(3.2, 9.2),   # Placed strictly outside the main data cloud
    hjust = 0,            # Left-aligned text starting at the connecting lines
    direction = "y",      # Spreads labels vertically to prevent line crossings
    force = 4, box.padding = 0.3, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3, segment.colour = "#004D36", segment.alpha = 0.75,
    max.overlaps = Inf
  ) +
  
  # Highlight TFOIs (PHB2 & TFDP1)
  geom_point(
    data = filter(volcano_data, !is.na(tfoi_label)),
    shape = 21, size = 3.8, stroke = 1.2, colour = "black", fill = "#E69F00"
  ) +
  geom_label_repel(
    data = filter(volcano_data, !is.na(tfoi_label)),
    aes(label = tfoi_label),
    fontface = "bold", size = 3.8, colour = "black", fill = "white",
    box.padding = 0.6, point.padding = 0.4, min.segment.length = 0
  ) +
  
  # Use Colourblind-friendly Green & Magenta palette
  scale_colour_manual(values = c(
    "Higher in DMSO (q < 0.05, |log2FC| > 1)" = "#009E73",
    "Higher in Drug (q < 0.05, |log2FC| > 1)" = "#CC79A7",
    "Not significant" = "grey65"
  )) +
  scale_fill_manual(values = c(
    "Higher in DMSO (q < 0.05, |log2FC| > 1)" = alpha("#009E73", 0.25),
    "Higher in Drug (q < 0.05, |log2FC| > 1)" = alpha("#CC79A7", 0.25),
    "Not significant" = alpha("grey75", 0.15)
  )) +
  
  # Create mathematical axis labels and clean layout
  coord_fixed(ratio = 1.8, clip = "off") +
  scale_x_continuous(breaks = seq(-8, 8, by = 2), limits = c(-8.8, 9.2)) +
  scale_y_continuous(breaks = seq(0, 8, by = 2)) +
  labs(
    x = expression(log~Fold~Change~(DMSO - Drug)),
    y = expression(-log~italic(p)*"-value"),
    colour = "Statistical Cutoff (FDR < 0.05)",
    fill = "Statistical Cutoff (FDR < 0.05)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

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
### Perform correlation analysis and visualations ###
# convert logfoldchange column: Student's T-test Difference DMSO_drug to a numeric column
merged$protein_fc <- as.numeric(
  gsub(",", ".", merged$`Student's T-test Difference DMSO_Drug`)
)
class(merged$protein_fc)

# Perform the correlation test
correlation_rna_prot_data <- cor.test(merged$log2FoldChange,
         merged$protein_fc,
         method="spearman")

# Save output to computer
capture.output(
  correlation_rna_prot_data,
  file = "C:/RU Medical Epigenomics/Omics_in_Practice/RNA_protein_correlation.txt"
)

# Visualize the correlation
ggplot(merged,
       aes(log2FoldChange,
           protein_fc)) +
  geom_point() +
  geom_smooth(method="lm") +
  theme_bw()











