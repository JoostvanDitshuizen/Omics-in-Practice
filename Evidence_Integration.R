##############################################################################
### Load in necessary libraries and datasets ###
# load necessary libraries
library(tidyverse)
library(data.table)
library(ggplot2)
library(ggrepel)
library(eulerr)

# load in ChIP-seq data
ChIP <- fread(
  "C:/RU Medical Epigenomics/Omics_in_Practice/PHB2_gene_scores.tsv"
)
colnames(ChIP) <- c("Gene", "PHB2_score")

# load in RNA-seq data
rna <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/BRBseq_annotated.R")

# load in prot-seq data
protein <- readRDS("C:/RU Medical Epigenomics/Omics_in_Practice/processed_protseq_data.R")

### Check data ###
colnames(ChIP)
colnames(rna)
colnames(protein)

glimpse(rna)
glimpse(protein)

# Make new tables
# RNA table
rna2 <- rna |>
  transmute(
    gene_symbol = symbol,
    rna_log2FC = log2FoldChange,
    rna_padj = padj
  )

# Protein table
protein2 <- protein |>
  transmute(
    gene_symbol = Genes,
    protein_fc =
      -as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    protein_q =
      as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`))
  )

# Keep only the most significant protein hit per gene
protein2_gene <- protein2 |>
  group_by(gene_symbol) |>
  slice_min(protein_q, n = 1, with_ties = FALSE) |>
  ungroup()

# Build evidence table
evidence <- rna2 |>
  left_join(protein2_gene, by = "gene_symbol") |>
  left_join(ChIP, by = c("gene_symbol" = "Gene"))

# Inspect
sum(duplicated(protein2_gene$gene_symbol))
dim(evidence)
head(evidence)
colnames(evidence)

# Check for overlap
sum(evidence$gene_symbol %in% ChIP$Gene, na.rm = TRUE)
sum(evidence$gene_symbol %in% protein2_gene$gene_symbol, na.rm = TRUE)
sum(!is.na(evidence$PHB2_score))
sum(!is.na(evidence$protein_fc))

head(
  evidence |>
    filter(!is.na(PHB2_score))
)

head(
  evidence |>
    filter(!is.na(protein_fc))
)

### Add direction labels ###
evidence <- evidence |>
  mutate(
    rna_direction = case_when(
      is.na(rna_padj) ~ "NA",
      rna_padj < 0.05 & rna_log2FC > 0 ~ "UP",
      rna_padj < 0.05 & rna_log2FC < 0 ~ "DOWN",
      TRUE ~ "NS"
    ),
    
    protein_direction = case_when(
      is.na(protein_q) ~ "NA",
      protein_q < 0.05 & protein_fc > 0 ~ "UP",
      protein_q < 0.05 & protein_fc < 0 ~ "DOWN",
      TRUE ~ "NS"
    ),
    
    PHB2_bound = case_when(
      is.na(PHB2_score) ~ "NA",
      TRUE ~ "YES"
    )
  )

# Inspect new columns
table(evidence$rna_direction)
table(evidence$protein_direction)
table(evidence$PHB2_bound)

### Add evidence count 
evidence <- evidence |>
  mutate(
    rna_support = ifelse(rna_direction %in% c("UP", "DOWN"), 1, 0),
    protein_support = ifelse(protein_direction %in% c("UP", "DOWN"), 1, 0),
    chip_support = ifelse(PHB2_bound == "YES", 1, 0),
    
    evidence_score =
      rna_support +
      protein_support +
      chip_support
  )

### Filter out top candidate genes
top_candidates <- evidence |>
  filter(evidence_score >= 3) |>
  arrange(rna_padj, protein_q)

nrow(top_candidates)
head(top_candidates, 30)

### Add concardance column
evidence <- evidence |>
  mutate(
    concordance = case_when(
      rna_direction == "UP" &
        protein_direction == "UP" ~ "Concordant",
      
      rna_direction == "DOWN" &
        protein_direction == "DOWN" ~ "Concordant",
      
      rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN") ~ "Discordant",
      
      TRUE ~ "Insufficient"
    )
  )

table(evidence$concordance)

### Create candidate gene list
candidate_genes <- evidence |>
  filter(evidence_score == 3) |>
  arrange(rna_padj)

candidate_genes |>
  select(
    gene_symbol,
    rna_log2FC,
    protein_fc,
    PHB2_score,
    concordance
  ) |>
  View()

# Save files
saveRDS(
  evidence,
  "C:/RU Medical Epigenomics/Omics_in_Practice/multiomics_evidence_table.rds")

saveRDS(candidate_genes, "C:/RU Medical Epigenomics/Omics_in_Practice/candidate_genes.rds")

### Get to list of top 30 genes of interest
table(candidate_genes$concordance)

top_concordant <- candidate_genes |>
  filter(concordance == "Concordant")

nrow(top_concordant)


### Filter on PHB2 binding
top_concordant |>
  arrange(desc(PHB2_score)) |>
  select(
    gene_symbol,
    PHB2_score,
    rna_log2FC,
    protein_fc,
    rna_padj,
    protein_q
  ) |>
  head(50)

# Same for RNA data
top_concordant |>
  arrange(rna_padj) |>
  select(
    gene_symbol,
    PHB2_score,
    rna_log2FC,
    protein_fc,
    rna_padj,
    protein_q
  ) |>
  head(100)

# Save top concordant genes
saveRDS(
  top_concordant,"C:/RU Medical Epigenomics/Omics_in_Practice/top_concordant_genes.rds"
  
)

# Print top 100 genes to select for the 30 genes
top100 <- top_concordant |>
  arrange(rna_padj) |>
  slice_head(n = 100)

top100$gene_symbol

# Assign the 30 genes
top30_genes <- c(
  "SLC25A37",
  "SLC2A1",
  "ASAH1",
  "UQCR11",
  "COX5A",
  "COX7A2L",
  "BCAT1",
  "GFPT1",
  "ELOVL1",
  "AIFM1",
  "ETFB",
  "NDUFS5",
  "NDUFB5",
  "FDXR",
  "TFRC",
  "TFR2",
  "HMBS",
  "UROD",
  "UROS",
  "PPOX",
  "CPOX",
  "HEMGN",
  "KLF1",
  "GYPB",
  "CA1",
  "SLC4A1",
  "HBZ",
  "HBD",
  "BLVRB",
  "CCND3"
)

## Calculate priority score
### Integrate DepMap perturbation evidence & prioritise ###

# Load DepMap datasets (zet deze 2 CSV-bestanden in je Omics_in_Practice map)
depmap_effect <- read.csv(
  "C:/RU Medical Epigenomics/Omics_in_Practice/CRISPR_(DepMap_Public_26Q3+Score,_Chronos)_subsetted.csv"
)

depmap_prob <- read.csv(
  "C:/RU Medical Epigenomics/Omics_in_Practice/CRISPR_Gene_Dependency_subsetted.csv"
)

# Clean column names ("PHB2 (11331)" -> "PHB2")
colnames(depmap_effect)[-1] <- sub(" \\(.*", "", colnames(depmap_effect)[-1])
colnames(depmap_prob)[-1] <- sub(" \\(.*", "", colnames(depmap_prob)[-1])
colnames(depmap_effect)[1] <- "ModelID"
colnames(depmap_prob)[1] <- "ModelID"

# Define biological context (Step 5.1: K562 + 5 AML comparators)
target_model <- "ACH-000551" # K562
aml_context <- c(
  "ACH-000004", # HEL
  "ACH-000045", # MV4-11
  "ACH-000362", # MOLM-13
  "ACH-000146", # THP-1
  "ACH-000095"  # OCI-AML3
)

# Check TFOI (PHB2) scores in K562
tfoi_depmap <- tibble(
  gene_symbol = "PHB2",
  k562_effect = depmap_effect |> filter(ModelID == target_model) |> pull(PHB2),
  k562_prob = depmap_prob |> filter(ModelID == target_model) |> pull(PHB2),
  aml_median = median(depmap_effect |> filter(ModelID %in% aml_context) |> pull(PHB2), na.rm = TRUE),
  all_median = median(depmap_effect |> pull(PHB2), na.rm = TRUE)
)
print(tfoi_depmap)

# Extract DepMap metrics for the 30 candidate genes (Step 5.2 & 5.4)
depmap_summary <- lapply(top30_genes, function(g) {
  if (!g %in% colnames(depmap_effect)) {
    return(tibble(
      gene_symbol = g,
      target_model_effect = NA_real_,
      dependency_probability = NA_real_,
      context_median = NA_real_,
      all_model_median = NA_real_
    ))
  }
  
  eff_vec <- depmap_effect[[g]]
  prob_vec <- if (g %in% colnames(depmap_prob)) depmap_prob[[g]] else rep(NA_real_, nrow(depmap_prob))
  
  tibble(
    gene_symbol = g,
    target_model_effect = eff_vec[depmap_effect$ModelID == target_model][1],
    dependency_probability = prob_vec[depmap_prob$ModelID == target_model][1],
    context_median = median(eff_vec[depmap_effect$ModelID %in% aml_context], na.rm = TRUE),
    all_model_median = median(eff_vec, na.rm = TRUE)
  )
}) |>
  bind_rows()

# Filter top 30 genes from candidate_genes and merge DepMap data
top30_table <- candidate_genes |>
  filter(gene_symbol %in% top30_genes) |>
  left_join(depmap_summary, by = "gene_symbol")

# Classify dependency evidence (Step 5.3)
top30_table <- top30_table |>
  mutate(
    multi_omics_pattern = paste0(
      ifelse(chip_support == 1, "ChIP+", ""),
      ifelse(rna_support == 1, "RNA+", ""),
      ifelse(protein_support == 1, "Protein", "")
    ),
    
    selectivity_interpretation = case_when(
      is.na(target_model_effect) ~ "Unavailable",
      target_model_effect <= -1.0 | dependency_probability >= 0.8 ~
        ifelse(all_model_median <= -1.0, "Common essential", "Strong in selected model"),
      target_model_effect <= -0.5 | dependency_probability >= 0.5 ~
        ifelse((target_model_effect - all_model_median) <= -0.15, "Selective dependency", "Moderate in selected model"),
      TRUE ~ "Weak/not evident"
    )
  )

# View Step 5.4 table
table_5_4 <- top30_table |>
  select(
    gene_symbol,
    multi_omics_pattern,
    target_model_effect,
    dependency_probability,
    context_median,
    all_model_median,
    selectivity_interpretation
  ) |>
  arrange(target_model_effect)

View(table_5_4)

### Exercise 3: Prioritise functional targets ###
# Define prespecified relevant pathways (OxPhos, Heme/Iron, Core Metabolism)
relevant_pathway_genes <- c(
  "NDUFS5", "NDUFB5", "COX5A", "COX7A2L", "UQCR11", "AIFM1", "ETFB", "FDXR",
  "TFRC", "TFR2", "SLC25A37", "HMBS", "UROD", "UROS", "PPOX", "CPOX", "BLVRB",
  "SLC2A1", "GFPT1", "BCAT1", "ELOVL1", "ASAH1"
)

# Calculate priority_score
prioritised_top30 <- top30_table |>
  mutate(
    epi = chip_support,
    TFOI = ifelse(PHB2_bound == "YES", 1, 0),
    RNA = rna_support,
    protein = protein_support,
    concordance_score = ifelse(concordance == "Concordant", 1, 0),
    
    dependency_strength = case_when(
      is.na(target_model_effect) ~ 0,
      target_model_effect <= -1.0 | dependency_probability >= 0.8 ~ 2,
      target_model_effect <= -0.5 | dependency_probability >= 0.5 ~ 1,
      TRUE ~ 0
    ),
    
    selectivity = case_when(
      is.na(target_model_effect) ~ 0,
      target_model_effect <= -0.5 & (target_model_effect - all_model_median) <= -0.15 ~ 1,
      TRUE ~ 0
    ),
    
    pathway_relevance = ifelse(gene_symbol %in% relevant_pathway_genes, 1, 0),
    
    ambiguity_penalty = ifelse(concordance == "Discordant", 1, 0),
    
    priority_score =
      epi +
      TFOI +
      RNA +
      protein +
      concordance_score +
      dependency_strength +
      selectivity +
      pathway_relevance -
      ambiguity_penalty
  ) |>
  arrange(desc(priority_score), target_model_effect)

# Inspect prioritised shortlist
prioritised_top30 |>
  select(
    gene_symbol,
    priority_score,
    dependency_strength,
    selectivity,
    pathway_relevance,
    target_model_effect,
    dependency_probability
  ) |>
  View()

saveRDS(prioritised_top30, "C:/RU Medical Epigenomics/Omics_in_Practice/prioritised_top30.rds")

###############################################################################
library(flextable)
library(officer)

# Select Top 10 candidates and format only the essential scientific columns
top10_table_df <- prioritised_top30 |>
  arrange(desc(priority_score), desc(dependency_probability), rna_padj) |>
  slice_head(n = 10) |>
  transmute(
    Rank             = row_number(),
    Gene             = gene_symbol,
    Direction        = rna_direction,
    `RNA log2FC`     = sprintf("%.2f", rna_log2FC),
    `Protein log2FC` = sprintf("%.2f", protein_fc),
    `PHB2 ChIP Score`= sprintf("%.1f", PHB2_score),
    `CRISPR Effect`  = sprintf("%.2f", target_model_effect),
    `Dep. Prob.`     = sprintf("%.2f", dependency_probability),
    `Priority Score` = priority_score
  )

# Create clean, publication-ready Word table (booktabs style)
ft <- flextable(top10_table_df) |>
  theme_booktabs() |>
  font(fontname = "Calibri", part = "all") |>
  fontsize(size = 9.5, part = "body") |>
  fontsize(size = 10, part = "header") |>
  bold(part = "header") |>
  bold(j = c("Gene", "Priority Score"), part = "body") |>
  align(j = c("Rank", "Direction", "Priority Score"), align = "center", part = "all") |>
  align(j = c("RNA log2FC", "Protein log2FC", "PHB2 ChIP Score", "CRISPR Effect", "Dep. Prob."), align = "right", part = "all") |>
  color(i = ~ Direction == "DOWN", j = "Direction", color = "#377EB8") |>
  color(i = ~ Direction == "UP",   j = "Direction", color = "#D95F02") |>
  bg(i = seq(1, 10, by = 2), bg = "#F9F9F9", part = "body") |>
  autofit()

# Export directly as a Word file ready to paste into your manuscript
doc <- read_docx() |>
  body_add_par("Table 1. Top 10 prioritised PHB2-bound candidate genes for qPCR validation.", style = "Normal") |>
  body_add_flextable(ft)

print(doc, target = "C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Table1_Top10_Candidate_Genes.docx")

# Also save full Top 30 cleanly for Supplementary Materials
write.csv(prioritised_top30, "C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Supplementary_Table_Top30_Candidates.csv", row.names = FALSE)


### Visualisation ###
top15_plot_df <- prioritised_top30 |>
  arrange(desc(priority_score), desc(dependency_probability), rna_padj) |>
  slice_head(n = 15) |>
  mutate(gene_symbol = factor(gene_symbol, levels = rev(gene_symbol)))

dir_colors <- c("DOWN" = "#377EB8", "UP" = "#D95F02")

# Panel A: CRISPR Dependency Effect & Priority Score
p_prio_a <- ggplot(top15_plot_df, aes(x = target_model_effect, y = gene_symbol, color = rna_direction, fill = rna_direction)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "#222222", linewidth = 0.45) +
  geom_vline(xintercept = -0.5, linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = target_model_effect, y = gene_symbol, yend = gene_symbol), color = "#CCCCCC", linewidth = 0.5) +
  geom_point(shape = 21, size = 3.4, stroke = 0.9, alpha = 0.85) +
  geom_text(
    aes(x = 0.08, label = paste0("Score: ", priority_score)),
    hjust = 0, size = 3.0, fontface = "bold", color = "#222222", show.legend = FALSE
  ) +
  scale_color_manual(name = "D4 vs. 0h Direction", values = dir_colors) +
  scale_fill_manual(name = "D4 vs. 0h Direction", values = alpha(dir_colors, 0.4)) +
  scale_x_continuous(limits = c(-1.6, 0.45), breaks = seq(-1.5, 0, by = 0.5)) +
  labs(
    title = "A. CRISPR dependency effect (DepMap)",
    x = "Chronos dependency score (lower = more essential)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold"),
    axis.title.x = element_text(size = 9.5, face = "bold", margin = margin(t = 6)),
    axis.text.y = element_text(size = 9.5, face = "bold.italic", color = "#111111"),
    panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
    legend.position = "top",
    legend.justification = "left"
  )

# Panel B: Multi-Omics Evidence Matrix
evidence_long <- top15_plot_df |>
  transmute(
    gene_symbol,
    `RNA + Protein\nConcordant` = concordance_score > 0,
    `PHB2 ChIP\nBound`          = TFOI > 0,
    `Strong CRISPR\nDependency` = dependency_strength >= 2,
    `Selective\nDependency`     = selectivity > 0,
    `Pathway\nRelevant`         = pathway_relevance > 0
  ) |>
  pivot_longer(-gene_symbol, names_to = "Criterion", values_to = "Met") |>
  mutate(Criterion = factor(Criterion, levels = unique(Criterion)))

p_prio_b <- ggplot(evidence_long, aes(x = Criterion, y = gene_symbol)) +
  geom_point(
    aes(fill = Met),
    shape = 21, size = 4.2, color = "#111111", stroke = 0.6, show.legend = FALSE
  ) +
  scale_fill_manual(values = c("TRUE" = "#1B9E77", "FALSE" = "#F0F0F0")) +
  labs(
    title = "B. Multi-omics selection criteria",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(size = 8.5, face = "bold", color = "#222222"),
    panel.grid.major = element_line(color = "#F5F5F5", linewidth = 0.4)
  )

phi <- (1 + sqrt(5)) / 2
p_prio <- (p_prio_a | p_prio_b) +
  plot_layout(widths = c(1.25, 1)) +
  plot_annotation(
    title = "Multi-omics candidate prioritisation identifies mitochondrial and iron-uptake targets for qPCR validation",
    subtitle = "Top 15 PHB2-bound concordant genes ranked by integrated transcriptomic, proteomic, ChIP-seq, and CRISPR dependency evidence",
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(p_prio)

svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure11_Candidate_Prioritisation.svg", width = 11.4, height = 11.4 / phi)
print(p_prio)
dev.off()


