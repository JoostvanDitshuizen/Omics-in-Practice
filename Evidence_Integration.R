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
      as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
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
### Exercise 2 & 3: Integrate DepMap perturbation evidence & prioritise ###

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





