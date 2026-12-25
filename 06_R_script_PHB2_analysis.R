
###############################################################################
### load in necessary packages ###
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
library(patchwork)
library(RColorBrewer)
library(svglite)
# Load hg38 reference genome and PHB2 ChIP-seq peaks
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
peaks <- readPeakFile("C:/RU Medical Epigenomics/Omics_in_Practice/PHB2_ENCFF988OXX.bed")

# Map peaks to nearby genes and genomic regions
peak_anno <- annotatePeak(
  peaks,
  tssRegion = c(-3000, 3000),
  TxDb = txdb,
  annoDb = "org.Hs.eg.db"
)

# Group detailed annotations into clean categories
anno_df <- as.data.frame(peak_anno) |>
  mutate(
    Clean_Feature = case_when(
      grepl("^Promoter", annotation)          ~ "Promoter (\u22643 kb TSS)",
      grepl("5' UTR|3' UTR|Exon", annotation) ~ "Exon / UTR",
      grepl("Intron", annotation)             ~ "Intronic",
      grepl("Downstream", annotation)         ~ "Downstream (\u2264300 bp)",
      TRUE                                    ~ "Distal Intergenic"
    )
  )

# Calculate peak counts and percentages per region
feat_summary <- anno_df |>
  count(Clean_Feature) |>
  mutate(
    Pct = 100 * n / sum(n),
    Clean_Feature = reorder(Clean_Feature, Pct),
    Label = paste0(round(Pct, 1), "% (n = ", n, ")")
  )

# Set colorblind-safe palette
feat_colors <- setNames(
  brewer.pal(max(3, nrow(feat_summary)), "Dark2")[seq_len(nrow(feat_summary))],
  levels(feat_summary$Clean_Feature)
)

# Plot genomic feature distribution (Panel A)
p_feat <- ggplot(feat_summary, aes(x = Pct, y = Clean_Feature, fill = Clean_Feature)) +
  geom_col(width = 0.65, color = "#111111", linewidth = 0.5, alpha = 0.85, show.legend = FALSE) +
  geom_text(
    aes(label = Label),
    hjust = -0.1, size = 3.2, fontface = "bold", color = "#222222"
  ) +
  scale_fill_manual(values = feat_colors) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(
    title = "A. Genomic feature distribution",
    x = "Percentage of PHB2 peaks (%)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, face = "bold", color = "#111111"),
    axis.title.x = element_text(size = 10, face = "bold", margin = margin(t = 8)),
    axis.text = element_text(size = 9.5, color = "#222222"),
    panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4)
  )

# Plot peak density around the transcription start site (Panel B)
p_tss <- ggplot(anno_df, aes(x = distanceToTSS / 1000)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#D95F02", linewidth = 0.6) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 60, fill = "#1B9E77", color = "#111111", alpha = 0.4, linewidth = 0.25
  ) +
  geom_density(color = "#1B9E77", linewidth = 0.9) +
  coord_cartesian(xlim = c(-50, 50)) +
  labs(
    title = "B. Distance to nearest TSS (\u00B150 kb window)",
    x = "Distance to TSS (kb)",
    y = "Peak density"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, face = "bold", color = "#111111"),
    axis.title = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9.5, color = "#222222"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.4)
  )

# Combine panels with main title and Golden Ratio dimensions
phi <- (1 + sqrt(5)) / 2
p_q1 <- (p_feat | p_tss) +
  plot_annotation(
    title = "PHB2 chromatin binding occurs predominantly at promoter and intronic regulatory regions",
    subtitle = paste0("Genomic annotation of ENCODE PHB2 ChIP-seq peaks in K562 cells (ENCFF988OXX, n = ", nrow(anno_df), " peaks; hg38)"),
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(p_q1)

# Export as vector graphic
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure7_PHB2_Genomic_Localization.svg", width = 11.4, height = 11.4 / phi)
print(p_q1)
dev.off()


###############################################################################
### load in necessary packages ###
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(svglite)


# Load raw counts and assign sample names
data.raw <- fread("C:/RU Medical Epigenomics/Omics_in_Practice/Data/umi_counts.txt", sep = "\t", header = TRUE, data.table = FALSE)
rownames(data.raw) <- data.raw[, 1]
data.raw <- data.raw[, -1]

colnames(data.raw) <- c('D3_R3','D7_R1','D8_R2','D4_R3','D7_R2','0h_R2',
                        'D7_R3','D8_R1','D1_R1','D3_R1','D3_R2','D2_R3',
                        '0h_R3','6h_R3','D1_R2','D2_R1','D4_R2','6h_R1',
                        'D1_R3','D2_R2','D4_R1','D8_R3','0h_R1','6h_R2')

# Run DESeq2 and extract D4 vs 0h results
coldata <- data.frame(condition = factor(sub("_.*", "", colnames(data.raw))))
dds <- DESeqDataSetFromMatrix(countData = data.raw, colData = coldata, design = ~ condition)
dds <- DESeq(dds)

res_d4 <- na.omit(as.data.frame(results(dds, contrast = c("condition", "D4", "0h"))))
clean_ensg <- sub("\\..*", "", rownames(res_d4))
res_d4$symbol <- mapIds(org.Hs.eg.db, keys = clean_ensg, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

d4_rna <- res_d4 |>
  filter(!is.na(symbol)) |>
  dplyr::select(symbol, log2FoldChange, padj) |>
  distinct(symbol, .keep_all = TRUE)

# Load public K562 ChIP-seq and expression data
int_df <- read.delim("C:/RU Medical Epigenomics/Omics_in_Practice/PHB2_K562_Integrated_table.tsv")

# Extract Day 4 vs 0h expression changes from DESeq2 results
d4_rna <- all_res |>
  filter(comparison == "0h vs D4") |>
  dplyr::select(symbol, log2FoldChange, padj) |>
  distinct(symbol, .keep_all = TRUE)

# Merge datasets and classify genes by PHB2 promoter binding
q2_df <- int_df |>
  left_join(d4_rna, by = c("Gene" = "symbol")) |>
  mutate(
    PHB2_Status = factor(
      ifelse(PHB2 > 0, "PHB2-bound", "Unbound"),
      levels = c("Unbound", "PHB2-bound")
    )
  )

# Calculate Wilcoxon p-values between bound and unbound genes
p_expr <- wilcox.test(logExpr ~ PHB2_Status, data = q2_df)$p.value
p_fc   <- wilcox.test(log2FoldChange ~ PHB2_Status, data = filter(q2_df, !is.na(log2FoldChange)))$p.value

format_p <- function(p) ifelse(p < 2.2e-16, "p < 2.2e-16", paste0("p = ", signif(p, 2)))

group_colors <- c("Unbound" = "#7570B3", "PHB2-bound" = "#D95F02")

# Plot baseline expression in K562 cells (Panel A)
p_q2_a <- ggplot(q2_df, aes(x = PHB2_Status, y = logExpr, fill = PHB2_Status, color = PHB2_Status)) +
  geom_violin(alpha = 0.25, linewidth = 0.5, trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.22, alpha = 0.55, outlier.shape = NA, color = "#111111", linewidth = 0.5, show.legend = FALSE) +
  annotate("text", x = 1.5, y = max(q2_df$logExpr, na.rm = TRUE) * 1.05, label = format_p(p_expr), size = 3.1, fontface = "bold") +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(
    title = "A. Baseline expression (K562)",
    subtitle = "Higher steady-state transcription",
    x = NULL,
    y = expression(bold(Log[2]~"(TPM + 1)"))
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.5, color = "#555555"),
    axis.text = element_text(size = 9.5, color = "#222222")
  )

# Reshape histone mark scores and compare promoter chromatin states (Panel B)
chrom_long <- q2_df |>
  dplyr::select(PHB2_Status, H3K27ac, H3K4me3, H3K27me3) |>
  pivot_longer(cols = c(H3K27ac, H3K4me3, H3K27me3), names_to = "Mark", values_to = "Score") |>
  mutate(
    Mark = factor(Mark, levels = c("H3K4me3", "H3K27ac", "H3K27me3")),
    logScore = log2(Score + 1)
  )

p_q2_b <- ggplot(chrom_long, aes(x = Mark, y = logScore, fill = PHB2_Status)) +
  geom_boxplot(position = position_dodge(0.75), width = 0.6, alpha = 0.65, outlier.shape = NA, color = "#111111", linewidth = 0.45) +
  scale_fill_manual(name = NULL, values = group_colors) +
  labs(
    title = "B. Promoter histone marks",
    subtitle = "Enriched for active chromatin marks",
    x = NULL,
    y = expression(bold(Log[2]~"(Promoter score + 1)"))
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.5, color = "#555555"),
    axis.text = element_text(size = 9.5, color = "#222222"),
    legend.position = "top",
    legend.text = element_text(size = 8.5, face = "bold")
  )

# Plot treatment-induced expression changes at Day 4 (Panel C)
p_q2_c <- ggplot(filter(q2_df, !is.na(log2FoldChange)), aes(x = PHB2_Status, y = log2FoldChange, fill = PHB2_Status)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.45) +
  geom_violin(alpha = 0.25, linewidth = 0.5, trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.22, alpha = 0.55, outlier.shape = NA, color = "#111111", linewidth = 0.5, show.legend = FALSE) +
  coord_cartesian(ylim = c(-4, 4)) +
  annotate("text", x = 1.5, y = 3.7, label = format_p(p_fc), size = 3.1, fontface = "bold") +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "C. Treatment response (D4 vs. 0h)",
    subtitle = "Dynamic regulation upon drug exposure",
    x = NULL,
    y = expression(bold(Log[2]~"fold change (D4 / 0h)"))
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.5, color = "#555555"),
    axis.text = element_text(size = 9.5, color = "#222222")
  )

# Combine panels into one figure using Golden Ratio dimensions
phi <- (1 + sqrt(5)) / 2
p_q2 <- (p_q2_a | p_q2_b | p_q2_c) +
  plot_annotation(
    title = "PHB2 promoter occupancy associates with active chromatin and higher baseline transcription",
    subtitle = paste0(
      "Comparison of PHB2-bound (n = ", sum(q2_df$PHB2_Status == "PHB2-bound"),
      ") vs. unbound genes (n = ", sum(q2_df$PHB2_Status == "Unbound"),
      ") across K562 epigenomics and Day 4 BRB-seq data"
    ),
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", color = "#111111", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.5, color = "#555555", margin = margin(b = 10)),
      plot.margin = margin(14, 18, 14, 14)
    )
  )

print(p_q2)

# Export as vector graphic
svglite("C:/RU Medical Epigenomics/Omics_in_Practice/Figures/Figure8_PHB2_Activator_Repressor.svg", width = 11.4, height = 11.4 / phi)
print(p_q2)
dev.off()