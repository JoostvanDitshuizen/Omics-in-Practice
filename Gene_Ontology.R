#Initialise packages
library(data.table)
library(DESeq2)
library(dplyr)
library(enrichR)
library(jsonlite)
library(extrafont)
library(fs)
library(ggh4x)
library(ggplot2)
library(ggplotify)
library(ggrepel)
library(ggtext)
library(Hmisc)
library(limma)
library(org.Hs.eg.db)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(readxl)
library(Seurat)
library(stringr)
library(svglite)
library(systemfonts)
library(tidyr)
library(tidyverse)
library(eulerr)
library(vroom)

#Setting seed and working directory
set.seed(42)
source_folder <- rstudioapi::selectDirectory(caption = "Select source folder")
if (is.na(source_folder)) stop("No folder selected — please re-run and choose a folder.")
setwd(source_folder)


#Creating directories within the current working directory
dir.create("Figures")
dir.create("Figures/Enrichment")
dir.create("Gene_lists")
dir.create("Enrichment")
dir.create("Enrichment/GO_Biological_Process")
dir.create("Enrichment/GO_Cellular_Component")
dir.create("Enrichment/GO_Molecular_Function")
dir.create("Enrichment/KEGG")
dir.create("Enrichment/Reactome_Pathways")

#Research Question 1: PCA####
#Loading the gene-count matrix
data.raw <- fread("Data/umi_counts.txt", 
                  sep="\t", 
                  header = T, 
                  data.table = F)
rownames(data.raw) <- data.raw[,1]
data.raw <- data.raw[,-1]

#Computing depth per sample (not required)
data.meta <- data.frame(samples =colnames(data.raw), depth = colSums(data.raw))

#Assign column names ranging from 1-24
colnames(data.raw) <- c('D3_R3','D7_R1','D8_R2', #h = hour; D = day; R = replicate
                        'D4_R3', 'D7_R2', '0h_R2',
                        'D7_R3', 'D8_R1', 'D1_R1',
                        'D3_R1', 'D3_R2', 'D2_R3', 
                        '0h_R3', '6h_R3', 'D1_R2',
                        'D2_R1', 'D4_R2', '6h_R1',
                        'D1_R3', 'D2_R2', 'D4_R1',
                        'D8_R3', '0h_R1', '6h_R2')

#Normalizing using limma-voom
data.norm <- voom(counts = data.raw, 
                  normalize.method="quantile")$E

#Performing PCA
pca <- prcomp(t(data.norm),   #Transpose columns and rows
              center = TRUE,  #Centers the data before applying PCA (subtracts the mean). 
              scale. = FALSE) #No scale can be applied due to a constant/zero column to unit variance
data.pca <- data.frame(pca$x)

#Adding sample labels
data.pca$Sample <- colnames(data.raw)

#Explaining variation  
var_expl <- 100 * pca$sdev^2/sum(pca$sdev^2)

#Visualizing the principal components based on time point
timepoints <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
tint_cols  <- c("#FCC6BB", "#FAA18F", "#F87C63", "#F54927", "#F4320B", "#C82909", "#9C2007", "#701705")
colour_map <- setNames(rep(tint_cols, times = 3), 
                       paste0(rep(timepoints, times = 3), "_R", rep(1:3, each = length(timepoints))))

#Plotting PCA
pca.plot <- ggplot(data.pca, aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = Sample),
             shape = 1,
             stroke = 0.9,
             size = 3) +
  xlab(paste0("PC1 (", round(var_expl[1], 1), "%)")) +
  ylab(paste0("PC2 (", round(var_expl[2], 1), "%)")) +
  geom_text_repel(data = subset(data.pca, grepl("_R1$", Sample)),   # only the R1 samples
                  aes(label = sub("_R1$", "", Sample)),             # "0h_R1" -> "0h"
                  family = "Aptos",
                  box.padding = 0.5,
                  point.padding = 0.3,
                  max.overlaps = Inf) +
  scale_colour_manual(
    values = colour_map,
    breaks = paste0(timepoints, "_R3"),
    labels = timepoints) +
    theme(
    text                   = element_text(family = "Aptos"),
    axis.title.x           = element_markdown(size = 10), #x-axis label size
    axis.title.y           = element_markdown(size = 10), #y-axis label size
    axis.text.y            = element_markdown(size = 10, colour = "black"), #axis tick label size
    axis.text.x            = element_markdown(size = 10), #axis tick label size
    legend.position        = "none",
    #legend.position.inside = c(.88, .1),
    legend.text            = element_markdown(size = 10), #legend text size
    legend.title           = element_blank(),  #legend title size (if any)
    #plot.title             = element_text(face = "bold", hjust = 0.5, size = 21), # plot title size (if any)
    #plot.title.position    = "panel", # Title position (plot vs panel)
    axis.line              = element_line(colour = "black", linewidth = 0.5), #Axis line (if any)
    axis.ticks             = element_line(colour = "black", linewidth = 0.5), #Axis line tick size (if any)
    panel.background       = element_rect(fill = "transparent", colour = NA), #Panel background (if any)
    plot.background        = element_rect(fill = "transparent", colour = NA), #Plot background (if any)
    #panel.grid.major      = element_line(fill_alpha("black", 0.15)),
    legend.background      = element_rect(fill = "transparent", colour = NA), #Legend background (if any)
    legend.key             = element_rect(fill = "transparent", colour = NA)  #Legend background (if any)
  )

#Exporting PCA plot as .svg and .png files
ggsave("Figures/pca_plot.svg", # Make sure to not use \ / : * ? " < > |.
       plot   = pca.plot,
       width  = 10,
       height = 10,
       units  = "cm", 
       dpi = 300)
ggsave("Figures/pca_plot.png", # Make sure to not use \ / : * ? " < > |.
       plot   = pca.plot,
       width  = 10,
       height = 10,
       units  = "cm", 
       dpi = 300)



#Research Question 1: Heatmap####
#Running DESeq2
coldata <- data.frame(condition = factor(c('D3','D7','D8',
                                           'D4','D7','0h',
                                           'D7','D8','D1',
                                           'D3','D3','D2', 
                                           '0h','6h','D1',
                                           'D2','D4','6h',
                                           'D1','D2','D4',
                                           'D8','0h','6h')))
dds <- DESeqDataSetFromMatrix(countData = data.raw, 
                              colData = coldata, 
                              design = ~ condition)


#Comparing the different time points to 0h
timepoints <- c("6h", "D1", "D2", "D3", "D4", "D7", "D8")
all_res <- do.call(rbind, lapply(timepoints, function(tp) {
  res <- results(dds, contrast = c("condition", tp, "0h"))
  df <- na.omit(as.data.frame(res))
  df$gene <- rownames(df)
  df$comparison <- paste0("0h vs ", tp)
  return(df)
}))
all_res$comparison <- factor(all_res$comparison, levels = paste0("0h vs ", timepoints))

#Converting all Ensembl gene identifiers to official gene symbols
clean_ensg <- sub("\\..*", "", all_res$gene)
symbol_map <- mapIds(org.Hs.eg.db, keys = unique(clean_ensg), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
all_res$symbol <- symbol_map[clean_ensg]
all_res$symbol <- ifelse(is.na(all_res$symbol), all_res$gene, all_res$symbol)

#Extracting variance-stabilized normalized counts from your DESeq2 object
vsd_mat <- assay(vst(dds, blind = T))

#Reuse your existing symbol_map from the volcano plot step to name the rows
symbols <- symbol_map[sub("\\..*", "", rownames(vsd_mat))]
rownames(vsd_mat) <- ifelse(is.na(symbols), rownames(vsd_mat), symbols)

#Collect the top 30 DEGs (lowest padj) from each comparison against 0h
top_per_tp <- unlist(lapply(timepoints, function(tp) {
  res_tp <- na.omit(as.data.frame(results(dds, contrast = c("condition", tp, "0h"))))
  res_tp$symbol <- symbol_map[sub("\\..*", "", rownames(res_tp))]
  res_tp$symbol <- ifelse(is.na(res_tp$symbol), rownames(res_tp), res_tp$symbol)
  head(res_tp[order(res_tp$padj), "symbol"], 30)
}))

#Matching against the matrix
present <- intersect(top_per_tp, rownames(vsd_mat))

#Computing row z-scores so each gene is shown relative to its own average
heat_mat <- vsd_mat[present, , drop = FALSE]
heat_z <- t(scale(t(heat_mat)))
heat_z <- heat_z[complete.cases(heat_z), , drop = FALSE]

#Sorting columns chronologically
time_order <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
sample_time <- factor(sub("_.*", "", colnames(heat_z)), levels = time_order)
col_order <- order(sample_time, colnames(heat_z))
heat_z <- heat_z[, col_order]

#Preparing colour-coded time point annotation
ann_col <- data.frame(
  Timepoint = sample_time[col_order],
  row.names = colnames(heat_z))

ann_colors <- list(Timepoint = c("0h" = "#FCC6BB", "6h" = "#FAA18F", "D1" = "#F87C63", "D2" = "#F54927",
                                 "D3" = "#F4320B", "D4" = "#C82909", "D7" = "#9C2007", "D8" = "#701705"))

#Plotting the heatmap
heatmap.plot <- pheatmap(heat_z,
                         color = colorRampPalette(c("#67a9cf", "#f7f7f7", "#ef8a62"))(100), # Blue - White - Red palette
                         breaks = seq(-2, 2, length.out = 101),                             # Centers pure white strictly at 0
                         border_color = NA, 
                         cluster_rows = TRUE,
                         cluster_cols = F,
                         annotation_col = ann_col,
                         annotation_colors = ann_colors,
                         show_colnames = TRUE,
                         #labels_row = custom_row_labels,
                         fontsize_row = 6.5, # Slightly smaller font so 60-80 unique gene names fit cleanly
                         legend_breaks = c(-2, -1, 0, 1, 2),
                         legend_labels = c("-2", "-1", "0", "1", "2"))

#Exporting heatmap as .svg and .png files
ggsave('Figures/heatmap_plot.svg', # Make sure to not use \ / : * ? " < > |.
       plot = heatmap.plot, 
       width = 15, 
       height = 18, 
       units = "cm", 
       dpi = 300)
ggsave('Figures/heatmap_plot.png', # Make sure to not use \ / : * ? " < > |.
       plot = heatmap.plot, 
       width = 15, 
       height = 18, 
       units = "cm", 
       dpi = 300)


#Research Question 1: Enrichr analysis####
enrichment <- c()
enrichment_background <- c()

#Writing differentially expressed genes (log2FC (-)1, adjusted p-value <0.05) to a text-file
for (time in timepoints) {
  
  #Subsetting differentially expressed genes per time point and direction
  intermediate_upregulated <- subset(all_res,
                                     comparison %in% paste0('0h vs ', time) & 
                                       padj < 0.05 & 
                                       log2FoldChange > 1)
  intermediate_downregulated <- subset(all_res,
                                       comparison %in% paste0('0h vs ', time) & 
                                       padj < 0.05 & 
                                       log2FoldChange < -1)
  
  #Specifying file path
  file_path <- paste0('Gene_lists/rq1_diff_expr_enrichment_0h_vs_', time)
  
  #Writing the differentially expressed genes per time point per direction into a text-file
  write_lines(intermediate_upregulated$symbol,
              paste0(file_path, '_up.txt'))
  write_lines(intermediate_downregulated$symbol,
              paste0(file_path, '_down.txt'))
  
  #Copying the file paths into an empty list
  if (!(file_path %in% enrichment)) {
    enrichment <- append(enrichment, paste0(file_path, '_up.txt'))
    enrichment <- append(enrichment, paste0(file_path, '_down.txt'))
    enrichment_background <- append(enrichment_background, paste0('0h vs ', time)) #Twice for both up- and downregulated
    enrichment_background <- append(enrichment_background, paste0('0h vs ', time))
  }
}

#Determine whether a connection to the Enrichr database (Kuleshov et al. 2016) is established
websiteLive <- getOption("enrichR.live")
if (websiteLive) {
  dbs <- listEnrichrDbs()
  listEnrichrSites()
  setEnrichrSite("Enrichr") # Human genes
}

#Specifying pathway analyses
dbs <- c("GO_Molecular_Function_2026", 
         "GO_Cellular_Component_2026", 
         "GO_Biological_Process_2026", 
         "Reactome_Pathways_2024", 
         "KEGG_2026")

#Running Enrichr on differentially expressed genes per time point and direction
for (directory in seq_along(enrichment)) {
  
  #Initialising input and the background specific for the time point (e.g., 0h and 6h)
  input <- readLines(enrichment[directory])
  background <- subset(all_res, comparison %in% enrichment_background[directory])
  background <- background$symbol
  
  #Ensuring that the connection to Enrichr is established
  if (websiteLive) {
    
    #Running Enrichr 
    enriched <- enrichr(input, 
                        dbs, 
                        background = background, 
                        include_overlap = TRUE) #Calculating the annotated genes in each term from GMT files
    
    #Exporting Enrichr results as text files
    printEnrich(enriched,
                prefix = paste0('Enrichment/', 
                                tools::file_path_sans_ext(basename(enrichment[directory])),
                                '_enriched')
    )
  }
}

#Moving files from the 'Enrichment' directory into new subdirectories 
base_dir <- "Enrichment"
categories <- c("GO_Biological_Process",
                "GO_Cellular_Component",
                "GO_Molecular_Function",
                "KEGG",
                "Reactome_Pathways")

for (cat in categories) {
  target_dir <- dir_create(path(base_dir, cat))
  files <- dir_ls(base_dir, type = "file", regexp = cat)
  file_move(files, target_dir)
}


time_points <- c("0h_vs_6h",
                 "0h_vs_D1",
                 "0h_vs_D2",
                 "0h_vs_D3",
                 "0h_vs_D4",
                 "0h_vs_D7",
                 "0h_vs_D8")

###
enrich_palette <- brewer.pal(9, "YlOrRd")[3:9]
phi <- (1 + sqrt(5)) / 2

for (cat in categories) {
  
  for (time in time_points) {
    
    # Reset variables cleanly on every iteration
    dotplot <- NULL
    plot_list <- list()
    
    # Target specifically the RNA-seq enrichment files (rq1_diff_expr_enrichment)
    cat_files <- dir_ls(file.path("Enrichment", cat), regexp = paste0("rq1_diff_expr_enrichment_", time))
    up_path   <- cat_files[grepl("_up_", cat_files)]
    down_path <- cat_files[grepl("_down_", cat_files)]
    
    tp_label <- sub("0h_vs_", "", time)
    
    if (length(up_path) == 1 && file.exists(up_path)) {
      up_df <- fread(up_path, sep = "\t", header = TRUE, data.table = FALSE)
      if (nrow(up_df) > 0) {
        plot_list[["up"]] <- up_df |>
          slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
          mutate(Direction = paste0("Higher in ", tp_label))
      }
    }
    
    if (length(down_path) == 1 && file.exists(down_path)) {
      down_df <- fread(down_path, sep = "\t", header = TRUE, data.table = FALSE)
      if (nrow(down_df) > 0) {
        plot_list[["down"]] <- down_df |>
          slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
          mutate(Direction = "Higher in 0h")
      }
    }
    
    if (length(plot_list) == 0) next
    
    plot_df <- bind_rows(plot_list) |>
      separate(Overlap, into = c("hits", "term_size"), sep = "/", convert = TRUE, remove = FALSE) |>
      mutate(
        RichFactor = hits / term_size,
        Signed_RichFactor = ifelse(Direction == "Higher in 0h", -RichFactor, RichFactor),
        Clean_Term = str_trim(gsub("\\s*\\((GO:|R-HSA-|hsa)[0-9A-Za-z:-]+\\)", "", Term)),
        Clean_Term = str_wrap(Clean_Term, width = 46),
        Clean_Term = reorder(Clean_Term, Signed_RichFactor),
        neg_log10_padj = -log10(Adjusted.P.value)
      )
    
    max_rf <- max(plot_df$RichFactor, na.rm = TRUE) * 1.15
    clean_cat_title <- gsub("_", " ", cat)
    
    dotplot <- ggplot(plot_df, aes(x = Signed_RichFactor, y = Clean_Term)) +
      geom_vline(xintercept = 0, linetype = "solid", color = "#222222", linewidth = 0.5) +
      geom_segment(
        aes(x = 0, xend = Signed_RichFactor, y = Clean_Term, yend = Clean_Term),
        color = "#CCCCCC", linewidth = 0.45
      ) +
      geom_point(
        aes(fill = neg_log10_padj, size = hits),
        shape = 21, color = "#111111", stroke = 0.8
      ) +
      annotate(
        "text", x = -max_rf * 0.5, y = Inf, label = "\u2190 Enriched in 0h",
        vjust = -0.6, fontface = "bold", size = 3.3, color = "#1B9E77"
      ) +
      annotate(
        "text", x = max_rf * 0.5, y = Inf, label = paste0("Enriched in ", tp_label, " \u2192"),
        vjust = -0.6, fontface = "bold", size = 3.3, color = "#D95F02"
      ) +
      scale_x_continuous(
        limits = c(-max_rf, max_rf),
        labels = function(x) abs(round(x, 2))
      ) +
      scale_fill_gradientn(
        colours = enrich_palette,
        name = expression(bold(-Log[10]~"Adj. P-value"))
      ) +
      scale_size_continuous(
        range = c(3, 7.5),
        breaks = function(x) unique(round(pretty(x))),
        name = "Gene Count"
      ) +
      coord_cartesian(clip = "off") +
      labs(
        title = paste0("Enriched ", clean_cat_title, " terms at ", tp_label, " vs. 0h"),
        subtitle = "Top 10 enriched terms per direction (FDR < 0.05, |log2FC| > 1; lollipop length = Rich Factor)",
        x = "Rich Factor (Overlap / Term Size)",
        y = NULL
      ) +
      theme_classic(base_size = 11) +
      theme(
        aspect.ratio = 1 / phi,
        plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
        plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 18), color = "#555555"),
        axis.title.x = element_text(size = 10.5, face = "bold", color = "#222222", margin = margin(t = 8)),
        axis.text.y = element_text(size = 8.8, color = "#222222", lineheight = 0.9),
        axis.text.x = element_text(size = 9.5, color = "#333333"),
        panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
        panel.grid.major.y = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 8.5),
        plot.margin = margin(16, 20, 16, 16)
      )
    
    # Export using svglite so Word renders the gradient legend properly
    out_svg <- file.path("Figures/Enrichment", paste0(cat, "_", time, ".svg"))
    svglite(out_svg, width = 11.4, height = 11.4 / phi)
    print(dotplot)
    dev.off()
  }
}


library(dplyr)
library(tidyr)
library(stringr)
library(enrichR)
library(data.table)
library(fs)
library(ggplot2)
library(RColorBrewer)


############################################################################
# CREATE DEDICATED PROTEOMICS DIRECTORIES

gene_dir <- "Gene_lists/Proteomics"
enr_dir  <- "Enrichment/Proteomics"
fig_dir  <- "Figures/Proteomics_Enrichment"

categories <- c(
  "GO_Biological_Process",
  "GO_Cellular_Component",
  "GO_Molecular_Function",
  "KEGG",
  "Reactome_Pathways"
)

dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
for (cat in categories) {
  dir.create(file.path(enr_dir, cat), recursive = TRUE, showWarnings = FALSE)
}

############################################################################
# PREPARE PROTEOMICS GENE LISTS & BACKGROUND (0h DMSO vs. D4 Drug)

prot_enrich_df <- protein |>
  mutate(
    diff       = -as.numeric(gsub(",", ".", `Student's T-test Difference DMSO_Drug`)),
    q_val      = as.numeric(gsub(",", ".", `Student's T-test q-value DMSO_Drug`)),
    clean_gene = trimws(sub(";.*", "", Genes))
  ) |>
  filter(!is.na(diff), !is.na(q_val), clean_gene != "", !is.na(clean_gene))

background_prot <- unique(prot_enrich_df$clean_gene)

prot_up <- prot_enrich_df |>
  filter(q_val < 0.05, diff > 1) |>
  pull(clean_gene) |>
  unique()

prot_down <- prot_enrich_df |>
  filter(q_val < 0.05, diff < -1) |>
  pull(clean_gene) |>
  unique()

up_file   <- file.path(gene_dir, "proteomics_0h_vs_D4_up.txt")
down_file <- file.path(gene_dir, "proteomics_0h_vs_D4_down.txt")

writeLines(prot_up, up_file)
writeLines(prot_down, down_file)

############################################################################
# RUN ENRICHR & SAVE IN DEDICATED PROTEOMICS FOLDERS
websiteLive <- getOption("enrichR.live")
if (is.null(websiteLive) || websiteLive) {
  setEnrichrSite("Enrichr")
}

dbs <- c(
  "GO_Molecular_Function_2026",
  "GO_Cellular_Component_2026",
  "GO_Biological_Process_2026",
  "Reactome_Pathways_2024",
  "KEGG_2026"
)

for (f in c(up_file, down_file)) {
  input_genes <- readLines(f)
  if (length(input_genes) > 0) {
    enriched <- enrichr(
      genes = input_genes,
      databases = dbs,
      background = background_prot,
      include_overlap = TRUE
    )
    printEnrich(
      enriched,
      prefix = file.path(enr_dir, paste0(tools::file_path_sans_ext(basename(f)), "_enriched"))
    )
  }
}

# Move enrichment tables into their category subfolders inside Enrichment/Proteomics
for (cat in categories) {
  target_dir <- file.path(enr_dir, cat)
  files <- dir_ls(enr_dir, type = "file", regexp = cat)
  if (length(files) > 0) {
    file_move(files, target_dir)
  }
}

############################################################################
# GENERATE PUBLICATION-QUALITY DIVERGING DOTPLOTS IN FIGURES/PROTEOMICS_ENRICHMENT


enrich_palette <- brewer.pal(9, "YlOrRd")[3:9]
phi <- (1 + sqrt(5)) / 2

for (cat in categories) {
  
  # Reset plot object on each iteration
  p_enrich <- NULL
  
  cat_files <- dir_ls(file.path(enr_dir, cat), regexp = "proteomics_0h_vs_D4")
  up_path   <- cat_files[grepl("_up_", cat_files)]
  down_path <- cat_files[grepl("_down_", cat_files)]
  
  plot_list <- list()
  
  if (length(up_path) == 1 && file.exists(up_path)) {
    up_df <- fread(up_path, sep = "\t", header = TRUE, data.table = FALSE)
    if (nrow(up_df) > 0) {
      plot_list[["up"]] <- up_df |>
        slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
        mutate(Direction = "Higher in D4 (Drug)")
    }
  }
  
  if (length(down_path) == 1 && file.exists(down_path)) {
    down_df <- fread(down_path, sep = "\t", header = TRUE, data.table = FALSE)
    if (nrow(down_df) > 0) {
      plot_list[["down"]] <- down_df |>
        slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
        mutate(Direction = "Higher in 0h (DMSO)")
    }
  }
  
  if (length(plot_list) == 0) next
  
  plot_df <- bind_rows(plot_list) |>
    separate(Overlap, into = c("hits", "term_size"), sep = "/", convert = TRUE, remove = FALSE) |>
    mutate(
      RichFactor = hits / term_size,
      Signed_RichFactor = ifelse(Direction == "Higher in 0h (DMSO)", -RichFactor, RichFactor),
      Clean_Term = str_trim(gsub("\\s*\\((GO:|R-HSA-|hsa)[0-9A-Za-z:-]+\\)", "", Term)),
      Clean_Term = str_wrap(Clean_Term, width = 46),
      Clean_Term = reorder(Clean_Term, Signed_RichFactor),
      neg_log10_padj = -log10(Adjusted.P.value)
    )
  
  max_rf <- max(plot_df$RichFactor, na.rm = TRUE) * 1.15
  clean_cat_title <- gsub("_", " ", cat)
  
  p_enrich <- ggplot(plot_df, aes(x = Signed_RichFactor, y = Clean_Term)) +
    geom_vline(xintercept = 0, linetype = "solid", color = "#222222", linewidth = 0.5) +
    geom_segment(
      aes(x = 0, xend = Signed_RichFactor, y = Clean_Term, yend = Clean_Term),
      color = "#CCCCCC", linewidth = 0.45
    ) +
    geom_point(
      aes(fill = neg_log10_padj, size = hits),
      shape = 21, color = "#111111", stroke = 0.8
    ) +
    annotate(
      "text", x = -max_rf * 0.5, y = Inf, label = "\u2190 Enriched in 0h (DMSO)",
      vjust = -0.6, fontface = "bold", size = 3.3, color = "#1B9E77"
    ) +
    annotate(
      "text", x = max_rf * 0.5, y = Inf, label = "Enriched in D4 (Drug) \u2192",
      vjust = -0.6, fontface = "bold", size = 3.3, color = "#D95F02"
    ) +
    scale_x_continuous(
      limits = c(-max_rf, max_rf),
      labels = function(x) abs(round(x, 2))
    ) +
    scale_fill_gradientn(
      colours = enrich_palette,
      name = expression(bold(-Log[10]~"Adj. P-value"))
    ) +
    scale_size_continuous(
      range = c(3, 7.5),
      breaks = function(x) unique(round(pretty(x))),
      name = "Protein Count"
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = paste0("Enriched ", clean_cat_title, " terms at Day 4 (Drug) vs. 0h (DMSO)"),
      subtitle = "Top 10 enriched terms per direction (FDR q < 0.05, |log2FC| > 1; lollipop length = Rich Factor)",
      x = "Rich Factor (Overlap / Term Size)",
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      aspect.ratio = 1 / phi,
      plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
      plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 18), color = "#555555"),
      axis.title.x = element_text(size = 10.5, face = "bold", color = "#222222", margin = margin(t = 8)),
      axis.text.y = element_text(size = 8.8, color = "#222222", lineheight = 0.9),
      axis.text.x = element_text(size = 9.5, color = "#333333"),
      panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
      panel.grid.major.y = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8.5),
      plot.margin = margin(16, 20, 16, 16)
    )
  
  # Save cleanly in Figures/Proteomics_Enrichment with svglite
  out_svg <- file.path(fig_dir, paste0("proteomics_", cat, "_0h_vs_D4.svg"))
  svglite(out_svg, width = 11.4, height = 11.4 / phi)
  print(p_enrich)
  dev.off()
}



#############################################################################
# CREATE DEDICATED PHB2 CONCORDANT DIRECTORIES

gene_dir <- "Gene_lists/PHB2_Concordant"
enr_dir  <- "Enrichment/PHB2_Concordant"
fig_dir  <- "Figures/PHB2_Concordant_Enrichment"

categories <- c(
  "GO_Biological_Process",
  "GO_Cellular_Component",
  "GO_Molecular_Function",
  "KEGG",
  "Reactome_Pathways"
)

dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
for (cat in categories) {
  dir.create(file.path(enr_dir, cat), recursive = TRUE, showWarnings = FALSE)
}

############################################################################
# SAVE PHB2 CONCORDANT GENE LISTS & DEFINE BACKGROUND

# Use the detected background genes already present in your environment
background_phb2 <- unique(all_detected_genes)

up_file   <- file.path(gene_dir, "phb2_concordant_up.txt")
down_file <- file.path(gene_dir, "phb2_concordant_down.txt")

writeLines(unique(phb2_concordant_up_genes), up_file)
writeLines(unique(phb2_concordant_down_genes), down_file)

############################################################################
# RUN ENRICHR & SAVE IN DEDICATED FOLDERS

websiteLive <- getOption("enrichR.live")
if (is.null(websiteLive) || websiteLive) {
  setEnrichrSite("Enrichr")
}

dbs <- c(
  "GO_Molecular_Function_2026",
  "GO_Cellular_Component_2026",
  "GO_Biological_Process_2026",
  "Reactome_Pathways_2024",
  "KEGG_2026"
)

for (f in c(up_file, down_file)) {
  input_genes <- readLines(f)
  if (length(input_genes) > 0) {
    enriched <- enrichr(
      genes = input_genes,
      databases = dbs,
      background = background_phb2,
      include_overlap = TRUE
    )
    printEnrich(
      enriched,
      prefix = file.path(enr_dir, paste0(tools::file_path_sans_ext(basename(f)), "_enriched"))
    )
  }
}

# Move enrichment tables into their category subfolders inside Enrichment/PHB2_Concordant
for (cat in categories) {
  target_dir <- file.path(enr_dir, cat)
  files <- dir_ls(enr_dir, type = "file", regexp = cat)
  if (length(files) > 0) {
    file_move(files, target_dir)
  }
}

############################################################################
# GENERATE DIVERGING LOLLIPOP PLOTS IN FIGURES/PHB2_CONCORDANT_ENRICHMENT

enrich_palette <- brewer.pal(9, "YlOrRd")[3:9]
phi <- (1 + sqrt(5)) / 2

for (cat in categories) {
  
  # Reset plot object on each iteration
  p_phb2_enrich <- NULL
  
  cat_files <- dir_ls(file.path(enr_dir, cat), regexp = "phb2_concordant")
  up_path   <- cat_files[grepl("_up_", cat_files)]
  down_path <- cat_files[grepl("_down_", cat_files)]
  
  plot_list <- list()
  
  if (length(up_path) == 1 && file.exists(up_path)) {
    up_df <- fread(up_path, sep = "\t", header = TRUE, data.table = FALSE)
    if (nrow(up_df) > 0) {
      plot_list[["up"]] <- up_df |>
        slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
        mutate(Direction = "Concordant UP")
    }
  }
  
  if (length(down_path) == 1 && file.exists(down_path)) {
    down_df <- fread(down_path, sep = "\t", header = TRUE, data.table = FALSE)
    if (nrow(down_df) > 0) {
      plot_list[["down"]] <- down_df |>
        slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) |>
        mutate(Direction = "Concordant DOWN")
    }
  }
  
  if (length(plot_list) == 0) next
  
  plot_df <- bind_rows(plot_list) |>
    separate(Overlap, into = c("hits", "term_size"), sep = "/", convert = TRUE, remove = FALSE) |>
    mutate(
      RichFactor = hits / term_size,
      Signed_RichFactor = ifelse(Direction == "Concordant DOWN", -RichFactor, RichFactor),
      Clean_Term = str_trim(gsub("\\s*\\((GO:|R-HSA-|hsa)[0-9A-Za-z:-]+\\)", "", Term)),
      Clean_Term = str_wrap(Clean_Term, width = 46),
      Clean_Term = reorder(Clean_Term, Signed_RichFactor),
      neg_log10_padj = -log10(Adjusted.P.value)
    )
  
  max_rf <- max(plot_df$RichFactor, na.rm = TRUE) * 1.15
  clean_cat_title <- gsub("_", " ", cat)
  
  p_phb2_enrich <- ggplot(plot_df, aes(x = Signed_RichFactor, y = Clean_Term)) +
    geom_vline(xintercept = 0, linetype = "solid", color = "#222222", linewidth = 0.5) +
    geom_segment(
      aes(x = 0, xend = Signed_RichFactor, y = Clean_Term, yend = Clean_Term),
      color = "#CCCCCC", linewidth = 0.45
    ) +
    geom_point(
      aes(fill = neg_log10_padj, size = hits),
      shape = 21, color = "#111111", stroke = 0.8
    ) +
    annotate(
      "text", x = -max_rf * 0.5, y = Inf, label = "\u2190 Concordant Downregulated",
      vjust = -0.6, fontface = "bold", size = 3.3, color = "#1B9E77"
    ) +
    annotate(
      "text", x = max_rf * 0.5, y = Inf, label = "Concordant Upregulated \u2192",
      vjust = -0.6, fontface = "bold", size = 3.3, color = "#D95F02"
    ) +
    scale_x_continuous(
      limits = c(-max_rf, max_rf),
      labels = function(x) abs(round(x, 2))
    ) +
    scale_fill_gradientn(
      colours = enrich_palette,
      name = expression(bold(-Log[10]~"Adj. P-value"))
    ) +
    scale_size_continuous(
      range = c(3, 7.5),
      breaks = function(x) unique(round(pretty(x))),
      name = "Gene Count"
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = paste0("Enriched ", clean_cat_title, " terms in PHB2-bound concordant targets"),
      subtitle = "Top 10 enriched terms per direction (n = 236 PHB2 targets concordant in RNA & Protein; lollipop length = Rich Factor)",
      x = "Rich Factor (Overlap / Term Size)",
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      aspect.ratio = 1 / phi,
      plot.title = element_text(size = 12.5, face = "bold", hjust = 0, margin = margin(b = 3), color = "#111111"),
      plot.subtitle = element_text(size = 9.5, hjust = 0, margin = margin(b = 18), color = "#555555"),
      axis.title.x = element_text(size = 10.5, face = "bold", color = "#222222", margin = margin(t = 8)),
      axis.text.y = element_text(size = 8.8, color = "#222222", lineheight = 0.9),
      axis.text.x = element_text(size = 9.5, color = "#333333"),
      panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.4),
      panel.grid.major.y = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8.5),
      plot.margin = margin(16, 20, 16, 16)
    )
  
  # Save cleanly in Figures/PHB2_Concordant_Enrichment with svglite
  out_svg <- file.path(fig_dir, paste0("phb2_concordant_", cat, ".svg"))
  svglite(out_svg, width = 11.4, height = 11.4 / phi)
  print(p_phb2_enrich)
  dev.off()
}










