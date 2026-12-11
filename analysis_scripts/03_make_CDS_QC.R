library(monocle3)  
library(ggplot2) 
library(patchwork) 
library(Matrix)
library(SummarizedExperiment)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Make CDS objects and annotate metadata
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

base_path <- "/Analysis/SoupX"
scrublet_path <- "/Analysis/Scrublet"
samples <- c("C12D7_S1", "C12D7_S2", "C12D7_S3", "C12D7_S4", "C18D7_S1", "C18D7_S2", "C18D7_S3", "C18D7_S4", "C12D14_S1", "C12D14_S2", "C12D14_S3", "C12D14_S4", "C18D14_S1", "C18D14_S2", "C18D14_S3", "C18D14_S4")
cds_list <- list()

for (sample in samples) {
  # Files
  matrix_file <- file.path(base_path, paste0(sample, "_matrix.mtx"))
  features_file <- file.path(base_path, paste0(sample, "_features.csv"))
  barcodes_file <- file.path(base_path, paste0(sample, "_barcodes.csv"))
  scrublet_file <- file.path(scrublet_path, paste0(sample, "_scrublet_filtered.csv"))
  
  # Read metadata
  features <- read.csv(features_file, header=TRUE, row.names=1)
  barcodes <- read.csv(barcodes_file, header=TRUE)
  scrublet <- read.csv(scrublet_file, header=TRUE)
  
  # Load CDS
  cds <- load_mm_data(matrix_file, features_file, barcodes_file, header = TRUE, sep = ",")
  
  # Match Scrublet results by barcode
  idx <- match(colnames(cds), scrublet$barcode)
  
  # Add Scrublet results
  colData(cds)$scrublet_score <- scrublet$scrublet_score[idx]
  colData(cds)$scrublet_doublet <- scrublet$scrublet_doublet[idx]
  
  # Save
  cds_list[[sample]] <- cds
  assign(paste0("cds_", sample), cds)
}

# Combined and add condition column 
cds_tls_1.3 <- combine_cds(list(cds_C12D14_S1, cds_C12D14_S2, cds_C18D14_S1, cds_C18D14_S2), sample_col_name = "Sample")
cds_tls_1.4 <- combine_cds(list(cds_C12D7_S1, cds_C12D7_S2, cds_C18D7_S1, cds_C18D7_S2), sample_col_name = "Sample")
cds_tls_1.5 <- combine_cds(list(cds_C12D7_S3, cds_C12D7_S4, cds_C18D7_S3, cds_C18D7_S4, cds_C12D14_S3, cds_C12D14_S4, cds_C18D14_S3, cds_C18D14_S4), sample_col_name = "Sample")

colData(cds_tls_1.3)$Sample[colData(cds_tls_1.3)$Sample == "1"] <- "C12D14_S1"
colData(cds_tls_1.3)$Sample[colData(cds_tls_1.3)$Sample == "2"] <- "C12D14_S2"
colData(cds_tls_1.3)$Sample[colData(cds_tls_1.3)$Sample == "3"] <- "C18D14_S1"
colData(cds_tls_1.3)$Sample[colData(cds_tls_1.3)$Sample == "4"] <- "C18D14_S2"

colData(cds_tls_1.4)$Sample[colData(cds_tls_1.4)$Sample == "1"] <- "C12D7_S1"
colData(cds_tls_1.4)$Sample[colData(cds_tls_1.4)$Sample == "2"] <- "C12D7_S2"
colData(cds_tls_1.4)$Sample[colData(cds_tls_1.4)$Sample == "3"] <- "C18D7_S1"
colData(cds_tls_1.4)$Sample[colData(cds_tls_1.4)$Sample == "4"] <- "C18D7_S2"

colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "1"] <- "C12D7_S3"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "2"] <- "C12D7_S4"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "3"] <- "C18D7_S3"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "4"] <- "C18D7_S4"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "5"] <- "C12D14_S3"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "6"] <- "C12D14_S4"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "7"] <- "C18D14_S3"
colData(cds_tls_1.5)$Sample[colData(cds_tls_1.5)$Sample == "8"] <- "C18D14_S4"

cds <- combine_cds(list(cds_tls_1.3, cds_tls_1.4, cds_tls_1.5), sample_col_name = "Experiment")

colData(cds)$Experiment <- ifelse(colData(cds)$Experiment == "1", "TLS_1.3", 
                                  ifelse(colData(cds)$Experiment == "2", "TLS_1.4", "TLS_1.5"))

# Annotate by condition
colData(cds)$Condition <- NULL
colData(cds)$Condition <- ifelse(colData(cds)$Sample %in% c("C12D14_S1", "C12D14_S2", "C12D14_S3", "C12D14_S4"), "C12D14", 
                                 ifelse(colData(cds)$Sample %in% c("C18D14_S1", "C18D14_S2", "C18D14_S3", "C18D14_S4"), "C18D14", 
                                        ifelse(colData(cds)$Sample %in% c("C12D7_S1", "C12D7_S2", "C12D7_S3", "C12D7_S4"), "C12D7", "C18D7")))

# Annotate by gel pool samples
colData(cds)$Sample_gelpool <- NULL
colData(cds)$Sample_gelpool <- ifelse(colData(cds)$Sample %in% c("C12D14_S1", "C12D14_S2"), "C12D14_P1", 
                                      ifelse(colData(cds)$Sample == "C12D14_S3", "C12D14_P2", 
                                             ifelse(colData(cds)$Sample == "C12D14_S4", "C12D14_P3", 
                                                    ifelse(colData(cds)$Sample %in% c("C18D14_S1", "C18D14_S2"), "C18D14_P1", 
                                                           ifelse(colData(cds)$Sample == "C18D14_S3", "C18D14_P2", 
                                                                  ifelse(colData(cds)$Sample == "C18D14_S4", "C18D14_P3", 
                                                                         ifelse(colData(cds)$Sample %in% c("C12D7_S1", "C12D7_S2"), "C12D7_P1", 
                                                                                ifelse(colData(cds)$Sample == "C12D7_S3", "C12D7_P2", 
                                                                                       ifelse(colData(cds)$Sample == "C12D7_S4", "C12D7_P3", 
                                                                                              ifelse(colData(cds)$Sample %in% c("C18D7_S1", "C18D7_S2"), "C18D7_P1", 
                                                                                                     ifelse(colData(cds)$Sample == "C18D7_S3", "C18D7_P2", "C18D7_P3")))))))))))

colData(cds)$Sample_gelpool <- factor(colData(cds)$Sample_gelpool, levels = c("C12D7_P1", "C12D7_P2", "C12D7_P3",
                                                                              "C18D7_P1", "C18D7_P2", "C18D7_P3", 
                                                                              "C12D14_P1", "C12D14_P2", "C12D14_P3", 
                                                                              "C18D14_P1", "C18D14_P2", "C18D14_P3"))

colData(cds)$Condition <- factor(colData(cds)$Condition, levels = c("C12D7", "C18D7", "C12D14", "C18D14"))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Barcode rank plots for determining UMI cutoff 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

plots <- list()
for (sample in unique(colData(cds)$Sample)) {
  cds_sub <- cds[, colData(cds)$Sample == sample]
  c_cells <- 1:length(colData(cds_sub)$cell)
  c_umis <- sort(colData(cds_sub)$n.umi, decreasing = TRUE)
  
  plots[[sample]] <- ggplot(data.frame(c_cells, c_umis), aes(x = log10(c_cells), y = log10(c_umis))) +
    geom_point(size = 0.5) +
    labs(title = sample, x = "log10(Cell rank)", y = "log10(UMIs)") +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", hjust=0.5))
}
wrap_plots(plots, ncol=4)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Filtering
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Calculate fraction of mitochondrial genes 
mt_genes <- rowData(cds)$gene_short_name[grep("^mt-", rowData((cds))$gene_short_name)]
mt_idx <- rowData((cds))$gene_short_name %in% mt_genes
percent.mt <- Matrix::colSums(counts((cds))[mt_idx, ]) / Matrix::colSums(counts((cds)))
colData(cds)$percent.mt <- percent.mt * 100

# Filter by UMI, scrublet score, and mitochondrial genes
cds <- cds[, colData(cds)$n.umi > 500]
cds <- cds[, colData(cds)$scrublet_score < 0.2]
cds <- cds[, colData(cds)$percent.mt < 20] 

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Save CDS 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
saveRDS(cds,"/Analysis/cds.RDS")
