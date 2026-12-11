library(monocle3)
library(dplyr)
library(ggplot2)
library(tibble)

# Helper functions
source("/helper_functions/dispersions_functions.R")

# Load annotated CDS
cds <- readRDS("/Analysis/cds_annotated.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Macrophages and DCs subsetting
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cds_m <- cds[,colData(cds)$Cell_type %in% c("Macrophages", "cDCs", "pDCs")]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Highly variable genes for UMAP
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
clustering_genes.list <- list()
for(cond in unique(colData(cds_m)$Condition)) {
  
  disp_table <- estimateDispersionsForCellDataSet(cds_m[,colData(cds_m)$Condition == cond], min_cells_detected = 100, removeOutliers = FALSE)
  disp_table <- dispersionTable(disp_table) %>% mutate(excess_disp = (dispersion_empirical - dispersion_fit) / dispersion_fit)
  disp_table <- tibble(gene_id = disp_table$gene_id,
                       mean_expression = disp_table$mean_expression,
                       excess_disp = disp_table$excess_disp)
  
  unsup_clustering_genes =
    disp_table %>%
    dplyr::arrange(desc(excess_disp)) %>%
    dplyr::slice(1:700) %>%
    ungroup() %>%
    pull(gene_id) %>%
    unique()
  
  clustering_genes.list[[cond]] <- unsup_clustering_genes
}
clustering_genes_myeloid <- do.call("cbind", clustering_genes.list)
unique_clustering_genes_myeloid <- unname(unique(na.omit(as.vector(as.matrix(clustering_genes_myeloid)))))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Processing and clustering
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cds_m <- detect_genes(cds_m)
expressed_genes <- rowData(cds_m)[rowData(cds_m)$num_cells_expressed >= ncol(cds_m)*0.01,]$id

# Preprocess
set.seed(50)
cds_m <- estimate_size_factors(cds_m)
cds_m <- preprocess_cds(cds_m, num_dim = 35, use_genes = unique_clustering_genes_myeloid)
cds_m <- align_cds(cds_m, alignment_group = "Experiment")
cds_m <- reduce_dimension(cds_m, preprocess_method = 'Aligned', umap.min_dist = 0.1, umap.n_neighbors = 30)
cds_m <- monocle3::cluster_cells(cds_m, resolution = 2e-4, reduction_method = "Aligned") # 3e-4
colData(cds_m)$Cluster <- monocle3::clusters(cds_m, reduction_method = "Aligned") 

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# UMAP
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cluster_colors_myeloid <- c("#A63F00", "#D95F02", "#FF7F00", "#FFA23A", "#8659A9", "#FFC875", "#BFA4D2", "#FFE0AD", "#FFF1DE")

plot_cells(cds_m, color_cells_by = "Cluster", label_cell_groups = TRUE, group_label_size = 5, cell_size = 0.25) +
  theme(legend.position = "right") +
  scale_color_manual(values = cluster_colors_myeloid) 

plot_cells(cds_m, color_cells_by = "Cluster", label_cell_groups = FALSE, group_label_size = 5, cell_size = 0.25) +
  theme(legend.position = "right") +
  facet_wrap(~Condition) +
  scale_color_manual(values = cluster_colors_myeloid)

saveRDS(cds_m,"cds_myeloid.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Proportions
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Mean proportion of replicates
cds_subset <- cds_m
n_cells <- as.data.frame(table(Cluster = colData(cds_subset)$Cluster, Sample = colData(cds_subset)$Sample_gelpool))

proportion <- n_cells %>%
  dplyr::group_by(Sample) %>%
  dplyr::mutate(Proportion = Freq / sum(Freq)) %>%
  dplyr::ungroup()

proportion$Condition <- ifelse(grepl("^C12D7", proportion$Sample), "C12D7",
                               ifelse(grepl("^C18D7", proportion$Sample), "C18D7",
                                      ifelse(grepl("^C12D14", proportion$Sample), "C12D14", "C18D14")))

proportion$Condition <- factor(proportion$Condition, levels = c("C12D7", "C18D7", "C12D14", "C18D14"))

proportion_summary <- proportion %>%
  dplyr::group_by(Condition, Cluster) %>%
  dplyr::summarise(Mean = mean(Proportion, na.rm = TRUE), SEM = sd(Proportion, na.rm = TRUE) / sqrt(dplyr::n()), .groups = "drop") %>%
  mutate(Mean_percent = Mean * 100, SEM_percent = SEM * 100)

# Stacked bar plot with aggregated proportion
ggplot(proportion_summary, aes(x = Condition, y = Mean, fill = Cluster)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_minimal() +
  theme(text = element_text(size = 16), axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = cluster_colors_myeloid) 

# Mean ± SEM across samples
ggplot(proportion_summary, aes(x = Condition, y = Mean, fill = Cluster)) +
  geom_col(position = position_dodge(0.9)) +
  geom_point(data = proportion,aes(x = Condition, y = Proportion, group = Cluster), position = position_dodge(width = 0.9), inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = pmax(0, Mean-SEM), ymax = Mean+SEM), position = position_dodge(0.9), width = 0.2) +
  theme_minimal() +
  theme(text = element_text(size = 16), axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = cluster_colors_myeloid)

