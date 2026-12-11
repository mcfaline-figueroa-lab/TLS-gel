library(monocle3)
library(dplyr)
library(ggplot2)
library(tibble)

# Helper functions
source("/helper_functions/dispersions_functions.R")

# Load annotated CDS
cds <- readRDS("/Analysis/cds_annotated.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Neutrophils subsetting
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cds_neu <- cds[,colData(cds)$Cell_type == "Neutrophils"]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Highly variable genes for UMAP
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
disp_table <- estimateDispersionsForCellDataSet(cds_neu, min_cells_detected = 100, removeOutliers = FALSE)
disp_table <- dispersionTable(disp_table) %>% mutate(excess_disp = (dispersion_empirical - dispersion_fit) / dispersion_fit)
disp_table <- tibble(gene_id = disp_table$gene_id,
                     mean_expression = disp_table$mean_expression,
                     excess_disp = disp_table$excess_disp)

unsup_clustering_genes =
  disp_table %>%
  dplyr::arrange(desc(excess_disp)) %>%
  dplyr::slice(1:2000) %>%
  ungroup() %>%
  pull(gene_id) %>%
  unique()

clustering_genes_neutrophils <- unsup_clustering_genes
unique_clustering_genes_neutrophils <- unique(na.omit(as.vector(as.matrix(clustering_genes_neutrophils))))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Processing and clustering
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cds_neu <- detect_genes(cds_neu)
expressed_genes <- rowData(cds_neu)[rowData(cds_neu)$num_cells_expressed >= ncol(cds_neu)*0.01,]$id

# Preprocess
set.seed(50)
cds_neu <- estimate_size_factors(cds_neu)
cds_neu <- preprocess_cds(cds_neu,  num_dim = 35, use_genes = unique_clustering_genes_neutrophils)
cds_neu <- align_cds(cds_neu, alignment_group = "Experiment")
cds_neu <- reduce_dimension(cds_neu, preprocess_method = 'Aligned', umap.min_dist = 0.1, umap.n_neighbors = 30)
cds_neu <- monocle3::cluster_cells(cds_neu, resolution = 0.5e-3, reduction_method = "Aligned")
colData(cds_neu)$Cluster <- monocle3::clusters(cds_neu, reduction_method = "Aligned") 

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# UMAP
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cluster_colors_neutrophils <- c("#FFD1D3", "#FA9498", "#F34B50", "#D92F35", "#A9181D")

plot_cells(cds_neu, color_cells_by = "Cluster", label_cell_groups = FALSE, group_label_size = 5, cell_size = 0.4) +
  theme(legend.position = "right") +
  scale_color_manual(values = cluster_colors_neutrophils) 

plot_cells(cds_neu, color_cells_by = "Cluster", label_cell_groups = FALSE, group_label_size = 5, cell_size = 0.4) +
  theme(legend.position = "right") +
  scale_color_manual(values = cluster_colors_neutrophils) +
  facet_wrap(~Condition)

saveRDS(cds_neu, file = "cds_neutrophils.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Proportions
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Mean proportion of replicates
cds_subset <- cds_neu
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
  scale_fill_manual(values = cluster_colors_neutrophils) 

# Mean ± SEM across samples
ggplot(proportion_summary, aes(x = Condition, y = Mean, fill = Cluster)) +
  geom_col(position = position_dodge(0.9)) +
  geom_point(data = proportion,aes(x = Condition, y = Proportion, group = Cluster), position = position_dodge(width = 0.9), inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = pmax(0, Mean-SEM), ymax = Mean+SEM), position = position_dodge(0.9), width = 0.2) +
  theme_minimal() +
  theme(text = element_text(size = 16), axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = cluster_colors_neutrophils)
