library(monocle3)
library(dplyr)
library(ggplot2)
library(tibble)

cds_neu <- readRDS("cds_neutrophils.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# By cluster DEGs for IREA cytokine-induced cell polarization
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

cds_neu <- detect_genes(cds_neu)
expressed_genes <-  rowData(cds_neu)[rowData(cds_neu)$num_cells_expressed >= ncol(cds_neu)*0.01,]$id

cluster_deg_genes.list <- list()

for(this_cluster in unique(colData(cds_neu)$Cluster)) {
  cds_subset <- cds_neu[expressed_genes, ]
  colData(cds_subset)$cluster_compare <- ifelse(colData(cds_subset)$Cluster == this_cluster, this_cluster, "Out")
  colData(cds_subset)$cluster_compare <- factor(colData(cds_subset)$cluster_compare, levels = c("Out", this_cluster))
  
  diff_test <- fit_models(cds = cds_subset, 
                          model_formula_str = "~ cluster_compare",
                          expression_family = "quasipoisson",
                          cores = 1, 
                          verbose = TRUE)
  diff_test <- coefficient_table(diff_test) %>% dplyr::select(-model, -model_summary)
  cluster_deg_genes.list[[this_cluster]] <- diff_test
  
  rm(cds_subset)
  print(paste("Finished this_cluster:", this_cluster))
}
cluster_deg_results <- do.call("rbind", cluster_deg_genes.list)

cluster_deg_results$q_value <- p.adjust(cluster_deg_results$p_value, method = "BH")
cluster_deg_results <- cluster_deg_results %>% filter(grepl(pattern = "cluster_compare", term))
cluster_deg_results_filt <- cluster_deg_results %>% filter(q_value <= 0.05) %>% arrange(desc(normalized_effect))
cluster_deg_results_filt$effect <- ifelse(cluster_deg_results_filt$normalized_effect > 0.05, "Upregulated", "Downregulated") 

# Top 100 upregulated genes
cluster_deg_results_up <- cluster_deg_results_filt %>% filter(effect == "Upregulated")
top_up <- cluster_deg_results_up %>% group_by(term) %>% slice_max(normalized_effect, n = 100) %>% arrange(term, desc(normalized_effect))



