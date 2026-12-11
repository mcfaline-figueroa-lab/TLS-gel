library(monocle3)
library(dplyr)
library(ggplot2)
library(grid)

cds_m <- readRDS("/Analysis/cds_myeloid.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Fit model
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Subset CDS to only keep cluster 3 for day 7 samples
cds_subset <- cds_m[, colData(cds_m)$Cluster == "3" & colData(cds_m)$Condition %in% c("C18D7", "C12D7")]
colData(cds_subset)$Condition <- factor(colData(cds_subset)$Condition, levels = c("C18D7", "C12D7"))

# Get expressed genes
cds_subset <- detect_genes(cds_subset)
expressed_genes <-  rowData(cds_subset)[rowData(cds_subset)$num_cells_expressed >= ncol(cds_subset)*0.01,]$id

# Fit model
mac_diff_test <- fit_models(cds = cds_subset[expressed_genes, colData(cds_subset)$Condition %in% c("C12D7", "C18D7")], 
                            model_formula_str = "~ Condition + Experiment",
                            expression_family = "quasipoisson",
                            cores = 1, 
                            verbose = TRUE)
mac_diff_test <- coefficient_table(mac_diff_test) %>% dplyr::select(-model,-model_summary)

# Adjust p-value
mac_diff_test$q_value <- p.adjust(mac_diff_test$p_value, method = "BH")
mac_diff_test <- mac_diff_test %>% filter(grepl(pattern = "Condition", term))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Volcano Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Filter results
mac_diff_test_plot <- mac_diff_test %>%
  filter(grepl("Condition", term)) %>%
  filter(status == "OK") %>%
  filter(!is.na(q_value), !is.na(normalized_effect)) %>%
  mutate(neg_log10_q = -log10(q_value), plot_color = case_when(normalized_effect >= 0.05 & q_value <= 0.05 ~ "red", normalized_effect <= 0.05 & q_value <= 0.05 ~ "blue", TRUE ~ "grey"))

# Select genes to label in the plot
top_up <- mac_diff_test_plot %>%
  filter(q_value <= 0.05, normalized_effect > 0) %>%
  mutate(rank_score = abs(normalized_effect) * -log10(q_value)) %>%
  arrange(desc(rank_score)) %>%
  slice_head(n = 10)
top_up_NE <- mac_diff_test_plot %>%
  filter(q_value <= 0.05, normalized_effect > 0) %>%
  arrange(desc(normalized_effect)) %>%
  slice_head(n = 10)

top_down <- mac_diff_test_plot %>%
  filter(q_value <= 0.05, normalized_effect < 0) %>%
  mutate(rank_score = abs(normalized_effect) * -log10(q_value)) %>%
  arrange(desc(rank_score)) %>%
  slice_head(n = 10)
top_down_NE <- mac_diff_test_plot %>%
  filter(q_value <= 0.05, normalized_effect < 0) %>%
  arrange(normalized_effect) %>%
  slice_head(n = 10)

top_degs <- bind_rows(top_up, top_down, top_up_NE, top_down_NE) %>% distinct(gene_short_name, .keep_all = TRUE)

# Plot
ggplot(mac_diff_test_plot, aes(x = normalized_effect, y = neg_log10_q)) +
  geom_point(aes(color = plot_color), size = 0.8, show.legend = FALSE) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 2, linewidth = 0.1) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.1) +
  scale_color_manual(values = c("blue","grey", "red")) +
  geom_text_repel(data = top_degs, aes(label = gene_short_name), size = 3.5, max.overlaps = Inf) +
  xlab("Normalized Effect") +
  ylab("-Log10 q-value") +
  ggtitle("Macrophage Cluster 3 DEGs: C12D7 vs C18D7") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5))

