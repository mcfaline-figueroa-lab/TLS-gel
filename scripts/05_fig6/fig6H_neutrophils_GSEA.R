library(monocle3)        # CDS metadata, detect_genes(), fit_models(), coefficient_table()
library(dplyr)           # Filtering, grouping, sorting, and combining tables
library(ggplot2)         # Bar plot, formatting, and ggsave()
library(stringr)         # str_wrap() and str_to_title()
library(msigdbr)         # Retrieve MSigDB gene sets
library(clusterProfiler) # GSEA()

cds_neu <- readRDS("/Analysis/cds_neutrophils.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# DEG Tests
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Subset to keep day 7 samples only 
cds_subset <- cds_neu[, colData(cds_neu)$Condition %in% c("C18D7", "C12D7")]
colData(cds_subset)$Condition <- factor(colData(cds_subset)$Condition, levels = c("C18D7", "C12D7"))

# Use expressed genes for DEGs
cds_subset <- detect_genes(cds_subset)
expressed_genes <-  rowData(cds_subset)[rowData(cds_subset)$num_cells_expressed >= ncol(cds_subset)*0.01,]$id

# Fit model
neu_diff_test <- fit_models(cds = cds_subset[expressed_genes], 
                            model_formula_str = "~ Condition + Experiment",
                            expression_family = "quasipoisson",
                            cores = 1, 
                            verbose = TRUE)
neu_diff_test <- coefficient_table(neu_diff_test) %>% dplyr::select(-model,-model_summary)

neu_diff_test$q_value <- p.adjust(neu_diff_test$p_value, method = "BH")
neu_diff_test <- neu_diff_test %>% filter(grepl(pattern = "Condition", term))

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# GSEA
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Load MSigB C7 Genesets 
msigdb_sets = msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP")
msigdb_t2g = msigdb_sets %>% dplyr::select(gs_name, gene_symbol)

# DEGs
ranked_genes = neu_diff_test %>%
  filter(!is.na(gene_short_name), !is.na(normalized_effect)) %>%
  group_by(gene_short_name) %>%
  slice_max(order_by = abs(normalized_effect), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(normalized_effect)) %>%
  dplyr::select(gene_short_name, normalized_effect)

gene_list = ranked_genes$normalized_effect
names(gene_list) = ranked_genes$gene_short_name

gene_list = sort(gene_list, decreasing = TRUE)

# Run GSEA
gsea_results = GSEA(geneList = gene_list, 
                    TERM2GENE = msigdb_t2g,
                    pvalueCutoff = 0.05,
                    pAdjustMethod = "BH",
                    minGSSize = 10,
                    maxGSSize = 500,
                    verbose = TRUE)
gsea_df = as.data.frame(gsea_results)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
gsea_df = as.data.frame(gsea_results)

top_up = gsea_df %>% filter(NES > 0) %>% arrange(desc(NES)) %>% filter(!grepl("ADENYLATE", ID)) %>% slice_head(n = 15) %>% mutate(direction = "Up")
top_down = gsea_df %>% filter(NES < 0) %>% arrange(NES) %>% slice_head(n = 5) %>% mutate(direction = "Down")
top_gsea = bind_rows(top_up, top_down) %>% mutate(label = str_wrap(str_to_title(gsub("_", " ", Description)), width = 35), label = reorder(label, NES))

ggplot(top_gsea, aes(x = NES, y = label, fill = p.adjust)) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_gradient(low = "#A9181D", high = "#FFD1D3") +
  theme_classic() +
  labs(title = "Neutrophils C5 MSigDB GSEA", x = "NES", y = NULL, fill = "adjusted p-value") +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 12), plot.title = element_text(size = 12))


