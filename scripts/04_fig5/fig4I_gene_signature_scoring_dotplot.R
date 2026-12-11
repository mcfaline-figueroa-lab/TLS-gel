library(monocle3) 
library(dplyr)  
library(ggplot2)

# Helper functions
source("/helper_functions/calculate_aggreg_expression.R")
source("/helper_functions/cell_cycle.R")
cc.genes = readRDS("/helper_functions/cc.genes.RDS")
cc.genes.mouse = readRDS("/helper_functions/cc.genes.mouse.RDS")

cds <- readRDS("cds_tls_annotated.RDS")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Signatures
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

signatures <- list(
  motility = c("Rac2","Dock2","Dock8","Coro1a","Was","Wipf1","Arpc1b","Arpc2","Arpc3","Itgb2","Itgal","Itgam","Itga4","Ccr7","Cxcr4","Cxcr3","Ccr2","Ccr5","Cx3cr1","S1pr1","Cd44","Sell","Msn","Ezr","Vcl","Ptk2","Pxn"),
  tls_induction = c("Ltb","Ltbr","Tnfsf14","Relb","Nfkb2","Traf3","Traf6","Icam1","Vcam1", "Ccl19", "Ccl21a", "Cxcl13", "Cxcr5", "Sell", "Lamp3","Cxcl12"),
  tls_neogenesis_cytokines = c("Il4","Il6","Il4","Il7","Il13","Il17a","Il21","Il22","Il23a","Il1b","Il36g","Tnf","Tnfsf14","Tnfsf13","Ifnb1"),
  lymphoid_migration_signature = c("Ccr7","Sell","S1pr1","Klf2","Cxcr4","Cxcr5","S1pr2","Itgal","Itgb2","Itga4","Itgb1","Dock2","Gnai2","Rac1","Pik3cd","Pik3cg"),
  lymphoid_homing = c("Ccr7", "Ccl19", "Cxcl13", "Cxcl11", "Cxcl10", "Cd83", "Lamp3", "Ido1", "Ido2", "Enpp2", "Nr4a3", "Chst7", "Chst3", "Adam19", "Map3k13", "Runx2", "Plcl1", "Spats2l", "Ifit2", "Rsad2"),
  proliferation = unique(unlist(cc.genes.mouse)),
  #germinal_center = c("Cd19","Ms4a1","Cd79a","Cd79b","Bcl6","Aicda","Rgs13", "Pax5", "Ung", "Icosl", "Cr2", "Mybl1", "Nuggc", "Rassf6", "Ell3"),
  germinal_center = c("Cd19","Ms4a1","Cd79a","Cd79b","Bcl6","Aicda","Rgs13", "Fas", "Pax5", "Ung", "Icosl", "Cxcr4"),
  antigen_presentation = c("H2-Aa","H2-Ab1","H2-Eb1","Cd74","H2-DMa","H2-DMb1","Ciita","Cd80","Cd86","Cd40", "Icosl", "Icam1", "Tnfsf9")
)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Aggregate score
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

gene_set_score.list <- list()
for(gene_set in names(signatures)){
  gene_set_score.list[[gene_set]] <- data.frame(cell = colnames(cds), Signature = rep(gene_set, ncol(cds)), Score = calculate_aggregate_expression_score(cds, signature_genes = signatures[[gene_set]], from_id = FALSE))
}

gene_set_scores <- do.call("rbind", gene_set_score.list)
colData(cds)$cell<- colnames(cds)
gene_set_scores <- left_join(gene_set_scores, colData(cds) %>% as.data.frame(), by = "cell")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# GLM
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

treatments <- sort(unique(as.character(gene_set_scores$Condition))) 
sig_names  <- sort(unique(as.character(gene_set_scores$Signature)))
cell_types <- sort(unique(as.character(gene_set_scores$Cell_type)))

# Set comparison
cond_pair <- c("C18D14", "C12D14") 

# Fit
gene_set_score_diff_test.list <- list()
for (cell_type in cell_types) {
  
  gene_set_score_diff_test.list[[cell_type]] <- list()
  
  for (gene_set in sig_names) {
    
    score_df_subset <- gene_set_scores %>%
      filter(Subtype == cell_type, Condition %in% cond_pair, Signature == gene_set) %>%
      mutate(Condition = factor(as.character(Condition), levels = cond_pair))
    
    diff_test_results <- speedglm::speedglm(Score ~ Condition + Experiment, data = score_df_subset)
    diff_test_results  <- broom::tidy(diff_test_results)
    diff_test_results <- diff_test_results[diff_test_results$term != "(Intercept)", , drop = FALSE]
    
    gene_set_score_diff_test.list[[cell_type]][[gene_set]] <-
      data.frame(Subtype = cell_type,
                 Signature = gene_set,
                 contrast = paste(cond_pair[2], "vs", cond_pair[1]),
                 term = diff_test_results$term,
                 beta = diff_test_results$estimate,
                 p_value = diff_test_results$p.value,
                 ref = sum(score_df_subset$Condition == cond_pair[1]),
                 test = sum(score_df_subset$Condition == cond_pair[2]))
  }
  
  message("Finished ", cell_type)
}
res <- gene_set_score_diff_test.list

for (ct in names(res)) {
  res[[ct]] <- do.call(rbind, res[[ct]][!sapply(res[[ct]], is.null)])
  res[[ct]]$q_value <- p.adjust(res[[ct]]$p_value, method = "BH")
}

gene_set_score_diff_test_results <- do.call(rbind, res)

# Save
write.csv(gene_set_score_diff_test_results, file = "gene_set_score_diff_test_results.csv")

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Dotplot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

plot_df <- gene_set_score_diff_test_results %>%
  filter(term == paste0("Condition", cond_pair[2]), beta > 0, q_value < 0.1,
         Subtype %in% rownames(mat_t)) %>%
  mutate(Subtype = factor(Subtype, levels = rev(rownames(mat_t))))

ggplot(plot_df, aes(x = Signature, y = Subtype, size = beta, color = q_value)) +
  geom_point() +
  scale_size_continuous(range = c(2, 9), breaks = c(0.1, 0.25, 0.5, 0.75, 1.0, 1.25), name = "Beta") +
  scale_color_gradient(low = "black", high = "white", limits = c(0, 0.1), name = "BH-adjusted p") +
  labs(x = "Program", y = "Cell type", title = paste(cond_pair[2], "vs", cond_pair[1])) +
  theme_classic() +
  theme(text = element_text(size = 12),
        axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12),
        plot.title = element_text(hjust = 0.5),
        panel.grid.major = element_line(color = "grey85", linewidth = 0.5),
        panel.grid.minor = element_blank()) +
  scale_y_discrete(drop = FALSE) +
  scale_x_discrete(labels = c(
    motility = "Motility",
    tls_induction = "TLS induction",
    tls_neogenesis_cytokines = "TLS induction cytokines",
    lymphoid_migration_signature = "Lymphoid migration",
    lymphoid_homing = "Lymphoid homing",
    proliferation = "Cell proliferation",
    antigen_presentation = "Antigen presentation",
    germinal_center = "Germinal center function"))


