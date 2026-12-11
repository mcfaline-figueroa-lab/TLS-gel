library(monocle3) 
library(dplyr)
library(ggplot2)  
library(purrr)  
library(tibble)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Load CDS 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cds_m <- readRDS("/Analysis/cds_myeloid.RDS")

# Subset to only clusters of interest (macrophage and cDC clusters)
cds_sub <- cds_m[, colData(cds_m)$Cluster %in% c("1", "2", "3", "4", "5", "6", "8", "9")]

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Make CIPs table 
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# The CIP.csv was downloaded from https://www.biorxiv.org/content/10.64898/2025.12.12.693897v1.supplementary-material and corresponds to table 12.CIP_gene_associations1
cip <- read.csv('/Analysis/Scripts/CIP.csv')
cip <- cip %>% as.data.frame()

# Get top 75 genes per CIP
cip_sig.list <- list()
for (p in setdiff(colnames(cip), "gene")) {
  cip_sig.list[[p]] <- cip$gene[order(cip[[p]], decreasing = TRUE)][1:75]
}
cip_sig <- bind_rows(cip_sig.list, .id = "program")

signatures <- cip_sig.list

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Convert human genes to mouse orthologs
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Get all unique human genes across all signatures
human_genes <- unique(unlist(signatures))
human_symbols <- human_genes[!grepl("^ENSG", human_genes)]
human_ensg <- human_genes[grepl("^ENSG", human_genes)]

# Map symbols
orth_symbols <- babelgene::orthologs(genes = human_symbols, species = "mouse", human = TRUE) %>%
  dplyr::select(human_gene = human_symbol, mouse_gene = symbol) %>%
  distinct()

# Map ID
orth_ensg <- babelgene::orthologs(genes = human_ensg, species = "mouse", human = TRUE) %>%
  dplyr::select(human_gene = human_ensembl, mouse_gene = symbol) %>%
  distinct()

orth <- bind_rows(orth_symbols, orth_ensg) %>%
  filter(!is.na(mouse_gene), mouse_gene != "") %>%
  distinct()

signatures_mouse <- lapply(signatures, function(g) {
  orth %>% filter(human_gene %in% g) %>% pull(mouse_gene) %>% unique()
})

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Filter and annotate signatures
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Remove lymphocyte signatures to only keep myeloid signatures
signatures_mouse <- signatures_mouse[!names(signatures_mouse) %in% c("CE.09.CellActive.2", "CE.08.NK.Immuno", "CE.04.LymphoAdhesion", "CE.06.EffectorTraffic",
                                                                     "CS.05.ImmuneReg.1", "GR.03.ImmuneReg.2", "PD.08.BcellProlif", "PD.04.BcellReg", 
                                                                     "PD.05.BcellAct", "PD.11.BcellSignal", "PD.01.CellCycle", "PD.12.ImmuneProlif", "CE.02.CellActive.1", 
                                                                     "IT.02.IonChannel")]

signatures_mouse_df <- imap_dfr(signatures_mouse, ~ tibble(program = .y, gene = .x))

# Broad category annotations 
program_categories <- tibble(
  prefix = c("CS","IT","CE","II","FC","TR","ES","PD","SN","GR","MD"),
  broad_category = c("Chemokine\nsignaling",
                     "Ion channel\n& transport",
                     "Cytotoxic\neffector function",
                     "Innate immunity\n& inflammation",
                     "Fc, scavenger\n& complement receptors",
                     "Tissue repair\n& inflammation resolution",
                     "ER, oxidative &\nmetabolic stress response",
                     "Proliferation,\ndifferentiation,\ndevelopment",
                     "Synaptic &\nneural signaling",
                     "Gene expression \n& regulation",
                     "Membrane dynamics,\nadhesion & ECM remodeling")
)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# DEGs by cluster
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Downsample to 1000 cells per cluster 
set.seed(1)
cells_keep <- colData(cds_sub) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell_id") %>%
  group_by(Cluster, Condition, Sample_gelpool) %>%
  group_modify(~ slice_sample(.x, n = min(2000, nrow(.x)))) %>%
  ungroup() %>%
  pull(cell_id)

cds_sub <- cds_sub[, cells_keep]

# Only keep expressed genes
cds_sub <- detect_genes(cds_sub)
expressed_genes <-  rowData(cds_sub)[rowData(cds_sub)$num_cells_expressed >= ncol(cds_sub)*0.05,]$id

cluster_deg_genes.list <- list()

for(this_cluster in unique(colData(cds_sub)$Cluster)) {
  cds_subset <- cds_sub[expressed_genes, ]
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
}
cluster_deg_results <- do.call("rbind", cluster_deg_genes.list)

# Adjust p-value 
cluster_deg_results$q_value <- p.adjust(cluster_deg_results$p_value, method = "BH")
cluster_deg_results <- cluster_deg_results %>% filter(grepl(pattern = "cluster_compare", term))
cluster_deg_results_filt <- cluster_deg_results %>% filter(q_value < 0.05, normalized_effect > 0.5)

# Keep top 100 upregulated DEGs per cluster
cluster_deg_results_filt_top100 <- cluster_deg_results_filt %>%
  arrange(desc(normalized_effect)) %>%
  group_by(term) %>%
  slice_head(n = 100)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Hypergeometric test
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

gene_universe <- rowData(cds_sub[expressed_genes, ])$gene_short_name #all genes tested in differential expression test
gene_sets <- signatures_mouse
cluster_deg_results <- cluster_deg_results_filt_top100

# Test
hypergeom_results <- imap_dfr(split(cluster_deg_results, cluster_deg_results$term), function(deg_df, this_cluster) {
  
  query_genes <- unique(deg_df$gene_short_name[deg_df$q_value < 0.05 & deg_df$normalized_effect > 0.25])
  
  imap_dfr(signatures_mouse, function(program_genes, program_name) {
    program_genes <- intersect(program_genes, gene_universe)
    query_genes <- intersect(query_genes, gene_universe)
    k <- length(intersect(query_genes, program_genes))
    
    tibble(term = this_cluster,
           program = program_name,
           overlap = k,
           query_size = length(query_genes),
           program_size = length(program_genes),
           p_value = phyper(k - 1, length(program_genes), length(gene_universe) - length(program_genes), length(query_genes), lower.tail = FALSE),
           overlap_genes = paste(intersect(query_genes, program_genes), collapse = ";"))
  }) %>% mutate(q_value = p.adjust(p_value, method = "BH"), cluster = stringr::str_extract(term, "\\d+"))
})

# Filter CIP results to only keep significant mappings
hypergeom_results_filt <-  hypergeom_results %>% 
  filter(q_value < 0.05) %>%
  group_by(program) %>%
  mutate(overlap_norm = overlap/program_size) %>%
  ungroup() %>%
  mutate(log10q_value = -log10(q_value)) 

# Top 10 CIPs per cluster
hypergeom_results_filt <- hypergeom_results_filt %>%
  group_by(term) %>%
  arrange(desc(overlap_norm), .by_group = TRUE) %>%
  slice_head(n = 10)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plot
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

# Simplify nomenclature for plotting
program_labels <- tibble(
  program = c("TR.04.AntiInflam.2", "II.11.InnateActive", "II.20.MyeloidMetab", "II.21.InnateMigration",
              "II.28.APCPriming", "II.06.AntiInflam.1", "II.29.MyeloidLipid", "II.05.ViralResponse",
              "II.07.InnateInflam", "II.08.ActivationTraffic", "II.12.StressResponse", "II.17.MonoActive.3",
              "II.19.MonoStress", "II.04.MyeloidActive", "II.23.cDC.Suppress", "FC.07.Phagocytosis",
              "FC.02.PhagocyteComp", "FC.06.ImmuneMod", "CS.03.MixedCytokine", "CS.07.LymphoidHoming",
              "CS.09.ECM", "CS.06.Inflammatory", "CS.01.Recruitment.1", "CS.10.Metabolic",
              "ES.01.OxidativeStress", "CE.02.CellActive.1", "SN.02.SynapticAdhesion", "SN.04.NeuralComm",
              "MD.08.TissueRemodel", "MD.06.IntegrinSignal", "IT.02.IonChannel"),
  program_label = c("Anti-inflamm./efferocytosis", "Innate activation", "Myeloid metabolism", "Innate migration",
                    "APC priming", "Anti-inflamm. phagocytes", "Myeloid lipid", "Antiviral Response",
                    "Inflammatory IFN", "Activation traffic", "Stress response", "IL1/TNF mono. activation",
                    "Monocyte stress", "Myeloid activation", "APC suppression", "Phagocytosis",
                    "Phagocyte complement", "Immunoreg. remodeling", "Mixed cytokine", "Lymphoid homing",
                    "ECM interaction", "Inflammatory", "IFN recruitment", "IFN metabolism",
                    "Oxidative stress", "T/ILC effector", "Homing adhesion", "Neural communication",
                    "Tissue remodeling", "Integrin signaling", "Ion transport")
)

# Make data frame for plotting
plot_df <- hypergeom_results_filt %>%
  mutate(prefix = sub("\\..*", "", program)) %>%
  left_join(program_categories, by = "prefix") %>%
  left_join(program_labels, by = "program") %>%
  mutate(program_label = ifelse(is.na(program_label), as.character(program), program_label)) %>%
  arrange(prefix, program) %>%
  mutate(program_label = factor(program_label, levels = rev(unique(program_label))),
         broad_category = factor(broad_category, levels = rev(unique(broad_category))),
         cluster = factor(cluster, levels = sort(unique(as.numeric(cluster)))))

# Keep only clusters of interest
plot_df <- plot_df %>% filter(cluster %in% c("1", "2", "3", "4", "6", "8", "9"))

# Dot plot
ggplot(plot_df, aes(x = cluster, y = program_label, size = overlap_norm, color = log10q_value)) +
  geom_point() +
  facet_grid(broad_category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_size_continuous(name = "Percent Overlap", range = c(1, 5)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, size = 9, lineheight = 0.8),
        axis.title.y = element_blank()) +
  scale_color_gradient(low = "#A63F00", high = "#FFE0AD", name = "-log10 q-value") 


