library(Seurat)   
library(SoupX)    
library(monocle3) 
library(Matrix)
library(SummarizedExperiment)

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Load matrices and run SoupX
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

base_path <- "Analysis/Raw files/"
samples <- c("C12D7_S1", "C12D7_S2", "C12D7_S3", "C12D7_S4", "C18D7_S1", "C18D7_S2", "C18D7_S3", "C18D7_S4", "C12D14_S1", "C12D14_S2", "C12D14_S3", "C12D14_S4", "C18D14_S1", "C18D14_S2", "C18D14_S3", "C18D14_S4")

for(file in samples) {
  # Load matrices
  sample_path <- file.path(base_path, file)
  raw_mat <- Read10X_h5(file.path(sample_path, "sample_raw_feature_bc_matrix.h5"), use.names = T)
  filt_mat <- Read10X_h5(file.path(sample_path, "sample_filtered_feature_bc_matrix.h5"), use.names = T)
  features <- read.delim(gzfile(file.path(sample_path, "features.tsv.gz")), header = FALSE)
  
  # Create seurat object and soupx channel
  srat <- CreateSeuratObject(counts = filt_mat)
  soup.channel <- SoupChannel(raw_mat, filt_mat)
  
  # Reduce dimensions and cluster
  srat <- SCTransform(srat, verbose = F)
  srat <- RunPCA(srat, verbose = F)
  srat <- RunUMAP(srat, dims = 1:30, verbose = F)
  srat <- FindNeighbors(srat, dims = 1:30, verbose = F)
  srat <- FindClusters(srat, verbose = T)
  
  # Score clustering metadata
  meta <- srat@meta.data
  umap <- srat@reductions$umap@cell.embeddings
  soup.channel <- setClusters(soup.channel, setNames(meta$seurat_clusters, rownames(meta)))
  soup.channel <- setDR(soup.channel, umap)
  
  # Run SoupX 
  soup.channel <- autoEstCont(soup.channel)
  out <- adjustCounts(soup.channel, roundToInt = T)
  
  # Make sure colnames and rownames match
  all(colnames(out) == colnames(filt_mat))
  all(rownames(out) == rownames(filt_mat))
  
  # Make and save CDS
  gene_meta <- data.frame(gene_short_name = rownames(out), row.names = rownames(out))
  cell_meta <- meta[colnames(out), , drop = FALSE]
  all(rownames(cell_meta) == colnames(out)) 
  
  cds <- new_cell_data_set(expression_data = out, cell_metadata = cell_meta, gene_metadata = gene_meta)
  
  # Fix colData()
  colData(cds)$n.umi <- colData(cds)$nCount_RNA
  colData(cds)$cell <- rownames(colData(cds))
  colData(cds) <- colData(cds)[, !colnames(colData(cds)) %in% c("orig.ident", "nCount_RNA", "nFeature_RNA", "nCount_SCT", "nFeature_SCT", "SCT_snn_res.0.8", "seurat_clusters")]
  
  # Fix rowData()
  rowData(cds)$id <- features$V1
  rownames(cds) <- rowData(cds)$id
  
  assign(paste0("cds_soupx_", file), cds)
}

#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Save SoupX matrices
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

setwd('/Analysis/SoupX')

cds_list <- list(C12D7_S1 = cds_soupx_C12D7_S1, C12D7_S2 = cds_soupx_C12D7_S2, C12D7_S3 = cds_soupx_C12D7_S3, C12D7_S4 = cds_soupx_C12D7_S4, 
                 C18D7_S1 = cds_soupx_C18D7_S1, C18D7_S2 = cds_soupx_C18D7_S2, C18D7_S3 = cds_soupx_C18D7_S3, C18D7_S4 = cds_soupx_C18D7_S4, 
                 C12D14_S1 = cds_soupx_C12D14_S1, C12D14_S2 = cds_soupx_C12D14_S2, C12D14_S3 = cds_soupx_C12D14_S3, C12D14_S4 = cds_soupx_C12D14_S4, 
                 C18D14_S1 = cds_soupx_C18D14_S1, C18D14_S2 = cds_soupx_C18D14_S2, C18D14_S3 = cds_soupx_C18D14_S3, C18D14_S4 = cds_soupx_C18D14_S4)

for (cds_name in names(cds_list)) {
  cds <- cds_list[[cds_name]]
  counts_mat <- counts(cds)
  Matrix::writeMM(counts_mat, paste0(cds_name, "_matrix.mtx"))
  
  # Metadata
  cell_metadata <- as.data.frame(colData(cds))
  gene_metadata <- as.data.frame(rowData(cds))
  write.csv(cell_metadata, paste0(cds_name, "_barcodes.csv"))
  write.csv(gene_metadata, paste0(cds_name, "_features.csv"))
}