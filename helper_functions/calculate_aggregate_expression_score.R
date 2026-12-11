calculate_aggregate_expression_score <- function(cds, signature_genes, from_id = FALSE) {
  
  if(from_id == TRUE){
    cds_subset = cds[rowData(cds)$id %in% signature_genes,]
  }
  else(cds_subset = cds[rowData(cds)$gene_short_name %in% signature_genes,])
  aggregate_signature_expression = assay(cds_subset)
  aggregate_signature_expression = t(t(aggregate_signature_expression) / colData(cds_subset)$Size_Factor)
  aggregate_signature_expression = Matrix::colSums(aggregate_signature_expression)
  signature_score = log(aggregate_signature_expression+1) }

  
