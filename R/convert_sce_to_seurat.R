# R/convert_sce_to_seurat.R

convert_sce_to_seurat_counts <- function(sce) {
  # Use X assay as counts
  x <- SummarizedExperiment::assay(sce, "X")

  # Ensure sparse matrix where possible (Seurat likes dgCMatrix)
  if (!inherits(x, "dgCMatrix")) {
    x <- as(x, "dgCMatrix")
  }

  seu <- Seurat::CreateSeuratObject(
    counts = x,
    project = "GSE243917_RA_synovium"
  )

  # Transfer colData (metadata) verbatim
  md <- as.data.frame(SummarizedExperiment::colData(sce))
  md <- md[match(colnames(seu), rownames(md)), , drop = FALSE]
  seu <- Seurat::AddMetaData(seu, metadata = md)

  seu
}
