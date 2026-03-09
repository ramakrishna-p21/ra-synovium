# R/qc_metrics.R
suppressPackageStartupMessages({
  library(Seurat)
})

#' Add percent.mt computed from counts layer (Seurat v5)
#' @param seu Seurat object with RNA assay
#' @param assay assay name (default RNA)
#' @param mt_pattern regex for mitochondrial genes (default ^MT-)
#' @param out_col metadata column name to store mt percentage
#' @return Seurat object with percent.mt column
add_percent_mt <- function(
  seu,
  assay = "RNA",
  mt_pattern = "^MT-",
  out_col = "percent.mt"
) {
  stopifnot(inherits(seu, "Seurat"))
  DefaultAssay(seu) <- assay

  # Ensure counts layer exists
  counts <- GetAssayData(seu, assay = assay, layer = "counts")
  if (is.null(counts)) stop("Counts layer not found for assay ", assay)

  # Identify MT genes
  mt_genes <- grep(mt_pattern, rownames(counts), value = TRUE)
  if (length(mt_genes) == 0) {
    warning("No mitochondrial genes matched pattern ", mt_pattern, ". Setting ", out_col, " = 0.")
    seu[[out_col]] <- 0
    return(seu)
  }

  # Compute percent.mt using Seurat's PercentageFeatureSet (works with v5)
  seu[[out_col]] <- PercentageFeatureSet(seu, features = mt_genes, assay = assay)

  return(seu)
}
