# R/integration_lognorm_rpca.R
# Donor-aware LogNormalize + RPCA integration (laptop-safe)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(future)
})

run_lognorm_rpca_integration <- function(seu, params) {
  stopifnot(inherits(seu, "Seurat"))
  if (!"donor_id" %in% colnames(seu[[]])) stop("Missing donor_id in metadata.")

  # ---- Force sequential future plan + raise globals limit inside this function ----
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan("sequential")

  old_opt <- getOption("future.globals.maxSize")
  on.exit(options(future.globals.maxSize = old_opt), add = TRUE)
  options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB (increase if needed)

  # ---- Donor filtering for stability + lower RAM ----
  md <- seu[[]]
  donor_counts <- table(md$donor_id)
  keep_donors <- names(donor_counts)[donor_counts >= params$min_cells_per_donor_for_integration]
  drop_donors <- setdiff(names(donor_counts), keep_donors)

  message("Integration donors kept (>= ", params$min_cells_per_donor_for_integration, " cells): ",
          paste(keep_donors, collapse = ", "))
  if (length(drop_donors) > 0) {
    message("Donors excluded from integration only (too few cells): ",
            paste(drop_donors, collapse = ", "))
  }

  cells_keep <- WhichCells(seu, expression = donor_id %in% keep_donors)
  seu_int <- subset(seu, cells = cells_keep)

  # ---- Split by donor ----
  seu_list <- SplitObject(seu_int, split.by = "donor_id")

  # ---- Normalize + HVG + scale + PCA per donor ----
  seu_list <- lapply(seu_list, function(x) {
    DefaultAssay(x) <- "RNA"
    x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = params$nfeatures, verbose = FALSE)
    x <- ScaleData(x, features = VariableFeatures(x), verbose = FALSE)
    x <- RunPCA(x, features = VariableFeatures(x), verbose = FALSE)
    x
  })

  # ---- Integration features ----
  features <- SelectIntegrationFeatures(object.list = seu_list, nfeatures = params$nfeatures)

  # ---- RPCA anchors + integration ----
  anchors <- FindIntegrationAnchors(
    object.list = seu_list,
    anchor.features = features,
    reduction = "rpca",
    dims = params$dims_use,
    k.anchor = params$k_anchor,
    verbose = FALSE
  )

  integrated <- IntegrateData(
    anchorset = anchors,
    dims = params$dims_use,
    k.weight = params$k_weight,
    verbose = FALSE
  )

  DefaultAssay(integrated) <- "integrated"

  # ---- Embeddings ----
  integrated <- ScaleData(integrated, verbose = FALSE)
  integrated <- RunPCA(integrated, npcs = max(params$dims_use), verbose = FALSE)
  integrated <- RunUMAP(integrated, dims = params$dims_use, seed.use = params$umap_seed, verbose = FALSE)
  integrated <- FindNeighbors(integrated, dims = params$dims_use, verbose = FALSE)
  integrated <- FindClusters(integrated, resolution = params$cluster_resolution, verbose = FALSE)

  # ---- Audit ----
  integrated@misc$integration_method <- "lognorm_rpca"
  integrated@misc$integration_donors_kept <- keep_donors
  integrated@misc$integration_donors_excluded <- drop_donors
  integrated@misc$integration_params <- params

  integrated
}
