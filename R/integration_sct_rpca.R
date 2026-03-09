# R/integration_sct_rpca.R
# Donor-aware SCT normalization + RPCA integration (laptop-safe)
# - Forces sequential execution (avoids huge future globals export)
# - Excludes ultra-small donors from integration to stabilize anchors + reduce RAM
# - Uses conservative feature/dim settings from config.R

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(future)
})

#' SCT normalize per donor and integrate with RPCA
#'
#' @param seu QC-filtered Seurat object with donor_id
#' @param params list integration_params from config.R
#'   Required fields:
#'     - nfeatures (int)
#'     - dims_use (integer vector)
#'     - k_anchor (int)
#'     - k_weight (int)
#'     - min_cells_per_donor_for_integration (int)
#'     - umap_seed (int)
#'     - cluster_resolution (numeric)
#'     - sct_vars_to_regress (NULL or character vector)
#' @return integrated Seurat object (DefaultAssay = "integrated")
run_sct_rpca_integration <- function(seu, params) {
  stopifnot(inherits(seu, "Seurat"))
  if (!"donor_id" %in% colnames(seu[[]])) stop("Missing donor_id in metadata.")

  # ---- Force sequential future plan to prevent exporting huge globals ----
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan("sequential")

  # Optional: raise maxSize defensively in case Seurat touches future internals
  old_opt <- getOption("future.globals.maxSize")
  on.exit(options(future.globals.maxSize = old_opt), add = TRUE)
  options(future.globals.maxSize = 8 * 1024^3) # 8 GiB

  # ---- Validate params ----
  required_params <- c(
    "sct_vars_to_regress",
    "nfeatures",
    "dims_use",
    "k_anchor",
    "k_weight",
    "min_cells_per_donor_for_integration",
    "umap_seed",
    "cluster_resolution"
  )
  miss_p <- setdiff(required_params, names(params))
  if (length(miss_p) > 0) stop("integration_params missing: ", paste(miss_p, collapse = ", "))

  # ---- Exclude ultra-small donors for integration stability + memory ----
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

  # ---- SCTransform per donor (memory-safe settings) ----
  seu_list <- lapply(seu_list, function(x) {
    DefaultAssay(x) <- "RNA"

    x <- SCTransform(
      x,
      assay = "RNA",
      vst.flavor = "v2",
      conserve.memory = TRUE,
      return.only.var.genes = TRUE,
      vars.to.regress = params$sct_vars_to_regress,
      verbose = FALSE
    )

    # PCA on SCT assay for RPCA integration
    x <- RunPCA(x, assay = "SCT", verbose = FALSE)
    x
  })

  # ---- Select features + prep ----
  features <- SelectIntegrationFeatures(object.list = seu_list, nfeatures = params$nfeatures)
  seu_list <- PrepSCTIntegration(object.list = seu_list, anchor.features = features, verbose = FALSE)

  # ---- RPCA anchors ----
  anchors <- FindIntegrationAnchors(
    object.list = seu_list,
    normalization.method = "SCT",
    anchor.features = features,
    reduction = "rpca",
    dims = params$dims_use,
    k.anchor = params$k_anchor,
    verbose = FALSE
  )

  # ---- Integrate ----
  integrated <- IntegrateData(
    anchorset = anchors,
    normalization.method = "SCT",
    dims = params$dims_use,
    k.weight = params$k_weight,
    verbose = FALSE
  )

  DefaultAssay(integrated) <- "integrated"

  # ---- Embeddings / neighbors / clustering (for QC/structure only) ----
  integrated <- RunPCA(integrated, npcs = max(params$dims_use), verbose = FALSE)
  integrated <- RunUMAP(integrated, dims = params$dims_use, seed.use = params$umap_seed, verbose = FALSE)
  integrated <- FindNeighbors(integrated, dims = params$dims_use, verbose = FALSE)
  integrated <- FindClusters(integrated, resolution = params$cluster_resolution, verbose = FALSE)

  # Record which donors were included/excluded for integration (auditability)
  integrated@misc$integration_donors_kept <- keep_donors
  integrated@misc$integration_donors_excluded <- drop_donors
  integrated@misc$integration_params <- params

  integrated
}
