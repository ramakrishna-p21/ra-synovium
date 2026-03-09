# R/integration_harmony.R
# Donor-aware integration using HarmonyMatrix (stable in your environment)
# - Removes deprecated HarmonyMatrix parameters (do_pca / npcs)
# - Pins UMAP implementation to uwot+cosine for reproducibility
# - Runs sequentially (laptop-safe)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(harmony)
  library(future)
})

run_harmony_integration <- function(seu, params) {
  stopifnot(inherits(seu, "Seurat"))
  if (!"donor_id" %in% colnames(seu[[]])) stop("Missing donor_id in metadata.")

  # Force sequential execution (avoid future exporting)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan("sequential")

  DefaultAssay(seu) <- "RNA"

  # Log-normalize workflow (lighter than SCT)
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = params$nfeatures, verbose = FALSE)

  # Scale only variable features (RAM-friendly)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)

  # PCA on variable features
  seu <- RunPCA(
    seu,
    features = VariableFeatures(seu),
    npcs = max(params$dims_use),
    verbose = FALSE
  )

  # ---- Harmony correction on PCA embeddings by donor ----
  pca_mat <- Embeddings(seu, reduction = "pca")[, params$dims_use, drop = FALSE]
  meta_df <- seu[[]]
  meta_df$donor_id <- as.character(meta_df$donor_id)

  # NOTE: HarmonyMatrix is deprecated in newer harmony, but it is the only
  # stable entry point in your environment (RunHarmony wrapper caused arg-match errors).
  # We call it WITHOUT deprecated args (do_pca / npcs).
  harmony_mat <- harmony::HarmonyMatrix(
    data_mat  = pca_mat,
    meta_data = meta_df,
    vars_use  = "donor_id"
  )

  # Store as a Seurat reduction named "harmony"
  seu[["harmony"]] <- CreateDimReducObject(
    embeddings = harmony_mat,
    key = "harmony_",
    assay = DefaultAssay(seu)
  )

  # Downstream using harmony reduction
  # Pin UMAP backend + metric for reproducibility and to avoid default-change warnings
  dims_h <- seq_len(ncol(harmony_mat))

  seu <- RunUMAP(
    seu,
    reduction = "harmony",
    dims = dims_h,
    umap.method = "uwot",
    metric = "cosine",
    seed.use = params$umap_seed,
    verbose = FALSE
  )
  seu <- FindNeighbors(seu, reduction = "harmony", dims = dims_h, verbose = FALSE)
  seu <- FindClusters(seu, resolution = params$cluster_resolution, verbose = FALSE)

  # Audit
  seu@misc$integration_method <- "harmony_matrix"
  seu@misc$integration_params <- params

  seu
}
