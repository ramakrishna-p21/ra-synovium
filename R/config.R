# R/config.R

project_config <- list(

  # Dataset identity
  geo_accession = "GSE243917",

  # Donors
  n_donors_expected = 12L,
  oa_donor_id = "BRI-1281",

  # Core cell types
  core_cell_types = c("Fibroblast", "Myeloid"),

  # Minimum cells per donor for pseudobulk (initial)
  min_cells_per_donor = 50L,

  # File paths (do not load yet)
  paths = list(
    rna_raw_h5ad = "data/raw/GSE243917_genesXcells_ALL_raw.h5ad",
    metadata_csv = "data/metadata/GSE243917_synovium_RNA_sample_metadata.csv",
    atac_processed_h5ad = "data/raw/GSE243917_ATAC_ALL_CT_processed.h5ad"
  )
)

qc_params <- list(
  min_features = 500,
  min_counts = 1000,
  max_features = 10000,
  max_counts = 60000,
  max_percent_mt = 20
)



# integration_params <- list(
#   method = "lognorm_rpca",     # NEW: choose log-normalization RPCA
#   nfeatures = 2000,
#   dims_use = 1:20,
#   k_anchor = 20,
#   k_weight = 50,
#   min_cells_per_donor_for_integration = 300,
#   umap_seed = 1,
#   cluster_resolution = 0.4"
# )


integration_params <- list(
  method = "harmony",
  nfeatures = 2000,
  dims_use = 1:20,
  umap_seed = 1,
  cluster_resolution = 0.4
)
