library(targets)
library(tarchetypes)

tar_option_set(
  packages = c(
    "Seurat", "SeuratObject", "Matrix", "zellkonverter", "SingleCellExperiment",
    "SummarizedExperiment", "S4Vectors", "HDF5Array", "dplyr", "stringr",
    "ggplot2", "patchwork", "tidyr", "rlang", "future"
  ),
  error = "continue"
)

source("R/config.R")
source("R/assertions.R")
source("R/ingest_rna_h5ad.R")
source("R/validate_rna_import.R")
source("R/convert_sce_to_seurat.R")
source("R/celltype_labels.R")
source("R/qc_metrics.R")
source("R/qc_tables.R")
source("R/qc_plots.R")
source("R/qc_filtering.R")
source("R/integration_harmony.R")
source("R/integration_plots.R")


list(
  tar_target(
    project_config_checked,
    {
      assert_that(project_config$n_donors_expected == 12L,
                  "Expected 12 donors (11 RA + 1 OA).")
      assert_that(project_config$oa_donor_id == "BRI-1281",
                  "OA donor ID must be BRI-1281.")
      project_config
    }
  ),

  # Create on-disk HDF5-backed SCE bundle
  tar_target(
    rna_hdf5se_dir,
    {
      ingest_rna_h5ad_to_hdf5se(
        h5ad_path = project_config_checked$paths$rna_raw_h5ad,
        metadata_csv_path = project_config_checked$paths$metadata_csv,
        out_dir = "objects/rna_raw_hdf5se"
      )
    },
    format = "file"
  ),

  # Load the persisted object
  tar_target(
    rna_sce_raw,
    {
      HDF5Array::loadHDF5SummarizedExperiment(rna_hdf5se_dir)
    }
  ),

  tar_target(
    rna_import_validated,
    validate_rna_sce(rna_sce_raw, project_config_checked)
  ),

  tar_target(
    donor_cell_counts_raw,
    {
      cd <- as.data.frame(SummarizedExperiment::colData(rna_sce_raw))
      tab <- as.data.frame(table(cd$donor_id, cd$ct), stringsAsFactors = FALSE)
      names(tab) <- c("donor_id", "ct", "n_cells")
      dir.create("tables", showWarnings = FALSE, recursive = TRUE)
      write.csv(tab, "tables/donor_cell_counts_raw.csv", row.names = FALSE)
      "tables/donor_cell_counts_raw.csv"
    },
    format = "file"
  ),

  tar_target(
    seurat_raw,
    {
      seu <- convert_sce_to_seurat_counts(rna_sce_raw)

      # Quality gates: counts should be integer-like
      stopifnot("RNA" %in% names(seu@assays))
      stopifnot(ncol(seu) == 31547L)
      stopifnot(nrow(seu) == 36601L)

      seu
    }
  ),

  tar_target(
    seurat_raw_rds,
    {
      dir.create("objects", showWarnings = FALSE, recursive = TRUE)
      saveRDS(seurat_raw, "objects/seurat_raw.rds")
      "objects/seurat_raw.rds"
    },
    format = "file"
  ),

  # Phase A: add ct_std/ct_qc + percent.mt (NO filtering)
  tar_target(
    seurat_qc_metrics,
    {
      seu <- readRDS(file.path("objects", "seurat_raw.rds"))

      md <- seu[[]]
      if (!"donor_id" %in% colnames(md)) {
        cells <- colnames(seu)
        donor_id <- sub("_.*$", "", cells)
        seu$donor_id <- donor_id
      }

      seu <- add_celltype_fields(seu)
      seu <- add_percent_mt(seu)

      # Explicitly save artifact (for disk audit trail)
      saveRDS(seu, file = file.path("objects", "seurat_qc_metrics.rds"))

      seu
    }
  ),

  # QC summary tables (donor-level)
  tar_target(
    qc_summary_by_donor,
    qc_summary(seurat_qc_metrics, group_col = NULL)
  ),
  tar_target(
    qc_summary_by_donor_ctqc,
    qc_summary(seurat_qc_metrics, group_col = "ct_qc")
  ),
  tar_target(
    qc_summary_by_donor_ctstd,
    qc_summary(seurat_qc_metrics, group_col = "ct_std")
  ),

  tar_target(
    qc_tables_written,
    {
      dir.create("tables", showWarnings = FALSE, recursive = TRUE)

      write.csv(qc_summary_by_donor,
                file = file.path("tables", "qc_metrics_summary_by_donor.csv"),
                row.names = FALSE)
      write.csv(qc_summary_by_donor_ctqc,
                file = file.path("tables", "qc_metrics_summary_by_donor_ctqc.csv"),
                row.names = FALSE)
      write.csv(qc_summary_by_donor_ctstd,
                file = file.path("tables", "qc_metrics_summary_by_donor_ctstd.csv"),
                row.names = FALSE)

      TRUE
    }
  ),

  # QC plots (use ct_qc)
  tar_target(
    qc_violin_paths_pre,
    plot_qc_violins(seurat_qc_metrics, out_dir = "figures", tag = "pre")
  ),
  tar_target(
    qc_scatter_path_pre,
    plot_qc_scatter(seurat_qc_metrics, out_dir = "figures", downsample_n = 5000, seed = 1, tag = "pre")
  ),

  tar_target(
    qc_filtered_pack,
    {
      out <- apply_qc_filters(seurat_qc_metrics, qc_params)

      dir.create("objects", showWarnings = FALSE, recursive = TRUE)
      saveRDS(out$seurat_qc, file = file.path("objects", "seurat_qc.rds"))

      out
    }
  ),

  tar_target(
    seurat_qc,
    qc_filtered_pack$seurat_qc
  ),

  tar_target(
    qc_filter_audit,
    qc_filtered_pack$qc_audit
  ),

  tar_target(
    qc_filter_tables_written,
    {
      dir.create("tables", showWarnings = FALSE, recursive = TRUE)

      write.csv(
        qc_filter_audit,
        file = file.path("tables", "qc_filtering_audit.csv"),
        row.names = FALSE
      )

      TRUE
    }
  ),

  tar_target(
    qc_violin_paths_post,
    plot_qc_violins(seurat_qc, out_dir = "figures", tag = "post")
  ),

  tar_target(
    qc_scatter_path_post,
    plot_qc_scatter(seurat_qc, out_dir = "figures", downsample_n = 5000, seed = 1, tag = "post")
  ),

  tar_target(
    seurat_integrated,
    {
      seu_qc <- readRDS(file.path("objects", "seurat_qc.rds"))

      integrated <- run_harmony_integration(seu_qc, integration_params)

      dir.create("objects", showWarnings = FALSE, recursive = TRUE)
      saveRDS(integrated, file = file.path("objects", "seurat_integrated.rds"))
      integrated
    }
  ),

  tar_target(
    umap_by_donor_path,
    plot_umap_integrated(
      seurat_integrated,
      group_by = "donor_id",
      out_path = file.path("figures", "umap_integrated_by_donor.png"),
      label = FALSE
    )
  ),

  tar_target(
    umap_by_ctstd_path,
    plot_umap_integrated(
      seurat_integrated,
      group_by = "ct_std",
      out_path = file.path("figures", "umap_integrated_by_ctstd.png"),
      label = FALSE
    )
  )

)
