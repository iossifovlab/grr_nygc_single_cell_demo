#!/usr/bin/env Rscript

# Export a SummarizedExperiment assay as sparse components and metadata for
# rebuild_from_rds.py.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: export_sce_rds_for_h5ad.R input.rds export_dir assay_name missing_sentinel")
}

input_rds <- args[[1L]]
export_dir <- args[[2L]]
assay_name <- args[[3L]]
missing_sentinel <- args[[4L]]

if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  stop("R package SummarizedExperiment is required")
}
if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop("R package Matrix is required")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package jsonlite is required")
}

object <- readRDS(input_rds)
if (!methods::is(object, "SummarizedExperiment")) {
  stop("Input RDS must contain a SummarizedExperiment or SingleCellExperiment")
}

available_assays <- SummarizedExperiment::assayNames(object)
if (!nzchar(assay_name)) {
  if ("counts" %in% available_assays) {
    assay_name <- "counts"
  } else if (length(available_assays) == 1L) {
    assay_name <- available_assays[[1L]]
  } else {
    stop("The object has multiple assays; pass one explicitly with --assay")
  }
}
if (!assay_name %in% available_assays) {
  stop(sprintf("Assay '%s' not found. Available assays: %s",
               assay_name, paste(available_assays, collapse = ", ")))
}

matrix <- SummarizedExperiment::assay(object, assay_name)
if (!inherits(matrix, "sparseMatrix")) {
  stop("The selected assay is not sparse; refusing an implicit dense conversion")
}
if (!inherits(matrix, "dgCMatrix")) {
  matrix <- methods::as(matrix, "dgCMatrix")
}

feature_ids <- rownames(matrix)
cell_ids <- colnames(matrix)
if (is.null(feature_ids) || is.null(cell_ids)) {
  stop("The assay must have feature row names and cell column names")
}
feature_ids <- enc2utf8(as.character(feature_ids))
cell_ids <- enc2utf8(as.character(cell_ids))
if (anyNA(feature_ids) || anyNA(cell_ids) || any(!nzchar(feature_ids)) || any(!nzchar(cell_ids))) {
  stop("Feature and cell identifiers must be non-empty and non-missing")
}
if (any(grepl("[\r\n]", feature_ids)) || any(grepl("[\r\n]", cell_ids))) {
  stop("Identifiers containing newlines cannot be exported by this script")
}

dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(export_dir)) stop("Could not create export directory")

# The source matrix is feature-by-cell CSC. Its transpose is cell-by-feature CSR,
# so the CSC slots can be handed off directly without changing their order.
writeBin(as.double(methods::slot(matrix, "x")),
         file.path(export_dir, "data.bin"), size = 8L, endian = "little")
writeBin(as.integer(methods::slot(matrix, "i")),
         file.path(export_dir, "indices.bin"), size = 4L, endian = "little")
writeBin(as.integer(methods::slot(matrix, "p")),
         file.path(export_dir, "indptr.bin"), size = 4L, endian = "little")
writeLines(c(as.character(ncol(matrix)), as.character(nrow(matrix))),
           file.path(export_dir, "shape.txt"), useBytes = TRUE)
writeLines(cell_ids, file.path(export_dir, "obs_ids.txt"), useBytes = TRUE)
writeLines(feature_ids, file.path(export_dir, "var_ids.txt"), useBytes = TRUE)

write_metadata <- function(metadata, prefix) {
  metadata <- as.data.frame(metadata)
  if (anyDuplicated(names(metadata))) {
    stop(sprintf("%s metadata has duplicate column names", prefix))
  }

  schema <- lapply(metadata, function(column) {
    if (is.list(column) && !is.factor(column)) {
      stop(sprintf("List-valued %s metadata columns are not supported", prefix))
    }
    if (is.factor(column)) {
      list(type = "factor", levels = as.list(enc2utf8(levels(column))), ordered = is.ordered(column))
    } else if (inherits(column, c("Date", "POSIXct", "POSIXlt"))) {
      list(type = "string")
    } else if (is.logical(column)) {
      list(type = "boolean")
    } else if (is.integer(column)) {
      list(type = "integer")
    } else if (is.numeric(column)) {
      list(type = "number")
    } else {
      list(type = "string")
    }
  })
  names(schema) <- names(metadata)

  for (name in names(metadata)) {
    values <- as.character(metadata[[name]])
    if (any(values == missing_sentinel, na.rm = TRUE)) {
      stop("Internal missing-value sentinel collides with source metadata")
    }
    if (schema[[name]]$type == "number") {
      column <- metadata[[name]]
      # Export enough decimal digits for an exact double-precision round trip.
      values <- sprintf("%.17g", column)
      values[is.na(column)] <- NA_character_
      metadata[[name]] <- values
    }
  }

  jsonlite::write_json(schema, file.path(export_dir, paste0(prefix, "_schema.json")),
                       auto_unbox = TRUE, pretty = TRUE, null = "null")
  if (ncol(metadata) > 0L) {
    utils::write.csv(metadata, file.path(export_dir, paste0(prefix, ".csv")),
                     row.names = FALSE, quote = TRUE, na = missing_sentinel,
                     fileEncoding = "UTF-8")
  }
}

write_metadata(SummarizedExperiment::colData(object), "obs")
write_metadata(SummarizedExperiment::rowData(object), "var")
cat(sprintf("Exported assay '%s': %d cells x %d features; %d nonzero values\n",
            assay_name, ncol(matrix), nrow(matrix), length(methods::slot(matrix, "x"))))
