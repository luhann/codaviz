#' Extract a Longitudinal Data Table from a phyloseq Object
#'
#' Converts a `phyloseq` object into a sample-by-taxon `data.table` combined with sample metadata, ready for use in
#' `codaviz` plotting functions. Optionally aggregates counts to a specified taxonomic rank (e.g., `"Genus"` or
#' `"Phylum"`).
#'
#' @name from_phyloseq
#' @param ps A `phyloseq` object (requires the `phyloseq` package).
#' @param meta_cols Optional character vector of metadata column names from `sample_data(ps)` to retain. If `NULL`
#'   (default), retains all sample metadata columns.
#' @param tax_rank Optional taxonomic rank column in `tax_table(ps)` (e.g., `"Genus"`, `"Family"`, `"Phylum"`) at
#'   which to aggregate taxon abundances. Missing or empty rank labels are grouped into `"Unclassified"`.
#' @return A `data.table` containing the selected sample metadata columns followed by non-negative taxon abundance
#'   columns.
#' @export
from_phyloseq = function(ps, meta_cols = NULL, tax_rank = NULL) {
  if (!inherits(ps, "phyloseq")) {
    stop("ps must be a 'phyloseq' object", call. = FALSE)
  }
  if (!requireNamespace("phyloseq", quietly = TRUE)) {
    stop("Package 'phyloseq' is required to convert phyloseq objects", call. = FALSE)
  }

  otu = methods::as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) {
    otu = t(otu)
  }

  if (!is.null(tax_rank)) {
    tt = phyloseq::access(ps, "tax_table")
    if (is.null(tt)) {
      stop("ps does not contain a tax_table for taxonomic aggregation", call. = FALSE)
    }
    tt_mat = methods::as(tt, "matrix")
    if (!tax_rank %in% colnames(tt_mat)) {
      stop(sprintf("tax_rank '%s' not found in tax_table(ps)", tax_rank), call. = FALSE)
    }
    ranks = as.character(tt_mat[colnames(otu), tax_rank])
    ranks[is.na(ranks) | !nzchar(trimws(ranks))] = "Unclassified"
    otu = t(rowsum(t(otu), group = ranks, reorder = FALSE))
  }

  sd_slot = phyloseq::access(ps, "sam_data")
  if (is.null(sd_slot)) {
    meta_dt = data.table(sample_id = rownames(otu))
    if (!is.null(meta_cols)) {
      missing_meta = setdiff(meta_cols, names(meta_dt))
      if (length(missing_meta) > 0L) {
        stop(sprintf("Columns not found in sample_data(ps): %s", paste(missing_meta, collapse = ", ")), call. = FALSE)
      }
      meta_dt = meta_dt[, .SD, .SDcols = meta_cols]
    }
  } else {
    meta_df = data.frame(sd_slot, check.names = FALSE, stringsAsFactors = FALSE)
    meta_dt = as.data.table(meta_df[rownames(otu), , drop = FALSE])
    if (!"sample_id" %in% names(meta_dt) && (is.null(meta_cols) || "sample_id" %in% meta_cols)) {
      meta_dt[, ("sample_id") := rownames(otu)]
    }
    if (!is.null(meta_cols)) {
      missing_meta = setdiff(meta_cols, names(meta_dt))
      if (length(missing_meta) > 0L) {
        stop(sprintf("Columns not found in sample_data(ps): %s", paste(missing_meta, collapse = ", ")), call. = FALSE)
      }
      meta_dt = meta_dt[, .SD, .SDcols = meta_cols]
    }
  }

  otu_dt = as.data.table(otu)
  overlap = intersect(names(meta_dt), names(otu_dt))
  if (length(overlap) > 0L) {
    data.table::setnames(otu_dt, overlap, paste0("taxon_", overlap))
  }

  cbind(meta_dt, otu_dt)
}

prepare_coda_data = function(data, meta_cols, taxa = NULL, subset = NULL, id_col = NULL, min_taxa = 1L) {
  meta_cols = unique(meta_cols[!is.null(meta_cols)])

  if (inherits(data, "phyloseq")) {
    dt = data.table::copy(from_phyloseq(data, meta_cols = meta_cols))
  } else {
    dt = data.table::copy(as.data.table(data))
  }

  missing_meta = setdiff(meta_cols, names(dt))
  if (length(missing_meta) > 0L) {
    stop(sprintf("Columns not found in data: %s", paste(missing_meta, collapse = ", ")), call. = FALSE)
  }

  if (!is.null(subset) && !is.null(id_col)) {
    keep = dt[[id_col]] %in% subset
    dt = dt[keep]
  }

  if (nrow(dt) == 0L) {
    stop("No rows remaining in data after subsetting", call. = FALSE)
  }

  if (!is.null(taxa)) {
    missing_taxa = setdiff(taxa, names(dt))
    if (length(missing_taxa) > 0L) {
      stop(sprintf("Taxon columns not found in data: %s", paste(missing_taxa, collapse = ", ")), call. = FALSE)
    }
    overlap_meta = intersect(taxa, meta_cols)
    if (length(overlap_meta) > 0L) {
      stop(sprintf("Taxon columns cannot overlap metadata columns: %s", paste(overlap_meta, collapse = ", ")), call. = FALSE)
    }
    non_num = taxa[!vapply(dt[, .SD, .SDcols = taxa], is.numeric, logical(1L))]
    if (length(non_num) > 0L) {
      stop(sprintf("Taxon columns must be numeric: %s", paste(non_num, collapse = ", ")), call. = FALSE)
    }
    taxa_cols = taxa
  } else {
    cand = setdiff(names(dt), meta_cols)
    if (length(cand) == 0L) {
      stop("No taxon abundance columns found in data", call. = FALSE)
    }
    is_num = vapply(dt[, .SD, .SDcols = cand], is.numeric, logical(1L))
    dropped = cand[!is_num]
    if (length(dropped) > 0L) {
      warning(
        sprintf(
          "Ignoring non-numeric column(s) not listed in metadata: %s. Supply 'taxa' explicitly to silence this warning",
          paste(dropped, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    taxa_cols = cand[is_num]
  }

  if (length(taxa_cols) < min_taxa) {
    stop(sprintf("At least %d numeric taxon column(s) required", min_taxa), call. = FALSE)
  }

  mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
  if (any(mat < 0, na.rm = TRUE)) {
    stop("Taxon abundance columns must contain non-negative values", call. = FALSE)
  }

  dt = dt[, .SD, .SDcols = c(meta_cols, taxa_cols)]
  list(dt = dt, meta_cols = meta_cols, taxa_cols = taxa_cols)
}

normalise_rows = function(dt, meta_cols, taxa_cols) {
  mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
  rs = rowSums(mat, na.rm = TRUE)

  if (any(rs <= 0, na.rm = TRUE)) {
    stop("All rows must have a positive total abundance before normalisation", call. = FALSE)
  }

  out = as.data.table(mat / rs)
  for (col in meta_cols) {
    out[[col]] = dt[[col]]
  }
  data.table::setcolorder(out, c(meta_cols, taxa_cols))

  out
}

# Retained as an internal alias for backwards compatibility
normalize = function(data, id, timepoint, taxa = NULL) {
  prep = prepare_coda_data(data, meta_cols = c(id, timepoint), taxa = taxa)
  normalise_rows(prep$dt, prep$meta_cols, prep$taxa_cols)
}

check_transform = function(dt, taxa_cols, transform) {
  if (!isTRUE(transform)) {
    rs = rowSums(as.matrix(dt[, .SD, .SDcols = taxa_cols]), na.rm = TRUE)
    if (any(rs > 1 + 1e-6)) {
      stop(
        "Data does not provide relative abundances; transform counts to proportions or set transform = TRUE",
        call. = FALSE
      )
    }
  }
}

aggregate_top_taxa = function(dt, meta_cols, taxa_cols, top_taxa) {
  if (is.null(top_taxa) || !is.finite(top_taxa)) {
    return(list(dt = dt, taxa_cols = taxa_cols))
  }

  n_keep = as.integer(top_taxa)
  if (n_keep < 1L) {
    stop("top_taxa must be at least 1", call. = FALSE)
  }
  if (length(taxa_cols) <= n_keep) {
    return(list(dt = dt, taxa_cols = taxa_cols))
  }

  mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
  ord = order(colMeans(mat, na.rm = TRUE), decreasing = TRUE)
  keep_taxa = taxa_cols[ord[seq_len(n_keep)]]
  other_taxa = setdiff(taxa_cols, keep_taxa)

  other_col = if ("Other" %in% c(meta_cols, keep_taxa)) "Other_taxa" else "Other"
  other_vals = rowSums(mat[, other_taxa, drop = FALSE], na.rm = TRUE)

  out = cbind(
    dt[, .SD, .SDcols = c(meta_cols, keep_taxa)],
    data.table::setnames(data.table(other_vals), other_col)
  )

  list(dt = out, taxa_cols = c(keep_taxa, other_col))
}

double_center = function(mat) {
  r_mean = rowMeans(mat)
  c_mean = colMeans(mat)
  sweep(sweep(mat, 1L, r_mean, "-"), 2L, c_mean, "-") + mean(mat)
}
