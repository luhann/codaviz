#' Robust Aitchison Principal Components Analysis
#'
#' Performs compositional principal components analysis using either the robust centred log-ratio transformation
#' (`"rclr"`, Martino et al. 2019) with iterative low-rank SVD matrix completion over unobserved zeros, or the standard
#' centred log-ratio transformation (`"clr"`) with pseudocount replacement. Completed matrices are double-centred so
#' that sample rows lie in the zero-sum CLR subspace and taxon loadings sum to zero.
#'
#' @name rpca
#' @param x Numeric matrix or data frame of non-negative abundances (samples in rows, taxa in columns).
#' @param method Log-ratio method: `"rclr"` (default, avoids pseudocounts) or `"clr"`.
#' @param rank Target rank for low-rank SVD matrix completion when `method = "rclr"` and zeros are present (default `3`).
#' @param shrinkage Soft-Impute nuclear-norm shrinkage fraction relative to the leading singular value of the
#'   zero-filled rCLR matrix (default `0.05`; set to `0` for unregularised hard-rank projection).
#' @param pseudocount Positive pseudocount used only when `method = "clr"` and zeros are present (default `1`).
#' @param max_iter Maximum number of matrix completion iterations (default `300`).
#' @param tol Convergence tolerance on relative change in imputed entries (default `1e-4`).
#' @return A list of class `"codaviz_rpca"` containing `scores`, `loadings`, `sdev`, `explained`, `method`, `rank`,
#'   `converged`, `iterations`, `kept_samples`, and `kept_taxa`.
#' @export
rpca = function(
  x,
  method = c("rclr", "clr"),
  rank = 3L,
  shrinkage = 0.05,
  pseudocount = 1,
  max_iter = 300L,
  tol = 1e-4
) {
  method = match.arg(method)
  mat = as.matrix(x)

  if (!is.numeric(mat) || any(mat < 0, na.rm = TRUE)) {
    stop("x must contain non-negative numeric abundances", call. = FALSE)
  }

  # drop taxa or samples that are identically zero
  kept_samples = which(rowSums(mat > 0, na.rm = TRUE) > 0)
  kept_taxa = which(colSums(mat[kept_samples, , drop = FALSE] > 0, na.rm = TRUE) > 0)

  if (length(kept_samples) < 2L || length(kept_taxa) < 2L) {
    stop("At least 2 non-zero samples and 2 non-zero taxa are required for compositional PCA", call. = FALSE)
  }

  mat = mat[kept_samples, kept_taxa, drop = FALSE]
  taxa_names = colnames(mat)
  if (is.null(taxa_names)) {
    taxa_names = paste0("Taxon", seq_len(ncol(mat)))
  }

  converged = TRUE
  iterations = 0L
  eff_rank = NA_integer_

  if (method == "clr") {
    z = clr(mat, pseudocount = pseudocount)
  } else {
    z_obs = rclr(mat)
    obs = !is.na(z_obs)

    if (all(obs)) {
      z = z_obs
    } else {
      eff_rank = min(as.integer(rank), nrow(z_obs) - 1L, ncol(z_obs) - 1L)
      if (eff_rank < 1L) {
        stop("rank must be at least 1", call. = FALSE)
      }

      z = z_obs
      z[!obs] = 0
      d1 = svd(scale(z, center = TRUE, scale = FALSE), nu = 1L, nv = 1L)$d[1L]
      lam = max(0, shrinkage) * d1
      converged = FALSE

      for (iter in seq_len(max_iter)) {
        col_mu = colMeans(z)
        zc_iter = sweep(z, 2L, col_mu, "-")
        sv = svd(zc_iter, nu = eff_rank, nv = eff_rank)
        ds = pmax(sv$d[seq_len(eff_rank)] - lam, 0)
        z_hat = sv$u %*% (ds * t(sv$v))
        z_hat = sweep(z_hat, 2L, col_mu, "+")

        denom = sqrt(sum(z_hat^2)) + 1e-12
        delta = sqrt(sum((z_hat[!obs] - z[!obs])^2)) / denom
        z[!obs] = z_hat[!obs]
        iterations = iter

        if (delta < tol) {
          converged = TRUE
          break
        }
      }

      if (!converged) {
        warning(
          sprintf("rpca() matrix completion did not converge within %d iterations (tol = %g)", max_iter, tol),
          call. = FALSE
        )
      }
    }
  }

  zc = double_center(z)
  s = svd(zc)
  k = length(s$d)
  pc_names = paste0("PC", seq_len(k))

  scores = s$u %*% diag(s$d, nrow = k, ncol = k)
  colnames(scores) = pc_names
  rownames(scores) = rownames(mat)

  loadings = s$v
  colnames(loadings) = pc_names
  rownames(loadings) = taxa_names

  var_total = sum(s$d^2)
  explained = if (var_total > 0) (s$d^2) / var_total else rep(0, k)
  names(explained) = pc_names

  structure(
    list(
      scores = scores,
      loadings = loadings,
      sdev = s$d / sqrt(nrow(zc) - 1),
      explained = explained,
      method = method,
      rank = eff_rank,
      converged = converged,
      iterations = iterations,
      kept_samples = kept_samples,
      kept_taxa = kept_taxa
    ),
    class = "codaviz_rpca"
  )
}

build_biplot_loadings = function(fit, score_df, top_loadings, arrow_scale) {
  if (ncol(fit$scores) < 2L) {
    stop("At least two principal components are required for a 2D biplot", call. = FALSE)
  }

  pc1 = fit$loadings[, 1L]
  pc2 = fit$loadings[, 2L]
  ord = order(sqrt(pc1^2 + pc2^2), decreasing = TRUE)

  if (!is.null(top_loadings) && is.finite(top_loadings)) {
    n_top = as.integer(top_loadings)
    if (n_top > 0L) {
      ord = ord[seq_len(min(n_top, length(ord)))]
    } else {
      ord = integer(0L)
    }
  }

  pc1 = pc1[ord]
  pc2 = pc2[ord]
  max_score = max(abs(c(score_df$PC1, score_df$PC2)), na.rm = TRUE)
  max_load = if (length(ord) > 0L) max(abs(c(pc1, pc2)), na.rm = TRUE) else 0
  sf = if (max_load > 0 && max_score > 0) arrow_scale * max_score / max_load else 1

  data.table(
    taxon = rownames(fit$loadings)[ord],
    PC1 = pc1,
    PC2 = pc2,
    xend = pc1 * sf,
    yend = pc2 * sf
  )
}

add_biplot_labels = function(p, load_df, show_labels, repel) {
  if (!isTRUE(show_labels) || nrow(load_df) == 0L) {
    return(p)
  }

  if (isTRUE(repel) && requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(
      data = load_df,
      ggplot2::aes(x = .data$xend, y = .data$yend, label = .data$taxon),
      inherit.aes = FALSE,
      colour = "#21908C",
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.25,
      point.padding = 0.15,
      min.segment.length = 0.3,
      seed = 42L
    )
  } else {
    p + ggplot2::geom_text(
      data = load_df,
      ggplot2::aes(x = .data$xend * 1.06, y = .data$yend * 1.06, label = .data$taxon),
      inherit.aes = FALSE,
      colour = "#21908C",
      size = 3
    )
  }
}

#' Create Compositional PCA Biplots
#'
#' Creates cross-sectional or longitudinal compositional PCA biplots using robust centred log-ratio (`"rclr"`) or
#' centred log-ratio (`"clr"`) transformations. For longitudinal data, either facets samples by time point
#' (`type = "facet"`) or connects each individual's chronological visits as trajectories in PC1--PC2 space
#' (`type = "trajectory"`). An S3 [stats::biplot()] method is also registered for `"codaviz_rpca"` objects returned by
#' [rpca()].
#'
#' @details
#' Sample coordinates represent principal coordinates (\eqn{UD}, form biplot scaling \eqn{\alpha = 1}), so
#' Euclidean distances between sample points approximate Aitchison (or robust Aitchison) distances. Unit taxon loading
#' vectors (\eqn{V}) are uniformly scaled to `arrow_scale` of the plotted score extent for joint display.
#'
#' @name comp_biplot
#' @param data A `data.frame`, `data.table`, or `phyloseq` object containing sample IDs, optional time point / grouping
#'   columns, and non-negative taxon abundances (counts or relative abundances).
#' @param id Name of the individual/sample identifier column.
#' @param timepoint Optional name of the time point column for longitudinal biplots. If `NULL`, creates a
#'   cross-sectional biplot.
#' @param type Longitudinal display mode when `timepoint` is supplied: `"facet"` (default, one panel per time point)
#'   or `"trajectory"` (paths connecting each individual across time points).
#' @param colour Optional name of a column in `data` used to colour sample points or trajectories (supports both
#'   categorical and continuous numeric covariates). For `biplot.codaviz_rpca()`, an optional vector of length
#'   `nrow(x$scores)`.
#' @param method Log-ratio method passed to [rpca()]: `"rclr"` (default) or `"clr"`.
#' @param rank Target rank for low-rank matrix completion when `method = "rclr"` (default `3`).
#' @param pseudocount Positive pseudocount used when `method = "clr"` (default `1`).
#' @param top_loadings Number of highest-magnitude taxon loading arrows to display (default `10`; set to `NULL` or
#'   `Inf` to show all taxa).
#' @param shared_space If `TRUE` (default), computes a single shared PCA space across all time points so axes are
#'   directly comparable across facets. If `FALSE` (only for `type = "facet"`), computes a separate PCA per time point
#'   with loading signs aligned to the first time point.
#' @param subset Optional vector of IDs to retain before computing the biplot.
#' @param timepoints Optional vector of time point values to retain.
#' @param ncol Number of columns when facetting by time point (default `2`).
#' @param arrow_scale Relative length scaling factor for loading arrows compared to sample score extent (default `0.8`).
#' @param show_labels Logical; whether to label the displayed loading arrows with taxon names (default `TRUE`).
#' @param repel Logical; if `TRUE` (default) and `ggrepel` is installed, repels loading text labels to avoid overlap.
#'   Set `repel = FALSE` when converting the plot via `plotly::ggplotly()`.
#' @param summary Logical; when `type = "trajectory"`, if `TRUE`, fades individual paths and overlays mean group (or
#'   cohort) trajectory paths across time.
#' @param taxa Optional character vector of taxon column names.
#' @return A `ggplot2` object.
#' @export
comp_biplot = function(
  data,
  id,
  timepoint = NULL,
  type = c("facet", "trajectory"),
  colour = NULL,
  method = c("rclr", "clr"),
  rank = 3L,
  pseudocount = 1,
  top_loadings = 10L,
  shared_space = TRUE,
  subset = NULL,
  timepoints = NULL,
  ncol = 2L,
  arrow_scale = 0.8,
  show_labels = TRUE,
  repel = TRUE,
  summary = FALSE,
  taxa = NULL
) {
  type = match.arg(type)
  method = match.arg(method)

  meta_cols = unique(c(id, timepoint, colour))
  prep = prepare_coda_data(
    data = data,
    meta_cols = meta_cols,
    taxa = taxa,
    subset = subset,
    id_col = id,
    min_taxa = 2L
  )
  dt = prep$dt
  taxa_cols = prep$taxa_cols

  if (!is.null(timepoint) && !is.null(timepoints)) {
    keep = dt[[timepoint]] %in% timepoints
    dt = dt[keep]
    if (nrow(dt) == 0L) {
      stop("No rows remaining after filtering timepoints", call. = FALSE)
    }
  }

  if (is.null(timepoint) || isTRUE(shared_space) || type == "trajectory") {
    mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
    fit = rpca(mat, method = method, rank = rank, pseudocount = pseudocount)

    kept_meta = dt[fit$kept_samples, .SD, .SDcols = meta_cols]
    score_df = cbind(
      kept_meta,
      data.table(PC1 = fit$scores[, 1L], PC2 = fit$scores[, 2L])
    )
    load_df = build_biplot_loadings(fit, score_df, top_loadings = top_loadings, arrow_scale = arrow_scale)

    xlab = sprintf("PC1 (%.1f%%)", 100 * fit$explained[1L])
    ylab = sprintf("PC2 (%.1f%%)", 100 * fit$explained[2L])
  } else {
    tp_vals = unique(dt[[timepoint]])
    score_list = vector("list", length(tp_vals))
    load_list = vector("list", length(tp_vals))
    ref_loadings = NULL

    for (i in seq_along(tp_vals)) {
      keep = dt[[timepoint]] == tp_vals[i]
      sub_dt = dt[keep]
      mat = as.matrix(sub_dt[, .SD, .SDcols = taxa_cols])
      fit = rpca(mat, method = method, rank = rank, pseudocount = pseudocount)

      if (ncol(fit$scores) < 2L) {
        stop("At least two principal components are required for a 2D biplot", call. = FALSE)
      }

      if (is.null(ref_loadings)) {
        ref_loadings = fit$loadings[, 1:2, drop = FALSE]
      } else {
        common = intersect(rownames(ref_loadings), rownames(fit$loadings))
        if (length(common) > 0L) {
          for (k in 1:2) {
            sgn = sign(sum(ref_loadings[common, k] * fit$loadings[common, k]))
            if (sgn < 0) {
              fit$scores[, k] = -fit$scores[, k]
              fit$loadings[, k] = -fit$loadings[, k]
            }
          }
        }
      }

      kept_meta = sub_dt[fit$kept_samples, .SD, .SDcols = meta_cols]
      sc = cbind(
        kept_meta,
        data.table(PC1 = fit$scores[, 1L], PC2 = fit$scores[, 2L])
      )
      ld = build_biplot_loadings(fit, sc, top_loadings = top_loadings, arrow_scale = arrow_scale)
      ld[, (timepoint) := tp_vals[i]]

      score_list[[i]] = sc
      load_list[[i]] = ld
    }

    score_df = data.table::rbindlist(score_list, use.names = TRUE)
    load_df = data.table::rbindlist(load_list, use.names = TRUE)
    xlab = "PC1"
    ylab = "PC2"
  }

  # order rows chronologically for trajectory paths
  if (!is.null(timepoint) && type == "trajectory") {
    data.table::setorderv(score_df, c(id, timepoint))
  }

  col_is_num = !is.null(colour) && is.numeric(score_df[[colour]])

  point_aes = if (!is.null(colour) && col_is_num) {
    ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = .data[[colour]])
  } else if (!is.null(colour)) {
    ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = as.factor(.data[[colour]]))
  } else {
    ggplot2::aes(x = .data$PC1, y = .data$PC2)
  }

  p = ggplot2::ggplot(score_df, point_aes)

  is_traj = !is.null(timepoint) && type == "trajectory"
  use_traj_summary = is_traj && isTRUE(summary)
  point_alpha = if (use_traj_summary) 0.3 else 0.75

  if (is_traj) {
    if (use_traj_summary) {
      p = p + ggplot2::geom_path(
        ggplot2::aes(group = as.factor(.data[[id]])),
        alpha = 0.2
      )

      if (!is.null(colour) && !col_is_num) {
        sum_df = score_df[
          ,
          list(PC1 = mean(.SD[[1L]], na.rm = TRUE), PC2 = mean(.SD[[2L]], na.rm = TRUE)),
          by = c(colour, timepoint),
          .SDcols = c("PC1", "PC2")
        ]
        data.table::setorderv(sum_df, c(colour, timepoint))
        p = p + ggplot2::geom_path(
          data = sum_df,
          ggplot2::aes(
            x = .data$PC1,
            y = .data$PC2,
            colour = as.factor(.data[[colour]]),
            group = as.factor(.data[[colour]])
          ),
          inherit.aes = FALSE,
          linewidth = 1.2,
          arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed")
        )
      } else {
        sum_df = score_df[
          ,
          list(PC1 = mean(.SD[[1L]], na.rm = TRUE), PC2 = mean(.SD[[2L]], na.rm = TRUE)),
          by = c(timepoint),
          .SDcols = c("PC1", "PC2")
        ]
        data.table::setorderv(sum_df, timepoint)
        p = p + ggplot2::geom_path(
          data = sum_df,
          ggplot2::aes(x = .data$PC1, y = .data$PC2, group = 1L),
          inherit.aes = FALSE,
          colour = "#1F1F1F",
          linewidth = 1.2,
          arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed")
        )
      }
    } else {
      p = p + ggplot2::geom_path(
        ggplot2::aes(group = as.factor(.data[[id]])),
        alpha = 0.6,
        arrow = grid::arrow(length = grid::unit(0.15, "cm"), type = "closed")
      )
    }
  }

  p = p + ggplot2::geom_point(
    ggplot2::aes(group = .data[[id]]),
    alpha = point_alpha
  )

  if (nrow(load_df) > 0L) {
    p = p + ggplot2::geom_segment(
      data = load_df,
      ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
      inherit.aes = FALSE,
      colour = "#21908C",
      alpha = 0.8,
      arrow = grid::arrow(length = grid::unit(0.15, "cm"), type = "closed")
    )
  }

  p = add_biplot_labels(p, load_df, show_labels = show_labels, repel = repel)

  if (!is.null(timepoint) && type == "facet") {
    facet_scales = if (isTRUE(shared_space)) "fixed" else "free"
    p = p + ggplot2::facet_wrap(stats::as.formula(paste("~", timepoint)), ncol = ncol, scales = facet_scales)
  }

  p = p +
    ggplot2::labs(x = xlab, y = ylab, colour = if (!is.null(colour)) colour else NULL) +
    ggplot2::theme_light()

  if (!is.null(colour)) {
    if (col_is_num) {
      p = p + ggplot2::scale_colour_viridis_c()
    } else {
      p = p + ggplot2::scale_colour_viridis_d()
    }
  }

  p
}

#' @rdname comp_biplot
#' @param x A `"codaviz_rpca"` object returned by [rpca()].
#' @param ... Unused; included for compatibility with the [stats::biplot()] generic.
#' @importFrom stats biplot
#' @export
biplot.codaviz_rpca = function(
  x,
  colour = NULL,
  top_loadings = 10L,
  arrow_scale = 0.8,
  show_labels = TRUE,
  repel = TRUE,
  ...
) {
  if (!inherits(x, "codaviz_rpca")) {
    stop("x must be an object of class 'codaviz_rpca'", call. = FALSE)
  }
  if (ncol(x$scores) < 2L) {
    stop("At least two principal components are required for a 2D biplot", call. = FALSE)
  }

  n = nrow(x$scores)
  sample_ids = rownames(x$scores)
  if (is.null(sample_ids)) {
    sample_ids = paste0("Sample", seq_len(n))
  }

  score_df = data.table(
    sample_id = sample_ids,
    PC1 = x$scores[, 1L],
    PC2 = x$scores[, 2L]
  )

  col_is_num = FALSE
  if (!is.null(colour)) {
    if (length(colour) != n) {
      stop(sprintf("colour must have length %d matching nrow(x$scores)", n), call. = FALSE)
    }
    score_df[, ("colour_val") := colour]
    col_is_num = is.numeric(colour)
  }

  load_df = build_biplot_loadings(x, score_df, top_loadings = top_loadings, arrow_scale = arrow_scale)
  xlab = sprintf("PC1 (%.1f%%)", 100 * x$explained[1L])
  ylab = sprintf("PC2 (%.1f%%)", 100 * x$explained[2L])

  point_aes = if (!is.null(colour) && col_is_num) {
    ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = .data$colour_val)
  } else if (!is.null(colour)) {
    ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = as.factor(.data$colour_val))
  } else {
    ggplot2::aes(x = .data$PC1, y = .data$PC2)
  }

  p = ggplot2::ggplot(score_df, point_aes) +
    ggplot2::geom_point(ggplot2::aes(group = .data$sample_id), alpha = 0.75)

  if (nrow(load_df) > 0L) {
    p = p + ggplot2::geom_segment(
      data = load_df,
      ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
      inherit.aes = FALSE,
      colour = "#21908C",
      alpha = 0.8,
      arrow = grid::arrow(length = grid::unit(0.15, "cm"), type = "closed")
    )
  }

  p = add_biplot_labels(p, load_df, show_labels = show_labels, repel = repel)

  p = p +
    ggplot2::labs(x = xlab, y = ylab, colour = if (!is.null(colour)) "Group" else NULL) +
    ggplot2::theme_light()

  if (!is.null(colour)) {
    if (col_is_num) {
      p = p + ggplot2::scale_colour_viridis_c()
    } else {
      p = p + ggplot2::scale_colour_viridis_d()
    }
  }

  p
}
