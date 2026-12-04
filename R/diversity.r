#' Plot Longitudinal Alpha Diversity Trajectories
#'
#' Computes sample-level alpha diversity using [vegan::diversity()] and plots each individual's trajectory across time
#' points, optionally coloured by a grouping covariate and overlaid with group or cohort mean trajectories.
#'
#' @name diversity_plot
#' @param data A `data.frame`, `data.table`, or `phyloseq` object containing taxon abundances and sample metadata.
#' @param id Name of the individual identifier column in `data`.
#' @param timepoint Name of the time point column in `data`.
#' @param index Alpha diversity index passed to [vegan::diversity()] (default `"shannon"`).
#' @param subset Optional vector of individual IDs to retain.
#' @param transform Logical; if `TRUE` (default), normalises each sample's taxon abundances to proportions prior to
#'   calculating diversity.
#' @param ... Additional arguments passed to [vegan::diversity()].
#' @param taxa Optional character vector of taxon column names.
#' @param colour Optional column name in `data` used to colour trajectories (defaults to `id`).
#' @param summary Logical; if `TRUE`, overlays mean diversity trajectories across time (by `colour` group when
#'   `colour` is categorical, or across the whole cohort otherwise).
#' @return A `ggplot2` object.
#' @export
diversity_plot = function(
  data,
  id,
  timepoint,
  index = "shannon",
  subset = NULL,
  transform = TRUE,
  ...,
  taxa = NULL,
  colour = NULL,
  summary = FALSE
) {
  meta_cols = unique(c(id, timepoint, colour))
  prep = prepare_coda_data(data, meta_cols = meta_cols, taxa = taxa, subset = subset, id_col = id)
  dt = prep$dt
  taxa_cols = prep$taxa_cols

  check_transform(dt, taxa_cols, transform)
  if (isTRUE(transform)) {
    dt = normalise_rows(dt, meta_cols, taxa_cols)
  }

  data.table::setorderv(dt, c(id, timepoint))

  mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
  div_vals = as.numeric(vegan::diversity(mat, index = index, ...))

  div_dt = dt[, .SD, .SDcols = meta_cols]
  div_dt[, ("diversity_val") := div_vals]

  col_var = if (!is.null(colour)) colour else id
  col_is_num = !is.null(colour) && is.numeric(div_dt[[colour]])

  aes_map = if (col_is_num) {
    ggplot2::aes(
      x = .data[[timepoint]],
      y = .data$diversity_val,
      colour = .data[[col_var]],
      group = as.factor(.data[[id]])
    )
  } else {
    ggplot2::aes(
      x = .data[[timepoint]],
      y = .data$diversity_val,
      colour = as.factor(.data[[col_var]]),
      group = as.factor(.data[[id]])
    )
  }

  line_alpha = if (isTRUE(summary)) 0.25 else 0.7
  point_alpha = if (isTRUE(summary)) 0.35 else 1

  plot = ggplot2::ggplot(div_dt, aes_map) +
    ggplot2::geom_line(alpha = line_alpha) +
    ggplot2::geom_point(alpha = point_alpha)

  if (isTRUE(summary)) {
    if (!is.null(colour) && !col_is_num) {
      sum_dt = div_dt[
        ,
        list(diversity_val = mean(.SD[[1L]], na.rm = TRUE)),
        by = c(colour, timepoint),
        .SDcols = "diversity_val"
      ]
      data.table::setorderv(sum_dt, c(colour, timepoint))
      plot = plot + ggplot2::geom_line(
        data = sum_dt,
        ggplot2::aes(
          x = .data[[timepoint]],
          y = .data$diversity_val,
          colour = as.factor(.data[[colour]]),
          group = as.factor(.data[[colour]])
        ),
        inherit.aes = FALSE,
        linewidth = 1.2
      )
    } else {
      sum_dt = div_dt[
        ,
        list(diversity_val = mean(.SD[[1L]], na.rm = TRUE)),
        by = c(timepoint),
        .SDcols = "diversity_val"
      ]
      data.table::setorderv(sum_dt, timepoint)
      plot = plot + ggplot2::geom_line(
        data = sum_dt,
        ggplot2::aes(
          x = .data[[timepoint]],
          y = .data$diversity_val,
          group = 1L
        ),
        inherit.aes = FALSE,
        colour = "#1F1F1F",
        linewidth = 1.2
      )
    }
  }

  plot = plot +
    ggplot2::labs(
      x = tools::toTitleCase(timepoint),
      y = paste(tools::toTitleCase(index), "Diversity"),
      colour = col_var
    ) +
    ggplot2::theme_light()

  if (col_is_num) {
    plot = plot + ggplot2::scale_colour_viridis_c()
  } else {
    plot = plot + ggplot2::scale_colour_viridis_d()
  }

  plot
}


#' Plot Longitudinal Hill Diversity Curves
#'
#' Computes Hill diversity profiles \eqn{D(q)} across a sequence of diversity orders `scales` using [vegan::renyi()]
#' (`hill = TRUE`) and plots continuous diversity curves facetted by `timepoint` (or another grouping column `facet`).
#'
#' @name diversity_curve_plot
#' @param data A `data.frame`, `data.table`, or `phyloseq` object containing taxon abundances and sample metadata.
#' @param id Name of the individual identifier column in `data`.
#' @param timepoint Name of the time point column in `data`.
#' @param facet Name of the column used to facet panels (defaults to `timepoint`).
#' @param ncol Number of facet columns (default `4`).
#' @param subset Optional vector of individual IDs to retain.
#' @param transform Logical; if `TRUE` (default), normalises each sample's taxon abundances to proportions prior to
#'   calculating Hill numbers.
#' @param scales Numeric vector of non-negative diversity orders \eqn{q} at which to evaluate \eqn{D(q)} (default
#'   `seq(0, 2, by = 0.25)`).
#' @param taxa Optional character vector of taxon column names.
#' @param colour Optional column name in `data` used to colour curves (defaults to `id`).
#' @return A `ggplot2` object.
#' @export
diversity_curve_plot = function(
  data,
  id,
  timepoint,
  facet = timepoint,
  ncol = 4L,
  subset = NULL,
  transform = TRUE,
  scales = seq(0, 2, by = 0.25),
  taxa = NULL,
  colour = NULL
) {
  if (!is.numeric(scales) || length(scales) < 1L || any(is.na(scales)) || any(scales < 0)) {
    stop("scales must be a non-empty vector of non-negative numeric diversity orders", call. = FALSE)
  }
  scales = sort(unique(as.numeric(scales)))

  meta_cols = unique(c(id, timepoint, facet, colour))
  prep = prepare_coda_data(data, meta_cols = meta_cols, taxa = taxa, subset = subset, id_col = id)
  dt = prep$dt
  taxa_cols = prep$taxa_cols

  check_transform(dt, taxa_cols, transform)
  if (isTRUE(transform)) {
    dt = normalise_rows(dt, meta_cols, taxa_cols)
  }

  data.table::setorderv(dt, c(id, timepoint))

  mat = as.matrix(dt[, .SD, .SDcols = taxa_cols])
  ren = vegan::renyi(mat, scales = scales, hill = TRUE)

  if (length(scales) == 1L) {
    hill_mat = matrix(as.numeric(ren), ncol = 1L)
  } else if (nrow(mat) == 1L) {
    hill_mat = matrix(as.numeric(ren), nrow = 1L)
  } else {
    hill_mat = as.matrix(ren)
  }

  scale_cols = as.character(scales)
  colnames(hill_mat) = scale_cols

  hill_dt = cbind(dt[, .SD, .SDcols = meta_cols], as.data.table(hill_mat))
  hill_dt[, ("curve_id") := paste0(dt[[id]], "__", seq_len(nrow(dt)))]

  long_dt = data.table::melt(
    hill_dt,
    id.vars = c(meta_cols, "curve_id"),
    measure.vars = scale_cols,
    variable.name = "q_chr",
    value.name = "D",
    variable.factor = FALSE
  )
  long_dt[, ("q") := as.numeric(long_dt[["q_chr"]])]

  col_var = if (!is.null(colour)) colour else id
  col_is_num = !is.null(colour) && is.numeric(long_dt[[colour]])

  aes_map = if (col_is_num) {
    ggplot2::aes(
      x = .data$q,
      y = .data$D,
      group = .data$curve_id,
      colour = .data[[col_var]]
    )
  } else {
    ggplot2::aes(
      x = .data$q,
      y = .data$D,
      group = .data$curve_id,
      colour = as.factor(.data[[col_var]])
    )
  }

  plot = ggplot2::ggplot(long_dt, aes_map) +
    ggplot2::geom_line(alpha = 0.7) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet)), ncol = ncol, scales = "free_y") +
    ggplot2::labs(x = "q", y = "D(q)", colour = col_var) +
    ggplot2::theme_light()

  if (col_is_num) {
    plot = plot + ggplot2::scale_colour_viridis_c()
  } else {
    plot = plot + ggplot2::scale_colour_viridis_d(na.translate = FALSE)
  }

  plot
}
