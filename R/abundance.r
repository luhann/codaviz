#' Plot Longitudinal Relative Abundances by Individual
#'
#' Creates a facetted stacked barplot of relative abundances for each individual ordered chronologically across time
#' points. Accepts either raw non-negative counts (normalised automatically when `transform = TRUE`) or pre-computed
#' proportions, as well as `phyloseq` objects.
#'
#' @name individual_abundance_plot
#' @param data A `data.frame`, `data.table`, or `phyloseq` object containing taxon abundances and sample metadata.
#' @param id Name of the individual identifier column in `data`.
#' @param timepoint Name of the time point column in `data`.
#' @param subset Optional vector of individual IDs to retain.
#' @param transform Logical; if `TRUE` (default), normalises each sample's taxon abundances to sum to `1`.
#' @param ncol Number of facet columns (default `1`).
#' @param taxa Optional character vector of taxon column names. If `NULL`, all numeric columns other than `id` and
#'   `timepoint` are treated as taxa.
#' @param top_taxa Optional integer; if supplied, retains the `top_taxa` highest-mean-abundance taxa and aggregates
#'   remaining taxa into `"Other"`.
#' @param show_legend Logical; whether to display the taxon colour legend. If `NULL` (default), displays the legend
#'   when `top_taxa` is used or when 25 or fewer taxa are plotted, and hides it otherwise.
#' @return A `ggplot2` object.
#' @export
individual_abundance_plot = function(
  data,
  id,
  timepoint,
  subset = NULL,
  transform = TRUE,
  ncol = 1L,
  taxa = NULL,
  top_taxa = NULL,
  show_legend = NULL
) {
  meta_cols = c(id, timepoint)
  prep = prepare_coda_data(data, meta_cols = meta_cols, taxa = taxa, subset = subset, id_col = id)
  dt = prep$dt
  taxa_cols = prep$taxa_cols

  check_transform(dt, taxa_cols, transform)
  if (isTRUE(transform)) {
    dt = normalise_rows(dt, meta_cols, taxa_cols)
  }

  data.table::setorderv(dt, c(id, timepoint))

  agg = aggregate_top_taxa(dt, meta_cols, taxa_cols, top_taxa)
  dt = agg$dt
  taxa_cols = agg$taxa_cols

  if (is.null(show_legend)) {
    show_legend = !is.null(top_taxa) || length(taxa_cols) <= 25L
  }

  long_dt = data.table::melt(
    dt,
    id.vars = meta_cols,
    measure.vars = taxa_cols,
    variable.name = "taxon",
    value.name = "abundance",
    variable.factor = TRUE
  )

  plot = ggplot2::ggplot(
    long_dt,
    ggplot2::aes(x = .data[[timepoint]], y = .data$abundance, fill = .data$taxon)
  ) +
    ggplot2::geom_col(position = ggplot2::position_fill(), width = 0.9) +
    ggplot2::facet_wrap(stats::as.formula(paste("~", id)), ncol = ncol) +
    ggplot2::labs(
      x = tools::toTitleCase(timepoint),
      y = "Relative Abundance",
      fill = "Taxon"
    ) +
    ggplot2::scale_fill_viridis_d() +
    ggplot2::theme_light()

  if (!isTRUE(show_legend)) {
    plot = plot + ggplot2::guides(fill = "none")
  }

  plot
}


#' Plot Longitudinal Iris Relative Abundance Charts by Individual
#'
#' Creates a facetted polar ("iris") relative abundance barplot for each individual ordered clockwise across time
#' points. Accepts either raw counts (normalised automatically when `transform = TRUE`) or relative abundances, as
#' well as `phyloseq` objects.
#'
#' @name iris_plot
#' @param data A `data.frame`, `data.table`, or `phyloseq` object containing taxon abundances and sample metadata.
#' @param id Name of the individual identifier column in `data`.
#' @param timepoint Name of the time point column in `data`.
#' @param subset Optional vector of individual IDs to retain.
#' @param transform Logical; if `TRUE` (default), normalises each sample's taxon abundances to sum to `1`.
#' @param ncol Number of facet columns (default `1`).
#' @param taxa Optional character vector of taxon column names. If `NULL`, all numeric columns other than `id` and
#'   `timepoint` are treated as taxa.
#' @param top_taxa Optional integer; if supplied, retains the `top_taxa` highest-mean-abundance taxa and aggregates
#'   remaining taxa into `"Other"`.
#' @param show_legend Logical; whether to display the taxon colour legend. If `NULL` (default), displays the legend
#'   when `top_taxa` is used or when 25 or fewer taxa are plotted, and hides it otherwise.
#' @param inner_radius Proportion of radial radius reserved for the central iris hole (`0` to `< 1`, default `0.35`).
#' @return A `ggplot2` object.
#' @export
iris_plot = function(
  data,
  id,
  timepoint,
  subset = NULL,
  transform = TRUE,
  ncol = 1L,
  taxa = NULL,
  top_taxa = NULL,
  show_legend = NULL,
  inner_radius = 0.35
) {
  if (!is.numeric(inner_radius) || length(inner_radius) != 1L || is.na(inner_radius) ||
      inner_radius < 0 || inner_radius >= 1) {
    stop("inner_radius must be a single numeric value in [0, 1)", call. = FALSE)
  }

  plot = individual_abundance_plot(
    data = data,
    id = id,
    timepoint = timepoint,
    subset = subset,
    transform = transform,
    ncol = ncol,
    taxa = taxa,
    top_taxa = top_taxa,
    show_legend = show_legend
  ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8)
    )

  if ("coord_radial" %in% getNamespaceExports("ggplot2")) {
    plot = plot + ggplot2::coord_radial(
      theta = "x",
      start = 0,
      inner.radius = inner_radius,
      expand = FALSE,
      clip = "off"
    )
  } else {
    plot = plot +
      ggplot2::coord_polar(direction = 1, start = 0, clip = "off") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = c(inner_radius, 0)))
  }

  plot
}
