#' Centred Log-Ratio Transformation
#'
#' Computes the centred log-ratio (CLR) transformation of a composition or matrix of compositions (samples in rows,
#' taxa in columns). If zero values are present, a positive pseudocount is added prior to taking logarithms.
#'
#' @name clr
#' @param x A numeric vector, matrix, or data frame of non-negative abundances.
#' @param pseudocount Positive value added to all entries when zeros are present (default `1`). Set to `0` to
#'   disallow zeros without replacement.
#' @return A numeric vector or matrix of CLR-transformed values with the same dimensions as `x`.
#' @export
clr = function(x, pseudocount = 1) {
  is_vec = is.null(dim(x))
  mat = if (is_vec) matrix(as.numeric(x), nrow = 1L) else as.matrix(x)

  if (!is.numeric(mat) || any(mat < 0, na.rm = TRUE)) {
    stop("x must contain non-negative numeric values", call. = FALSE)
  }

  if (any(mat == 0, na.rm = TRUE)) {
    if (length(pseudocount) != 1L || !is.finite(pseudocount) || pseudocount <= 0) {
      stop("Zero values detected; supply a positive pseudocount or use rclr()", call. = FALSE)
    }

    row_totals = rowSums(mat, na.rm = TRUE)
    max_total = if (length(row_totals) > 0L) max(row_totals) else 0
    if (is.finite(max_total) && max_total > 0 && max_total <= 1 + 1e-6 && pseudocount >= 0.1) {
      warning(
        sprintf(
          "Input rows sum to <= 1 (proportions); adding pseudocount = %g may distort log-ratios. Supply counts, a smaller pseudocount, or use rclr()",
          pseudocount
        ),
        call. = FALSE
      )
    }

    mat = mat + pseudocount
  }

  log_mat = log(mat)
  res = log_mat - rowMeans(log_mat)

  if (is_vec) {
    res = as.numeric(res)
    names(res) = names(x)
  } else {
    dimnames(res) = dimnames(mat)
  }

  res
}

#' Robust Centred Log-Ratio Transformation
#'
#' Computes the robust centred log-ratio (rCLR) transformation of Martino et al. (2019). For each sample, the
#' geometric mean is calculated strictly over the observed positive taxa, leaving zero entries as `NA` so that no
#' arbitrary pseudocount is introduced prior to matrix completion.
#'
#' @name rclr
#' @param x A numeric vector, matrix, or data frame of non-negative abundances (samples in rows, taxa in columns).
#' @return A numeric vector or matrix of rCLR-transformed values with `NA` at zero entries.
#' @export
rclr = function(x) {
  is_vec = is.null(dim(x))
  mat = if (is_vec) matrix(as.numeric(x), nrow = 1L) else as.matrix(x)

  if (!is.numeric(mat) || any(mat < 0, na.rm = TRUE)) {
    stop("x must contain non-negative numeric values", call. = FALSE)
  }

  res = matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  pos = !is.na(mat) & mat > 0

  if (any(pos)) {
    res[pos] = log(mat[pos])
    rm = rowMeans(res, na.rm = TRUE)
    rm[is.nan(rm)] = NA_real_
    res = res - rm
  }

  if (is_vec) {
    res = as.numeric(res)
    names(res) = names(x)
  }

  res
}
