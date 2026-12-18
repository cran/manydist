.benchmark_method_labels <- function(specs) {
  labels <- rep(NA_character_, nrow(specs))

  if ("label" %in% names(specs)) {
    supplied <- as.character(specs$label)
    use_supplied <- !is.na(supplied) & nzchar(supplied)
    labels[use_supplied] <- supplied[use_supplied]
  }

  needs_label <- is.na(labels)
  is_preset <- specs$preset != "custom"

  labels[needs_label & is_preset] <- specs$preset[needs_label & is_preset]

  component_rows <- needs_label & !is_preset
  labels[component_rows] <- paste0(
    specs$method_cat[component_rows],
    " + ",
    specs$method_num[component_rows],
    ifelse(
      specs$commensurable[component_rows],
      " (commensurable)",
      " (not commensurable)"
    )
  )

  if ("block_comm" %in% names(specs)) {
    block_rows <- component_rows & vapply(specs$block_comm, isTRUE, logical(1))
    labels[block_rows] <- paste0(labels[block_rows], " [numerical block]")
  }

  make.unique(labels, sep = " #")
}

.empty_benchmark_comparisons <- function(cluster_methods = character(), mds = FALSE) {
  out <- tibble::tibble(
    method_1_id = integer(),
    method_2_id = integer(),
    method_1 = character(),
    method_2 = character(),
    mad = double(),
    relative_distance = double()
  )

  if (mds) {
    out$mds_congruence <- double()
    out$alienation <- double()
  }

  for (method in cluster_methods) {
    out[[paste0("ari_", method)]] <- double()
  }

  out
}

.benchmark_mds <- function(D, dims) {
  tryCatch(
    stats::cmdscale(D, eig = TRUE, k = dims)$points[
      , seq_len(dims), drop = FALSE
    ],
    error = function(e) e
  )
}

.benchmark_partition <- function(D, method, cluster_k, hclust_method,
                                 spectral_sigma, spectral_nstart) {
  tryCatch(
    .get_partition(
      D = D,
      method = method,
      k = cluster_k,
      hclust_method = hclust_method,
      spectral_sigma = spectral_sigma,
      spectral_nstart = spectral_nstart
    ),
    error = function(e) e
  )
}

.benchmark_pairwise_comparisons <- function(
    results,
    successful_rows,
    labels,
    dims,
    cluster_k,
    cluster_methods,
    hclust_method,
    spectral_sigma,
    spectral_nstart,
    mds = FALSE
) {
  if (length(successful_rows) < 2L) {
    return(.empty_benchmark_comparisons(
      if (is.null(cluster_k)) character() else cluster_methods,
      mds = mds
    ))
  }

  matrices <- lapply(
    results[successful_rows],
    function(x) x$to_dist() |> as.matrix()
  )

  matrix_dims <- vapply(
    matrices,
    function(D) paste(dim(D), collapse = "x"),
    character(1)
  )

  if (length(unique(matrix_dims)) != 1L ||
      any(vapply(matrices, nrow, integer(1)) !=
          vapply(matrices, ncol, integer(1)))) {
    stop(
      "Successful benchmark specifications must produce square distance ",
      "matrices with identical dimensions.",
      call. = FALSE
    )
  }

  distance_vectors <- lapply(
    matrices,
    function(D) as.numeric(stats::as.dist(D))
  )
  if (mds) {
    mds_configurations <- lapply(matrices, .benchmark_mds, dims = dims)
  }

  pairs <- utils::combn(seq_along(successful_rows), 2L)

  mad <- vapply(
    seq_len(ncol(pairs)),
    function(i) {
      first <- distance_vectors[[pairs[1L, i]]]
      second <- distance_vectors[[pairs[2L, i]]]
      valid <- is.finite(first) & is.finite(second)

      if (!any(valid)) return(NA_real_)

      mean(abs(first[valid] - second[valid]))
    },
    numeric(1)
  )

  relative_distance <- vapply(
    seq_len(ncol(pairs)),
    function(i) {
      first <- distance_vectors[[pairs[1L, i]]]
      second <- distance_vectors[[pairs[2L, i]]]
      valid <- is.finite(first) & is.finite(second)

      if (!any(valid)) return(NA_real_)

      denominator <- (
        mean(abs(first[valid])) + mean(abs(second[valid]))
      ) / 2

      if (denominator == 0) {
        return(if (mad[i] == 0) 0 else NA_real_)
      }

      mad[i] / denominator
    },
    numeric(1)
  )

  if (mds) {
    mds_congruence <- vapply(
      seq_len(ncol(pairs)),
      function(i) {
        first <- mds_configurations[[pairs[1L, i]]]
        second <- mds_configurations[[pairs[2L, i]]]

        if (inherits(first, "error") || inherits(second, "error")) {
          return(NA_real_)
        }

        value <- congruence_coeff(first, second)
        if (is.finite(value)) value else NA_real_
      },
      numeric(1)
    )

    alienation <- vapply(
      mds_congruence,
      function(value) {
        if (is.na(value)) return(NA_real_)
        sqrt(max(0, 1 - value^2))
      },
      numeric(1)
    )
  }

  comparisons <- tibble::tibble(
    method_1_id = successful_rows[pairs[1L, ]],
    method_2_id = successful_rows[pairs[2L, ]],
    method_1 = labels[successful_rows[pairs[1L, ]]],
    method_2 = labels[successful_rows[pairs[2L, ]]],
    mad = mad,
    relative_distance = relative_distance
  )

  if (mds) {
    comparisons$mds_congruence <- mds_congruence
    comparisons$alienation <- alienation
  }

  if (is.null(cluster_k)) {
    return(comparisons)
  }

  partitions <- stats::setNames(
    lapply(
      cluster_methods,
      function(method) {
        lapply(
          matrices,
          .benchmark_partition,
          method = method,
          cluster_k = cluster_k,
          hclust_method = hclust_method,
          spectral_sigma = spectral_sigma,
          spectral_nstart = spectral_nstart
        )
      }
    ),
    cluster_methods
  )

  for (method in cluster_methods) {
    method_partitions <- partitions[[method]]

    comparisons[[paste0("ari_", method)]] <- vapply(
      seq_len(ncol(pairs)),
      function(i) {
        first <- method_partitions[[pairs[1L, i]]]
        second <- method_partitions[[pairs[2L, i]]]

        if (inherits(first, "error") || inherits(second, "error")) {
          return(NA_real_)
        }

        aricode::ARI(first, second)
      },
      numeric(1)
    )
  }

  comparisons
}

#' Benchmark and compare multiple `mdist()` specifications
#'
#' Applies [mdist()] repeatedly over a tibble of distance-method
#' specifications, typically generated with [all_dist_method_specs()]. It then
#' compares every pair of successful distance specifications using distance,
#' optional MDS configuration, and optional clustering diagnostics.
#'
#' Each row of `specs` is interpreted as one valid `mdist()` configuration.
#' Preset-based and custom specifications are both supported.
#' Failed specifications are caught and returned in the output rather than
#' stopping the full benchmark.
#'
#' @param x A data frame or tibble of predictors, optionally including the
#'   response column.
#' @param response Optional response column inside `x`, supplied either
#'   unquoted or as a character string.
#' @param specs A tibble of method specifications. By default, this is generated
#'   with [all_dist_method_specs()]. It must contain the columns
#'   `preset`, `method_cat`, `method_num`, and `commensurable`. An optional
#'   logical `block_comm` column selects numerical-block commensurability for
#'   custom specifications; if the column is omitted, it defaults to `FALSE`.
#'   An optional numeric `comm_eps` column sets the variable-wise lower bound
#'   for [mdist()] by row, with `NA` for no lower bound. An optional `label`
#'   column supplies display labels for comparisons and plots.
#'   A table can be written directly or obtained by converting the named list
#'   used for [compare_lovo_mdist()] with
#'   `all_dist_method_specs(methods = variants)`. In that interface each list
#'   element becomes one candidate. Names supply labels when present; unnamed
#'   custom entries receive compact `custom_1`, `custom_2`, ... labels, while
#'   unnamed presets use their preset names. The full settings remain in the table.
#' @param dims Integer. Number of dimensions used by classical multidimensional
#'   scaling when `mds = TRUE`. Ignored, with a warning if explicitly supplied,
#'   when `mds = FALSE`.
#' @param mds Logical. Compute MDS-based congruence and alienation comparisons?
#'   The default, `FALSE`, skips MDS entirely, as in [lovo_mdist()]. Set `TRUE`
#'   to compare classical MDS configurations with `dims` dimensions.
#' @param cluster_k Optional integer. Number of clusters used for pairwise
#'   adjusted Rand indices. If `NULL`, no clustering is performed.
#' @param cluster_methods Character vector specifying the clustering methods
#'   used when `cluster_k` is supplied. Possible values are `"pam"`,
#'   `"hclust"`, and `"spectral"`.
#' @param hclust_method Character string specifying the linkage method passed
#'   to [stats::hclust()] when `"hclust"` is requested.
#' @param spectral_sigma Optional numeric value for the Gaussian affinity
#'   bandwidth used by spectral clustering. If `NULL`, the default used by
#'   [spectral_dist()] is applied.
#' @param spectral_nstart Integer. Number of random starts used by the k-means
#'   step in spectral clustering.
#'
#' @return An object of class `"MDistBenchmark"`, which is also a tibble. It
#'   contains the supplied specifications together with:
#' \describe{
#'   \item{result}{The corresponding output of [mdist()], or an error object if
#'   the specification failed.}
#'   \item{ok}{Logical indicator; `TRUE` if the run completed successfully,
#'   `FALSE` otherwise.}
#'   \item{error}{Error message for failed runs, `NA` otherwise.}
#' }
#'
#' Use `summary()` to display upper-triangular tables of pairwise diagnostics
#' and invisibly obtain their complete tibble, and [ggplot2::autoplot()] to draw
#' an annotated triangular heatmap.
#' The default print method displays a compact run overview; use
#' `tibble::as_tibble()` to inspect the complete underlying run table.
#'
#' @details
#' Preset specifications use the `preset` column and ignore `method_cat`,
#' `method_num`, and `commensurable`. Component specifications are evaluated as
#' `preset = "custom"` and use `method_cat`, `method_num`, and
#' `commensurable`.
#'
#' Pairwise mean absolute difference (`mad`) is computed from the lower
#' triangle of each dissimilarity matrix. The symmetric relative distance is
#' defined as
#' \deqn{
#'   \frac{2\,\mathrm{mean}(|d_a-d_b|)}
#'        {\mathrm{mean}(|d_a|)+\mathrm{mean}(|d_b|)}.
#' }
#' With `mds = TRUE`, classical multidimensional scaling configurations are compared using
#' [congruence_coeff()]. The corresponding alienation coefficient is
#' \eqn{\sqrt{1-c^2}}. With `mds = FALSE`, no MDS fitting is performed and
#' `mds_congruence` and `alienation` are absent from the comparisons, summaries,
#' and available plot metrics. Clustering diagnostics are controlled independently
#' through `cluster_k`.
#'
#' When `cluster_k` is supplied, each requested clustering method is applied
#' once to every successful distance specification. Partitions produced by the
#' same clustering method are then compared pairwise using the adjusted Rand
#' index. When `cluster_k = NULL`, no clustering is performed and no ARI
#' columns are included in the comparisons.
#'
#' @examples
#' if (requireNamespace("palmerpenguins", quietly = TRUE)) {
#'   data("penguins", package = "palmerpenguins")
#'
#'   penguins_small <- palmerpenguins::penguins |>
#'     dplyr::select(
#'       species, bill_length_mm, bill_depth_mm, flipper_length_mm,
#'       body_mass_g, island, sex
#'     ) |>
#'     tidyr::drop_na()
#'
#'   specs <- all_dist_method_specs(
#'     preset = c("gower", "u_indep", "u_dep")
#'   )
#'
#'   res <- benchmark_mdist(
#'     penguins_small,
#'     response = species,
#'     specs = specs,
#'     mds = TRUE
#'   )
#'
#'   res
#'   pairwise_results <- summary(res)
#'   ggplot2::autoplot(res, metric = "relative_distance")
#' }
#'
#' @export
benchmark_mdist <- function(
    x,
    response = NULL,
    specs = all_dist_method_specs(),
    dims = 2,
    cluster_k = NULL,
    cluster_methods = c("pam", "hclust", "spectral"),
    hclust_method = "average",
    spectral_sigma = NULL,
    spectral_nstart = 50,
    mds = FALSE
) {
  x <- tibble::as_tibble(x)
  specs <- tibble::as_tibble(specs)
  # Ignore the redundant field in grids created by earlier versions.
  specs$spec_type <- NULL

  needed <- c(
    "preset",
    "method_cat", "method_num", "commensurable"
  )

  missing_cols <- setdiff(needed, names(specs))
  if (length(missing_cols) > 0) {
    stop(
      "`specs` is missing required column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  if (!is.character(specs$preset) || anyNA(specs$preset) ||
      any(!nzchar(specs$preset))) {
    stop("`preset` must contain nonmissing, nonempty preset names; use \"custom\" for explicit settings.",
         call. = FALSE)
  }

  if (!is.logical(mds) || length(mds) != 1L || is.na(mds)) {
    stop("`mds` must be a single TRUE/FALSE value.", call. = FALSE)
  }
  if (mds) {
    if (!is.numeric(dims) || length(dims) != 1L || !is.finite(dims) ||
        dims != floor(dims) || dims < 1L || dims >= nrow(x)) {
      stop("`dims` must be a single integer between 1 and nrow(x) - 1.",
           call. = FALSE)
    }
    dims <- as.integer(dims)
  } else {
    if (!missing(dims)) {
      warning("`dims` is ignored when `mds = FALSE`.", call. = FALSE)
    }
    dims <- NULL
  }

  cluster_methods <- unique(cluster_methods)
  valid_methods <- c("pam", "hclust", "spectral")

  if (!is.character(cluster_methods) ||
      !all(cluster_methods %in% valid_methods)) {
    stop(
      "`cluster_methods` must be a subset of ",
      "c('pam', 'hclust', 'spectral').",
      call. = FALSE
    )
  }

  if (!is.null(cluster_k)) {
    if (!is.numeric(cluster_k) || length(cluster_k) != 1L ||
        is.na(cluster_k) || cluster_k != as.integer(cluster_k)) {
      stop("`cluster_k` must be a single integer or NULL.", call. = FALSE)
    }
    cluster_k <- as.integer(cluster_k)

    if (cluster_k < 2L || cluster_k >= nrow(x)) {
      stop(
        "`cluster_k` must be an integer between 2 and nrow(x) - 1.",
        call. = FALSE
      )
    }

    if (length(cluster_methods) == 0L) {
      stop(
        "`cluster_methods` must contain at least one method when ",
        "`cluster_k` is supplied.",
        call. = FALSE
      )
    }
  }

  response_name <- NULL
  response_quo <- rlang::enquo(response)

  if (!rlang::quo_is_null(response_quo)) {
    response_expr <- rlang::quo_get_expr(response_quo)

    if (rlang::is_string(response_expr)) {
      response_name <- response_expr
    } else {
      response_name <- rlang::as_name(response_expr)
    }

    if (!response_name %in% names(x)) {
      stop("`response` must name a column inside `x`.", call. = FALSE)
    }
  }

  calculation_specs <- specs[needed]
  calculation_specs$block_comm <- specs[["block_comm"]] %||% rep(FALSE, nrow(specs))
  calculation_specs$comm_eps <- specs[["comm_eps"]] %||% rep(NA_real_, nrow(specs))
  results <- purrr::pmap(
    calculation_specs,
    function(preset, method_cat, method_num, commensurable, block_comm, comm_eps) {
      tryCatch(
        {
          if (is.na(comm_eps) && !is.nan(comm_eps)) comm_eps <- NULL
          if (!identical(preset, "custom")) {
            if (is.null(response_name)) {
              mdist(
                x = x,
                comm_eps = comm_eps,
                preset = preset
              )
            } else {
              mdist(
                x = x,
                response = response_name,
                comm_eps = comm_eps,
                preset = preset
              )
            }
          } else {
            if (is.null(response_name)) {
              mdist(
                x = x,
                preset = "custom",
                method_cat = method_cat,
                method_num = method_num,
                block_comm = block_comm,
                comm_eps = comm_eps,
                commensurable = commensurable
              )
            } else {
              mdist(
                x = x,
                response = response_name,
                preset = "custom",
                method_cat = method_cat,
                method_num = method_num,
                block_comm = block_comm,
                comm_eps = comm_eps,
                commensurable = commensurable
              )
            }
          }
        },
        error = function(e) e
      )
    }
  )

  out <- specs |>
    dplyr::mutate(
      result = results,
      ok = !purrr::map_lgl(.data$result, inherits, what = "error"),
      error = purrr::map_chr(
        .data$result,
        ~ if (inherits(.x, "error")) conditionMessage(.x) else NA_character_
      )
    )

  labels <- .benchmark_method_labels(specs)
  successful_rows <- which(out$ok)

  comparisons <- .benchmark_pairwise_comparisons(
    results = results,
    successful_rows = successful_rows,
    labels = labels,
    mds = mds,
    dims = dims,
    cluster_k = cluster_k,
    cluster_methods = cluster_methods,
    hclust_method = hclust_method,
    spectral_sigma = spectral_sigma,
    spectral_nstart = spectral_nstart
  )

  attr(out, "comparisons") <- comparisons
  attr(out, "method_labels") <- labels
  attr(out, "benchmark_parameters") <- list(
    mds = mds,
    dims = dims,
    cluster_k = cluster_k,
    cluster_methods = if (is.null(cluster_k)) character() else cluster_methods,
    hclust_method = hclust_method,
    spectral_sigma = spectral_sigma,
    spectral_nstart = spectral_nstart
  )
  class(out) <- c("MDistBenchmark", class(out))

  out
}

#' @export
print.MDistBenchmark <- function(x, ..., n = 10L, width = NULL) {
  labels <- attr(x, "method_labels")
  required <- c(
    "preset", "method_cat", "method_num", "commensurable",
    "result", "ok", "error"
  )

  # Let tibble handle objects transformed with select/filter or other verbs
  # that no longer contain the complete benchmark result.
  complete <- all(required %in% names(x)) && length(labels) == nrow(x)
  unchanged <- complete && identical(labels, .benchmark_method_labels(x))

  if (!unchanged) {
    return(print(tibble::as_tibble(x), ..., n = n, width = width))
  }

  comparisons <- attr(x, "comparisons")
  n_comparisons <- if (is.data.frame(comparisons)) nrow(comparisons) else 0L
  n_successful <- sum(x$ok, na.rm = TRUE)
  n_failed <- sum(!x$ok, na.rm = TRUE)

  params <- attr(x, "benchmark_parameters")
  clustering <- if (is.null(params$cluster_k)) {
    "not requested"
  } else {
    paste0(
      paste(toupper(params$cluster_methods), collapse = ", "),
      " (k = ", params$cluster_k, ")"
    )
  }

  cat("MDistBenchmark\n")
  cat("  specifications : ", nrow(x), "\n", sep = "")
  cat("  successful     : ", n_successful, "\n", sep = "")
  cat("  failed         : ", n_failed, "\n", sep = "")
  cat("  comparisons    : ", n_comparisons, "\n", sep = "")
  has_mds <- isTRUE(params$mds) ||
    (is.null(params$mds) && "mds_congruence" %in% names(comparisons))
  cat("  MDS diagnostics: ", if (has_mds) paste0(params$dims, " dimensions") else "not computed",
      "\n", sep = "")
  cat("  clustering     : ", clustering, "\n\n", sep = "")

  methods <- tibble::tibble(
    id = seq_len(nrow(x)),
    method = labels,
    status = ifelse(x$ok, "successful", "failed")
  )

  cat("Methods:\n")
  print(methods, ..., n = n, width = width)

  if (n_failed > 0L) {
    failed <- which(!x$ok)
    failures <- tibble::tibble(
      id = failed,
      method = labels[failed],
      error = x$error[failed]
    )

    cat("\nFailures:\n")
    print(failures, ..., n = n, width = width)
  }

  cat(
    "\nUse `tibble::as_tibble(x)` for the full run table and ",
    "`summary(x)` for pairwise diagnostics.\n",
    sep = ""
  )

  invisible(x)
}

#' Summarize a distance benchmark
#'
#' Displays the pairwise diagnostics already computed by [benchmark_mdist()],
#' without refitting distances or recomputing diagnostics.
#' The structurally empty first column and final row of each upper-triangular
#' display are omitted. The first method remains a row, the final method remains
#' a column, and no pairwise results are removed.
#'
#' @param object An object returned by [benchmark_mdist()].
#' @param metric Character vector selecting diagnostics to display. `NULL`
#'   (the default) displays all available diagnostics. Choices include `"mad"`,
#'   `"relative_distance"`, `"mds_congruence"`, `"alienation"`, and available
#'   ARI columns such as `"ari_pam"`. `"ari"` selects all available ARI columns.
#'   MDS metrics are available only if the benchmark used `mds = TRUE`.
#' @param digits Number of decimal places in the displayed tables.
#' @param ... Additional arguments passed to the matrix print method.
#' @param n Maximum number of methods to display in each table. The default,
#'   `Inf`, displays every successful method. The returned tibble is not limited.
#'   The count includes both endpoint methods: the first appears only as a row,
#'   and the final method only as a column.
#'   With `n = 1`, no off-diagonal table can be displayed.
#' @param width Width of the printed output; `NULL` uses the default width.
#'
#' @return Invisibly returns the complete tibble with one row per unique pair
#'   of successful specifications, regardless of `metric`, `digits`, or `n`.
#'   Columns include the method labels, MAD, symmetric relative distance,
#'   MDS congruence and alienation when requested, and any requested clustering ARIs.
#'   If fewer than two specifications succeed, the tibble has zero rows.
#'
#' @examples
#' \dontrun{
#' pairwise_results <- summary(benchmark_result)
#' summary(benchmark_result, metric = "relative_distance")
#' summary(benchmark_result, metric = c("alienation", "ari"))
#' }
#' @md
#' @export
summary.MDistBenchmark <- function(object, metric = NULL, digits = 3L,
                                   ..., n = Inf, width = NULL) {
  comparisons <- attr(object, "comparisons")
  if (!is.data.frame(comparisons)) {
    stop("The benchmark object has no pairwise diagnostics.", call. = FALSE)
  }

  available <- setdiff(names(comparisons),
                       c("method_1_id", "method_2_id", "method_1", "method_2"))
  if (is.null(metric)) metric <- available
  if (!is.character(metric) || length(metric) == 0L || anyNA(metric)) {
    stop("`metric` must be NULL or a non-empty character vector.", call. = FALSE)
  }
  if ("ari" %in% metric) {
    ari <- grep("^ari_", available, value = TRUE)
    if (!length(ari)) {
      stop("No ARI metrics are available in this benchmark.", call. = FALSE)
    }
    metric <- unlist(lapply(metric, function(x) if (x == "ari") ari else x),
                     use.names = FALSE)
  }
  unknown <- setdiff(metric, available)
  if (any(unknown %in% c("mds_congruence", "alienation"))) {
    stop("MDS diagnostics were not computed. Re-run with `mds = TRUE`.", call. = FALSE)
  }
  if (length(unknown)) {
    stop("Unknown benchmark metric: ", paste(unknown, collapse = ", "),
         ". Available metrics: ", paste(available, collapse = ", "),
         call. = FALSE)
  }
  metric <- unique(metric)
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0 || digits > 15 || digits != floor(digits)) {
    stop("`digits` must be an integer between 0 and 15.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 ||
      (is.finite(n) && n != floor(n))) {
    stop("`n` must be a positive integer or Inf.", call. = FALSE)
  }
  if (!is.null(width)) {
    if (!is.numeric(width) || length(width) != 1L || !is.finite(width) ||
        width < 10 || width > 10000 || width != floor(width)) {
      stop("`width` must be NULL or an integer between 10 and 10000.",
           call. = FALSE)
    }
    old_options <- options(width = as.integer(width))
    on.exit(options(old_options), add = TRUE)
  }

  cat("Summary of MDistBenchmark\n")
  cat("  specifications : ", nrow(object), "\n", sep = "")
  cat("  successful     : ", sum(object$ok, na.rm = TRUE), "\n", sep = "")
  cat("  failed         : ", sum(!object$ok, na.rm = TRUE), "\n", sep = "")
  cat("  comparisons    : ", nrow(comparisons), "\n\n", sep = "")

  if (nrow(comparisons) == 0L) {
    cat("No pairwise diagnostics are available.\n")
  } else {
    ids <- which(object$ok)
    labels <- attr(object, "method_labels")[ids]
    shown <- seq_len(min(length(ids), n))
    cat("Pairwise diagnostics (upper triangle; diagonal omitted):\n")
    if (length(shown) < 2L) {
      cat("At least two methods must be displayed for a pairwise table; use n >= 2.\n")
    } else {
      for (measure in metric) {
        table <- matrix("", length(ids), length(ids),
                        dimnames = list(labels, labels))
        row <- match(comparisons$method_1_id, ids)
        column <- match(comparisons$method_2_id, ids)
        values <- comparisons[[measure]]
        cells <- ifelse(is.na(values), "NA", formatC(values, format = "f",
                                                     digits = digits))
        table[cbind(pmin(row, column), pmax(row, column))] <- cells
        cat("\n", measure, ":\n", sep = "")
        print(noquote(table[utils::head(shown, -1L), utils::tail(shown, -1L), drop = FALSE]),
              ..., right = TRUE)
      }
    }
    if (length(shown) < length(ids)) {
      cat("\nShowing ", length(shown), " of ", length(ids),
          " successful methods; use n = Inf to display all.\n", sep = "")
    }
  }

  invisible(comparisons)
}

#' Plot pairwise distance benchmark comparisons
#'
#' Draws an annotated triangular heatmap of the pairwise diagnostics from
#' [benchmark_mdist()].
#'
#' @details
#' The default fill gradient runs from coral (`#E76F51`) for lower values to
#' blue (`#008CFF`) for higher values, with regular-weight white cell labels. To use
#' another palette, add a fill scale to the returned plot.
#' Self-comparisons on the main diagonal are left blank. ARI plots use fixed
#' colour limits of 0 and 1, so the same ARI has the same colour across plots.
#' Negative ARIs retain their numerical labels but use the low-end colour.
#' The structurally empty first column and final row are omitted. The first
#' method remains on the row axis, the final method on the column axis, and all
#' pairwise values are retained, including in facets.
#'
#' @param object An object returned by [benchmark_mdist()].
#' @param metric Character string selecting `"mad"`, `"relative_distance"`,
#'   `"mds_congruence"`, `"alienation"`, or `"ari"`. A specific ARI column,
#'   such as `"ari_pam"`, can also be supplied.
#'   `"mds_congruence"` and `"alienation"` require a benchmark fitted with
#'   `mds = TRUE`.
#' @param cluster_method Optional clustering method used when `metric = "ari"`.
#'   If `NULL`, all available ARI metrics are shown, with one facet per
#'   clustering method.
#' @param digits Number of decimal places used for cell labels.
#' @param ... Currently unused.
#'
#' @return A `ggplot` object.
#'
#' @exportS3Method ggplot2::autoplot MDistBenchmark
autoplot.MDistBenchmark <- function(
    object,
    metric = c(
      "relative_distance", "mad", "alienation", "mds_congruence", "ari"
    ),
    cluster_method = NULL,
    digits = 2,
    ...
) {
  if (missing(metric)) metric <- "relative_distance"
  metric <- match.arg(
    metric,
    choices = c(
      "relative_distance", "mad", "alienation", "mds_congruence", "ari",
      "ari_pam", "ari_hclust", "ari_spectral"
    )
  )

  if (metric %in% c("mds_congruence", "alienation") &&
      !metric %in% names(attr(object, "comparisons"))) {
    stop("MDS diagnostics were not computed. Re-run with `mds = TRUE`.", call. = FALSE)
  }

  if (startsWith(metric, "ari_")) {
    cluster_method <- sub("^ari_", "", metric)
    metric <- "ari"
  }

  if (!is.numeric(digits) || length(digits) != 1L || is.na(digits) ||
      digits != as.integer(digits) || digits < 0L) {
    stop("`digits` must be a single non-negative integer.", call. = FALSE)
  }
  digits <- as.integer(digits)

  comparisons <- attr(object, "comparisons")
  successful_labels <- attr(object, "method_labels")[object$ok]

  if (length(successful_labels) < 2L || nrow(comparisons) == 0L) {
    stop(
      "At least two successful distance specifications are required to plot ",
      "pairwise comparisons.",
      call. = FALSE
    )
  }

  ari_columns <- grep("^ari_", names(comparisons), value = TRUE)

  if (identical(metric, "ari")) {
    if (length(ari_columns) == 0L) {
      stop(
        "No ARI metrics are available. Re-run `benchmark_mdist()` with a ",
        "non-NULL `cluster_k`.",
        call. = FALSE
      )
    }

    if (!is.null(cluster_method)) {
      requested <- paste0("ari_", cluster_method)
      if (!requested %in% ari_columns) {
        stop(
          "ARI results are not available for clustering method `",
          cluster_method,
          "`.",
          call. = FALSE
        )
      }
      ari_columns <- requested
    }

    plot_data <- tidyr::pivot_longer(
      comparisons,
      cols = dplyr::all_of(ari_columns),
      names_to = "cluster_method",
      values_to = "value"
    ) |>
      dplyr::mutate(
        cluster_method = factor(
          sub("^ari_", "", .data$cluster_method),
          levels = sub("^ari_", "", ari_columns),
          labels = toupper(sub("^ari_", "", ari_columns))
        )
      )

    metric_label <- "Adjusted Rand index"
    facet_ari <- length(unique(plot_data$cluster_method)) > 1L
  } else {
    if (!metric %in% names(comparisons)) {
      stop("Metric `", metric, "` is not available.", call. = FALSE)
    }

    plot_data <- comparisons |>
      dplyr::transmute(
        method_1 = .data$method_1,
        method_2 = .data$method_2,
        value = .data[[metric]]
      )
    metric_label <- switch(
      metric,
      mad = "Mean absolute difference",
      relative_distance = "Relative distance",
      mds_congruence = "MDS congruence",
      alienation = "Alienation coefficient"
    )
    facet_ari <- FALSE
  }

  plot_data <- plot_data |>
    dplyr::mutate(
      x_method = factor(.data$method_2, levels = utils::tail(successful_labels, -1L)),
      y_method = factor(.data$method_1, levels = rev(utils::head(successful_labels, -1L))),
      cell_label = ifelse(
        is.na(.data$value),
        "",
        sprintf(paste0("%.", digits, "f"), .data$value)
      )
    )

  plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = .data$x_method,
      y = .data$y_method,
      fill = .data$value
    )
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$cell_label),
      size = 3,
      colour = "white",
      fontface = "plain"
    ) +
    ggplot2::scale_fill_gradient(
      low = "#E76F51",
      high = "#008CFF",
      name = metric_label,
      limits = if (identical(metric, "ari")) c(0, 1) else NULL,
      oob = function(x, range) pmax(range[1], pmin(range[2], x))
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::coord_equal() +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )

  if (facet_ari) {
    plot <- plot +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$cluster_method)
      )
  }

  plot
}
