# R/lovo_mdist_compare.R

MDistLOVOCompare <- R6::R6Class(
  "MDistLOVOCompare",
  public = list(
    results = NULL,
    methods = NULL,
    mds     = NULL,
    dims    = NULL,
    n_obs   = NULL,

    initialize = function(results, methods, mds = FALSE, dims = 2,
                          n_obs = NA_integer_) {
      self$results <- tibble::as_tibble(results)
      self$methods <- methods
      self$mds     <- mds
      self$dims    <- if (isTRUE(mds)) dims else NULL
      self$n_obs   <- n_obs
    },

    print = function(...) {
      cat("MDistLOVOCompare object\n")
      cat("  methods:", paste(names(self$methods), collapse = ", "), "\n")
      if (isTRUE(self$mds)) {
        cat("  MDS diagnostics :", self$dims, "dimensions\n")
      } else {
        cat("  MDS diagnostics : not computed\n")
      }
      cat("  n_obs  :", self$n_obs, "\n")
      cat("  rows   :", nrow(self$results), "\n\n")

      r <- self$results

      has_pam <- "pam_importance" %in% names(r) && !all(is.na(r$pam_importance))
      has_hclust <- "hclust_importance" %in% names(r) && !all(is.na(r$hclust_importance))
      has_spectral <- "spectral_importance" %in% names(r) && !all(is.na(r$spectral_importance))

      ord_metric <- if ("relative_distance" %in% names(r)) "relative_distance" else "mad_importance"

      top_cols <- c("method", "variable")
      if ("variable_type" %in% names(r)) {
        top_cols <- c(top_cols, "variable_type")
      }
      if ("relative_distance" %in% names(r)) {
        top_cols <- c(top_cols, "relative_distance")
      }
      top_cols <- c(top_cols, "mad_importance")

      if (has_pam) {
        top_cols <- c(top_cols, "pam_importance")
      }
      if (has_hclust) {
        top_cols <- c(top_cols, "hclust_importance")
      }
      if (has_spectral) {
        top_cols <- c(top_cols, "spectral_importance")
      }

      top <- r |>
        dplyr::group_by(method) |>
        dplyr::slice_max(order_by = .data[[ord_metric]], n = 3, with_ties = FALSE) |>
        dplyr::ungroup() |>
        dplyr::select(dplyr::all_of(top_cols))

      cat("Top variables within each method:\n")
      if (nrow(top) == 0) {
        cat("  no finite LOVO importance values available\n")
      } else {
        print(top, n = min(nrow(top), 12))
      }

      invisible(self)
    },

    summary = function(...) {
      r <- self$results

      out <- r |>
        dplyr::group_by(method) |>
        dplyr::summarise(
          mad_min  = min(mad_importance, na.rm = TRUE),
          mad_max  = max(mad_importance, na.rm = TRUE),
          mad_mean = mean(mad_importance, na.rm = TRUE),

          rel_min  = min(.data$relative_distance, na.rm = TRUE),
          rel_max  = max(.data$relative_distance, na.rm = TRUE),
          rel_mean = mean(.data$relative_distance, na.rm = TRUE),
          .groups = "drop"
        )

      mds_metric <- if ("mds_congruence" %in% names(r)) {
        "mds_congruence"
      } else if ("cc_importance" %in% names(r)) {
        "cc_importance"
      } else {
        NULL
      }

      if (!is.null(mds_metric) && "ac_importance" %in% names(r) &&
          !all(is.na(r[[mds_metric]]))) {
        out <- out |>
          dplyr::left_join(
            r |>
              dplyr::group_by(method) |>
              dplyr::summarise(
                mds_min  = min(.data[[mds_metric]], na.rm = TRUE),
                mds_max  = max(.data[[mds_metric]], na.rm = TRUE),
                mds_mean = mean(.data[[mds_metric]], na.rm = TRUE),
                ac_min   = min(ac_importance, na.rm = TRUE),
                ac_max   = max(ac_importance, na.rm = TRUE),
                ac_mean  = mean(ac_importance, na.rm = TRUE),
                .groups = "drop"
              ),
            by = "method"
          )
      }

      if ("ari_pam" %in% names(r) && !all(is.na(r$ari_pam))) {
        out <- out |>
          dplyr::left_join(
            r |>
              dplyr::group_by(method) |>
              dplyr::summarise(
                ari_pam_min  = min(ari_pam, na.rm = TRUE),
                ari_pam_max  = max(ari_pam, na.rm = TRUE),
                ari_pam_mean = mean(ari_pam, na.rm = TRUE),
                pam_imp_min  = min(pam_importance, na.rm = TRUE),
                pam_imp_max  = max(pam_importance, na.rm = TRUE),
                pam_imp_mean = mean(pam_importance, na.rm = TRUE),
                .groups = "drop"
              ),
            by = "method"
          )
      }

      if ("ari_hclust" %in% names(r) && !all(is.na(r$ari_hclust))) {
        out <- out |>
          dplyr::left_join(
            r |>
              dplyr::group_by(method) |>
              dplyr::summarise(
                ari_hclust_min  = min(ari_hclust, na.rm = TRUE),
                ari_hclust_max  = max(ari_hclust, na.rm = TRUE),
                ari_hclust_mean = mean(ari_hclust, na.rm = TRUE),
                hclust_imp_min  = min(hclust_importance, na.rm = TRUE),
                hclust_imp_max  = max(hclust_importance, na.rm = TRUE),
                hclust_imp_mean = mean(hclust_importance, na.rm = TRUE),
                .groups = "drop"
              ),
            by = "method"
          )
      }

      if ("ari_spectral" %in% names(r) && !all(is.na(r$ari_spectral))) {
        out <- out |>
          dplyr::left_join(
            r |>
              dplyr::group_by(method) |>
              dplyr::summarise(
                ari_spectral_min  = min(ari_spectral, na.rm = TRUE),
                ari_spectral_max  = max(ari_spectral, na.rm = TRUE),
                ari_spectral_mean = mean(ari_spectral, na.rm = TRUE),
                spectral_imp_min  = min(spectral_importance, na.rm = TRUE),
                spectral_imp_max  = max(spectral_importance, na.rm = TRUE),
                spectral_imp_mean = mean(spectral_importance, na.rm = TRUE),
                .groups = "drop"
              ),
            by = "method"
          )
      }

      cat("Summary of MDistLOVOCompare\n")
      cat("  methods:", paste(names(self$methods), collapse = ", "), "\n")
      if (isTRUE(self$mds)) {
        cat("  MDS diagnostics :", self$dims, "dimensions\n")
      } else {
        cat("  MDS diagnostics : not computed\n")
      }
      cat("  n_obs  :", self$n_obs, "\n\n")
      print(out, n = nrow(out))
      invisible(out)
    },

    autoplot = function(metric = c("relative_distance", "mad_importance",
                                   "mds_congruence", "ac_importance",
                                   "cc_importance",
                                   "ari_pam", "ari_hclust", "ari_spectral",
                                   "pam_importance", "hclust_importance", "spectral_importance"),
                        reorder = FALSE,
                        top_n = NULL) {
      metric <- match.arg(metric)

      metric_label <- switch(
        metric,
        relative_distance = "Relative distance",
        mad_importance    = "MAD importance",
        mds_congruence    = "MDS congruence",
        ac_importance     = "Alienation coefficient",
        cc_importance     = "Congruence coefficient",
        ari_pam           = "ARI vs full PAM partition",
        ari_hclust        = "ARI vs full HCLUST partition",
        ari_spectral      = "ARI vs full spectral partition",
        pam_importance    = "PAM importance (1 - ARI)",
        hclust_importance = "HCLUST importance (1 - ARI)",
        spectral_importance = "Spectral importance (1 - ARI)"
      )

      df <- self$results

      if (!(metric %in% names(df))) {
        if (metric %in% c("mds_congruence", "cc_importance", "ac_importance") &&
            !isTRUE(self$mds)) {
          stop(
            sprintf(
              "Metric '%s' is unavailable because MDS diagnostics were not computed. Re-run with `mds = TRUE`.",
              metric
            ),
            call. = FALSE
          )
        }
        stop(sprintf("Metric '%s' not found in results.", metric))
      }

      if (all(is.na(df[[metric]]))) {
        stop(sprintf("Metric '%s' is available but contains only NA values.", metric))
      }

      smaller_is_stronger <- metric %in% c("ari_pam", "ari_hclust", "ari_spectral",
                                           "cc_importance", "mds_congruence")

      if (!is.null(top_n)) {
        top_vars <- df |>
          dplyr::group_by(variable) |>
          dplyr::summarise(
            avg_metric = mean(.data[[metric]], na.rm = TRUE),
            .groups = "drop"
          )

        if (smaller_is_stronger) {
          top_vars <- top_vars |>
            dplyr::slice_min(order_by = avg_metric, n = top_n, with_ties = FALSE)
        } else {
          top_vars <- top_vars |>
            dplyr::slice_max(order_by = avg_metric, n = top_n, with_ties = FALSE)
        }

        top_vars <- top_vars |>
          dplyr::pull(variable)

        df <- df |>
          dplyr::filter(variable %in% top_vars)
      }

      if (reorder) {
        ord_df <- df |>
          dplyr::group_by(variable) |>
          dplyr::summarise(
            avg_metric = mean(.data[[metric]], na.rm = TRUE),
            .groups = "drop"
          )

        if ("variable_type" %in% names(df)) {
          ord_df <- ord_df |>
            dplyr::left_join(
              dplyr::distinct(df, variable, variable_type),
              by = "variable"
            ) |>
            dplyr::mutate(
              type_order = match(variable_type, c("categorical", "numeric"))
            )
        } else {
          ord_df$type_order <- 1L
        }

        if (smaller_is_stronger) {
          ord <- ord_df |>
            dplyr::arrange(type_order, avg_metric) |>
            dplyr::pull(variable)
        } else {
          ord <- ord_df |>
            dplyr::arrange(type_order, dplyr::desc(avg_metric)) |>
            dplyr::pull(variable)
        }
      } else if ("variable_type" %in% names(df)) {
        cat_vars <- df |>
          dplyr::filter(variable_type == "categorical") |>
          dplyr::pull(variable) |>
          unique()

        num_vars <- df |>
          dplyr::filter(variable_type == "numeric") |>
          dplyr::pull(variable) |>
          unique()

        ord <- c(cat_vars, num_vars)
      } else {
        ord <- df |>
          dplyr::pull(variable) |>
          unique()
      }

      df <- df |>
        dplyr::mutate(variable = factor(variable, levels = ord))

      rect_data <- NULL

      if ("variable_type" %in% names(df)) {
        cats <- df |>
          dplyr::filter(variable_type == "categorical") |>
          dplyr::pull(variable) |>
          unique()

        n_cat <- length(cats)
        n_var <- length(levels(df$variable))

        if (n_cat > 0 && n_cat < n_var) {
          rect_data <- tibble::tibble(
            xmin_cat = 0.5,
            xmax_cat = n_cat + 0.5,
            xmin_num = n_cat + 0.5,
            xmax_num = n_var + 0.5
          )
        } else if (n_cat > 0) {
          rect_data <- tibble::tibble(
            xmin_cat = 0.5,
            xmax_cat = n_cat + 0.5,
            xmin_num = NA_real_,
            xmax_num = NA_real_
          )
        }
      }

      p <- ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = variable,
          y = .data[[metric]],
          color = method,
          group = method
        )
      )

      if (!is.null(rect_data)) {
        p <- p +
          ggplot2::geom_rect(
            data = rect_data,
            ggplot2::aes(
              xmin = xmin_cat,
              xmax = xmax_cat,
              ymin = -Inf,
              ymax = Inf
            ),
            inherit.aes = FALSE,
            fill = "dodgerblue",
            alpha = 0.08
          )

        if (!is.na(rect_data$xmin_num)) {
          p <- p +
            ggplot2::geom_rect(
              data = rect_data,
              ggplot2::aes(
                xmin = xmin_num,
                xmax = xmax_num,
                ymin = -Inf,
                ymax = Inf
              ),
              inherit.aes = FALSE,
              fill = "indianred",
              alpha = 0.08
            )
        }
      }

      p <- p +
        ggplot2::geom_line() +
        ggplot2::geom_point() +
        ggplot2::labs(
          x = "left-out variable",
          y = metric_label,
          color = "method",
          title = paste("LOVO comparison:", metric_label)
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        )

      if (metric %in% c("ari_pam", "ari_hclust",
                        "pam_importance", "hclust_importance")) {
        p <- p + ggplot2::coord_cartesian(ylim = c(0, 1))
      }

      p
    }
  )
)


# -----------------------------------------------------------
# User-facing constructor
# -----------------------------------------------------------

#' Compare LOVO diagnostics across multiple distance specifications
#'
#' This function compares **leave-one-variable-out (LOVO)** diagnostics
#' across multiple distance definitions supported by \code{manydist}.
#'
#' For each distance specification, the function:
#'
#' \enumerate{
#' \item Computes the full mixed-type distance using \code{mdist()}.
#' \item Recomputes the distance repeatedly leaving out one variable at a time.
#' \item Measures the impact of each variable using mean absolute deviation
#' (MAD) and, when requested, MDS- or clustering-based diagnostics.
#' }
#'
#' The results are combined across methods and returned as an
#' \code{MDistLOVOCompare} object, which supports
#' \code{print()}, \code{summary()}, and \code{ggplot2::autoplot()}.
#'
#' In \code{autoplot()}, \code{reorder = TRUE} ranks variables by the selected
#' metric averaged across methods, separately within each variable type.
#' Categorical variables precede numerical variables, preserving the blue/red
#' background bands. \code{top_n} still selects variables globally before
#' ordering. If type information is absent, ordering is global.
#'
#' @param x A data frame or tibble containing the predictors.
#'
#' @param methods A list describing the distance specifications to compare.
#' Each element must be a list of arguments passed to \code{\link{lovo_mdist}}.
#' Outer names are optional: supplied nonblank names are preserved and must be
#' unique; unnamed custom specifications receive \code{custom_1},
#' \code{custom_2}, and so on, and unnamed presets use their preset names.
#' Missing, \code{NA}, empty, and whitespace-only names are treated as unnamed.
#' Generated labels avoid collisions with all supplied names and earlier
#' generated labels, just as in \code{\link{all_dist_method_specs}}.
#'
#' For example:
#'
#' \preformatted{
#' methods = list(
#'   `My distance` = list(method_cat = "matching", commensurable = TRUE),
#'   list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
#'   list(preset = "gower")
#' )
#' }
#' The labels for this example are \code{My distance}, \code{custom_1}, and
#' \code{gower}. Naming does not change the distance settings or computations.
#'
#' @param mds Logical. If `TRUE`, compute MDS-based congruence and alienation
#' diagnostics for every distance specification. The default is `FALSE`.
#'
#' @param dims Number of dimensions used for the MDS configuration when
#' `mds = TRUE`. Ignored when `mds = FALSE`.
#'
#' @param keep_dist Logical; if \code{TRUE}, distance matrices from the
#' LOVO computations are retained. This increases memory usage.
#'
#' @param .progress Logical; if \code{TRUE}, progress messages are printed
#' while computing LOVO diagnostics for each method.
#'
#' @param ... Additional arguments passed to \code{\link{lovo_mdist}}
#' unless overridden in the method-specific argument list.
#'
#' These may include optional clustering diagnostics, for example
#' \code{cluster_k}, \code{cluster_methods}, and \code{hclust_method}.
#'
#' @return An object of class \code{MDistLOVOCompare} containing:
#'
#' \describe{
#' \item{results}{A tibble with one row per method-variable combination.}
#' \item{methods}{The list of distance specifications used, with supplied or
#' generated display names.}
#' \item{mds}{Whether MDS diagnostics were computed.}
#' \item{dims}{Number of MDS dimensions used, or `NULL` when `mds = FALSE`.}
#' \item{n_obs}{Number of observations in the dataset.}
#' }
#'
#' @seealso
#' \code{\link{lovo_mdist}}, \code{\link{mdist}}
#'
#' @examples
#' \dontrun{
#' library(manydist)
#' library(palmerpenguins)
#'
#' data <- penguins |>
#'   dplyr::select(-species) |>
#'   tidyr::drop_na()
#'
#' cmp <- compare_lovo_mdist(
#'   x = data,
#'   methods = list(
#'     gower = list(preset = "gower"),
#'     u_dep = list(preset = "unbiased_dependent")
#'   ),
#'   cluster_k = 3
#' )
#'
#' summary(cmp)
#' autoplot(cmp, metric = "mad_importance")
#' autoplot(cmp, metric = "pam_importance")
#' }
#'
#' @export
compare_lovo_mdist <- function(x,
                               methods,
                               mds = FALSE,
                               dims = 2,
                               keep_dist = FALSE,
                               .progress = FALSE,
                               ...) {
  dims_supplied <- !missing(dims)

  labels <- .method_list_labels(methods)
  if (length(methods) == 0L) {
    stop("`methods` must contain at least one specification.", call. = FALSE)
  }
  if (any(!vapply(methods, function(entry) is.list(entry) && !is.data.frame(entry), logical(1)))) {
    stop("Each element of `methods` must be a list of arguments.", call. = FALSE)
  }
  names(methods) <- labels

  if (!is.logical(mds) || length(mds) != 1L || is.na(mds)) {
    stop("mds must be a single TRUE/FALSE value.")
  }

  if (!mds && dims_supplied) {
    warning("`dims` is ignored when `mds = FALSE`.", call. = FALSE)
  }

  x <- tibble::as_tibble(x)

  var_types <- vapply(x, function(col) {
    if (is.numeric(col)) "numeric"
    else "categorical"
  }, character(1))

  res <- purrr::imap_dfr(methods, function(method_args, method_name) {
    if (.progress) {
      message("Running LOVO for method: ", method_name)
    }

    if (!is.list(method_args)) {
      stop("Each element of `methods` must be a list of arguments.")
    }

    args <- c(
      list(x = x, mds = mds, keep_dist = keep_dist),
      if (isTRUE(mds)) list(dims = dims) else list(),
      list(...),
      method_args
    )

    obj <- do.call(lovo_mdist, args)

    obj$results |>
      dplyr::mutate(
        method = method_name,
        .before = 1
      )
  }) |>
    dplyr::mutate(method = factor(method, levels = names(methods)))

  MDistLOVOCompare$new(
    results = res,
    methods = methods,
    mds = mds,
    dims = dims,
    n_obs = nrow(x)
  )
}
