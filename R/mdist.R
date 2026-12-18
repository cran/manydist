`%||%` <- function(a, b) if (!is.null(a)) a else b


.safe_comm <- function(b_v_d) {
  den <- mean(b_v_d)
  if (!is.finite(den) || den <= .Machine$double.eps) den <- 1
  b_v_d / den
}


.fit_u_dep_bw_numeric <- function(x, ncomp, threshold = NULL) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"

  if (nrow(x) < 2L) {
    stop(
      "`block_comm = TRUE` requires at least two training observations ",
      "to estimate the numerical block scale.",
      call. = FALSE
    )
  }

  center <- colMeans(x)
  scale <- apply(x, 2, stats::sd)

  if (any(!is.finite(scale)) || any(scale <= .Machine$double.eps)) {
    stop(
      "`block_comm = TRUE` requires numerical variables with positive ",
      "finite standard deviations.",
      call. = FALSE
    )
  }

  x_std <- sweep(sweep(x, 2, center, "-"), 2, scale, "/")
  pca <- stats::prcomp(x_std, center = FALSE, scale. = FALSE)

  positive_tol <- sqrt(.Machine$double.eps) * max(pca$sdev)
  positive <- which(is.finite(pca$sdev) & pca$sdev > positive_tol)

  if (length(positive) == 0L) {
    stop(
      "`block_comm = TRUE` could not retain a principal component with ",
      "positive variance.",
      call. = FALSE
    )
  }

  if (is.null(threshold)) {
    if (length(ncomp) != 1L || !is.finite(ncomp) ||
        ncomp < 1 || ncomp != as.integer(ncomp)) {
      stop("`ncomp` must be a positive integer.", call. = FALSE)
    }

    retained <- positive[seq_len(min(as.integer(ncomp), length(positive)))]
  } else {
    if (length(threshold) != 1L || !is.finite(threshold) ||
        threshold <= 0 || threshold > 1) {
      stop("`threshold` must be a number in (0, 1].", call. = FALSE)
    }

    positive_variances <- pca$sdev[positive]^2
    cumulative <- cumsum(positive_variances / sum(positive_variances))
    retained <- positive[seq_len(which(cumulative >= threshold)[1L])]
  }

  rotation <- pca$rotation[, retained, drop = FALSE]
  pc_sdev <- pca$sdev[retained]
  train_scores <- sweep(x_std %*% rotation, 2, pc_sdev, "/")

  raw_distance <- stats::dist(train_scores, method = "manhattan")
  block_mean <- mean(as.numeric(raw_distance))

  if (!is.finite(block_mean) || block_mean <= .Machine$double.eps) {
    stop(
      "`block_comm = TRUE` could not estimate a positive finite mean ",
      "distance for the numerical block.",
      call. = FALSE
    )
  }

  list(
    center = center,
    scale = scale,
    rotation = rotation,
    pc_sdev = pc_sdev,
    train_scores = train_scores,
    retained_ncomp = length(retained),
    block_mean = block_mean,
    block_scale = ncol(x) / block_mean
  )
}


.apply_u_dep_bw_numeric <- function(numeric_prep, new_data = NULL) {
  train_scores <- numeric_prep$train_scores

  if (is.null(new_data)) {
    distance <- as.matrix(stats::dist(train_scores, method = "manhattan"))
  } else {
    new_x <- as.matrix(new_data)
    storage.mode(new_x) <- "double"
    new_x_std <- sweep(
      sweep(new_x, 2, numeric_prep$center, "-"),
      2,
      numeric_prep$scale,
      "/"
    )
    target_scores <- sweep(
      new_x_std %*% numeric_prep$rotation,
      2,
      numeric_prep$pc_sdev,
      "/"
    )

    distance <- matrix(
      0,
      nrow = nrow(target_scores),
      ncol = nrow(train_scores)
    )

    for (component in seq_len(ncol(train_scores))) {
      distance <- distance + abs(outer(
        target_scores[, component],
        train_scores[, component],
        "-"
      ))
    }
  }

  distance * numeric_prep$block_scale
}


.to_dissimilarity <- function(dist_matrix, reference = NULL) {
  if (nrow(dist_matrix) == ncol(dist_matrix) &&
      isTRUE(all.equal(dist_matrix, t(dist_matrix), tolerance = 1e-10))) {

    d <- as.dist(dist_matrix)
    class(d) <- c("dissimilarity", "dist")

    if (!is.null(reference)) {
      for (att in intersect(names(attributes(reference)),
                            c("Labels", "Size", "Diag", "Upper"))) {
        attr(d, att) <- attr(reference, att)
      }
    }

  } else {
    d <- dist_matrix
    class(d) <- c("dissimilarity", "matrix")
  }

  d
}


.resolve_preset <- function(
    preset,
    method_cat,
    commensurable,
    method_num,
    interaction,
    all_continuous = FALSE,
    block_comm = FALSE
) {

  preset_defs <- list(
    custom = list(),

    gower = list(
      method_cat    = "matching",
      commensurable = FALSE,
      method_num    = "range",
      interaction   = FALSE
    ),
    euclidean = list(
      method_cat    = "dummy",
      commensurable = FALSE,
      method_num    = "std",
      interaction   = FALSE
    ),
    unbiased_dependent = list(
      method_cat    = "tvd",
      commensurable = TRUE,
      method_num    = "pc_scores",
      interaction   = FALSE
    ),

    hl = list(
      method_cat    = "HLeucl",
      commensurable = FALSE,
      method_num    = "std",
      interaction   = FALSE
    ),

    u_dep = list(
      method_cat    = "tvd",
      commensurable = TRUE,
      method_num    = "pc_scores",
      interaction   = FALSE
    ),

    u_dep_bw = list(
      method_cat    = "tvd",
      commensurable = TRUE,
      method_num    = "pc_scores",
      block_comm    = TRUE,
      interaction   = FALSE
    ),

    u_indep = list(
      method_cat    = "matching",
      commensurable = TRUE,
      method_num    = "none",
      interaction   = FALSE
    ),

    u_mix = list(
      method_cat    = "tvd",
      commensurable = TRUE,
      method_num    = "none",
      interaction   = FALSE
    )
  )

  user_args <- list(
    method_cat    = method_cat,
    commensurable = commensurable,
    method_num    = method_num,
    interaction   = interaction,
    block_comm    = block_comm
  )

  default_method_num <- if (isTRUE(commensurable)) "none" else "std"
  default_args <- list(
    method_cat    = "tvd",
    commensurable = TRUE,
    method_num    = default_method_num,
    interaction   = FALSE,
    block_comm    = FALSE
  )

  if (!preset %in% names(preset_defs)) {
    user_args$method_num <- method_num %||% default_method_num
    if (block_comm) {
      warning("`block_comm` is ignored by this non-custom preset.", call. = FALSE)
      user_args$block_comm <- FALSE
    }
    return(user_args)
  }

  if (identical(preset, "custom")) {
    user_args$method_num <- method_num %||% default_method_num
    return(user_args)
  }

  allow_method_num_override <-
    identical(preset, "euclidean") &&
    isTRUE(all_continuous)


  non_default_args <- names(user_args)[
    !vapply(
      names(user_args),
      function(arg) identical(user_args[[arg]], default_args[[arg]]),
      logical(1)
    )
  ]

  if (allow_method_num_override) {
    non_default_args <- setdiff(non_default_args, "method_num")
  }
  if (is.null(method_num)) {
    non_default_args <- setdiff(non_default_args, "method_num")
  }

  if (length(non_default_args) > 0) {
    warning(
      "When `preset` is not 'custom', distance-related arguments are ignored: ",
      paste0("`", non_default_args, "`", collapse = ", "),
      ". Set `preset = 'custom'` to specify them manually.",
      call. = FALSE
    )
  }

  defs <- preset_defs[[preset]]

  list(
    method_cat    = defs$method_cat    %||% method_cat,
    commensurable = defs$commensurable %||% commensurable,
    method_num = if (allow_method_num_override && !is.null(method_num)) {
      method_num
    } else {
      defs$method_num %||% method_num %||% default_method_num
    },
    interaction   = defs$interaction   %||% interaction,
    block_comm    = defs$block_comm    %||% FALSE
  )
}


.normalize_preset <- function(preset) {
  if (preset %in% c("euclidean_onehot", "euclidean_one_hot")) {
    warning(
      "`preset = \"", preset, "\"` is deprecated. ",
      "Use `preset = \"euclidean\"` instead.",
      call. = FALSE
    )
    return("euclidean")
  }

  preset
}

.numeric_metric_from_preset <- function(preset) {
  if (preset %in% c("hl", "euclidean")) {
    "euclidean"
  } else {
    "manhattan"
  }
}

.mdist_generic_presets <- c(
  "custom", "unbiased_dependent", "u_dep", "u_dep_bw", "u_indep", "u_mix", "hl"
)

.mdist_generic <- function(
    cont_data, cat_data,
    cont_data_val = NULL, cat_data_val = NULL,
    y = NULL,
    preset, method_cat,
    commensurable, method_num,
    ncomp, threshold,
    interaction, prop_nn, score, decision,
    u_dep_bw_numeric = NULL, comm_eps = NULL
) {

  cont_dist_mat <- NULL
  cat_dist_mat  <- NULL

  method <- .numeric_metric_from_preset(preset)

  if (!is.null(cont_data)) {
    if (!is.null(u_dep_bw_numeric)) {
      cont_dist_mat <- .apply_u_dep_bw_numeric(
        numeric_prep = u_dep_bw_numeric,
        new_data = cont_data_val
      )
    } else {
      cont_dist_mat <- ndist(
        x = cont_data,
        validate_x = cont_data_val,
        method = method,
        commensurable = commensurable,
        comm_eps = comm_eps,
        scaling = method_num,
        ncomp = ncomp,
        threshold = threshold
      ) |>
        as.matrix()
    }
  }

  if (!is.null(cat_data)) {
    cat_dist_mat <- cdist(
      x = cat_data,
      validate_x = cat_data_val,
      response = y,
      method = method_cat,
      comm_eps = comm_eps,
      commensurable = commensurable
    )$distance_mat |>
      as.matrix()
  }

  if (!is.null(cont_dist_mat) && !is.null(cat_dist_mat)) {
    distance_mat <- cont_dist_mat + cat_dist_mat
  } else if (!is.null(cont_dist_mat)) {
    distance_mat <- cont_dist_mat
  } else if (!is.null(cat_dist_mat)) {
    distance_mat <- cat_dist_mat
  } else {
    stop("No variables available to compute distance.", call. = FALSE)
  }

  if (isTRUE(interaction)) {
    if (is.null(cont_dist_mat) || is.null(cat_dist_mat) || is.null(cat_data) || is.null(cont_data)) {
      warning("`interaction = TRUE` requires mixed data; ignored.", call. = FALSE)
    } else if (!is.null(cont_data_val) || !is.null(cat_data_val)) {
      warning("`interaction = TRUE` currently only implemented for train-train distances; ignored.", call. = FALSE)
    } else {
      i_distance_matrix <- idist(
        D = cont_dist_mat,
        cat_data = cat_data,
        pi_nn = prop_nn,
        score = score,
        decision = decision
      )

      distance_mat <- cont_dist_mat +
        (ncol(cat_data) / ncol(cont_data)) * (cat_dist_mat + i_distance_matrix)
    }
  }

  if (!is.null(cont_dist_mat) && !is.null(cat_dist_mat) &&
      preset %in% c("hl", "euclidean")) {
    distance_mat <- sqrt((cat_dist_mat^2) + (cont_dist_mat^2))
  }

  distance_mat
}


.prep_mdist <- function(x, response = NULL,
                        method_cat = "tvd",
                        commensurable = TRUE,
                        method_num = NULL,
                        ncomp = NULL, threshold = NULL,
                        preset = "custom", interaction = FALSE,
                        prop_nn = 0.1, score = "ba", decision = "prior_corrected",
                        gower_average = TRUE, block_comm = FALSE,
                        comm_eps = NULL) {

  .check_comm_eps(comm_eps)
  if (!is.logical(block_comm) || length(block_comm) != 1L || is.na(block_comm)) {
    stop("`block_comm` must be a single TRUE or FALSE value.", call. = FALSE)
  }

  preset <- .normalize_preset(preset)

  if (identical(method_cat, "tot_var_dist")) {
    method_cat <- "tvd"
  }


  resp_name <- NULL
  response_quo <- rlang::enquo(response)

  if (!rlang::quo_is_null(response_quo)) {
    response_expr <- rlang::quo_get_expr(response_quo)

    if (rlang::is_string(response_expr)) {
      resp_name <- response_expr

      if (!resp_name %in% colnames(x)) {
        stop("`response` must name a column inside `x`.", call. = FALSE)
      }

    } else {
      resp_idx <- tidyselect::eval_select(response_quo, x)

      if (length(resp_idx) != 1L) {
        stop("`response` must select exactly one column.", call. = FALSE)
      }

      resp_name <- names(resp_idx)
    }

    y <- x[[resp_name]]
    x <- x[, setdiff(colnames(x), resp_name), drop = FALSE]
  } else {
    y <- NULL
  }

  x <- tibble::as_tibble(x)


  all_continuous <-
    ncol(x) > 0L &&
    all(purrr::map_lgl(x, is.numeric))

  if (is.null(ncomp)) {
    ncomp <- ncol(x)
  }



  args <- .resolve_preset(
    preset = preset,
    method_cat = method_cat,
    commensurable = commensurable,
    method_num = method_num,
    interaction = interaction,
    all_continuous = all_continuous,
    block_comm = block_comm
  )

  method_cat    <- args$method_cat
  commensurable <- args$commensurable
  method_num    <- args$method_num
  interaction   <- args$interaction
  block_comm    <- args$block_comm

  if (block_comm && (!identical(method_num, "pc_scores") ||
                     !isTRUE(commensurable))) {
    stop("`block_comm = TRUE` requires `method_num = \"pc_scores\"` and ",
         "`commensurable = TRUE`.", call. = FALSE)
  }


  cat_data  <- x |> dplyr::select(where(is.factor))
  cont_data <- x |> dplyr::select(where(is.numeric))

  # A training-constant factor has no estimable contrasts. Exclude it before
  # dummy coding and TVD fallback, keeping the same selection for new data.
  constant_factors <- character()
  if (preset %in% .mdist_generic_presets && ncol(cat_data)) {
    constant <- vapply(cat_data, function(z) nlevels(droplevels(z)) == 1L, logical(1))
    if (any(constant)) {
      constant_factors <- names(cat_data)[constant]
      if (length(method_cat) > 1L) {
        if (length(method_cat) != ncol(cat_data)) {
          stop("Supply one method per categorical variable.", call. = FALSE)
        }
        method_cat <- unname(method_cat[!constant])
      }
      cat_data <- cat_data[, !constant, drop = FALSE]
    }
  }

  if (ncol(cat_data) == 0) cat_data <- NULL
  if (ncol(cont_data) == 0) cont_data <- NULL

  if (!is.null(comm_eps) &&
      (!isTRUE(commensurable) || preset %in% c("gudmm", "dkss", "mod_gower") ||
       (block_comm && is.null(cat_data)))) {
    warning("`comm_eps` is ignored without variable-wise commensurability.",
            call. = FALSE)
    comm_eps <- NULL
  }

  if (!is.null(cat_data) && identical(method_cat, "tvd") &&
      ncol(cat_data) == 1 && is.null(y)) {
    warning(
      "Without a response, 'tvd' requires >1 categorical variable. Switching to 'matching'.",
      call. = FALSE
    )
    method_cat <- "matching"
  }

  if (!block_comm && !is.null(cont_data) &&
      identical(method_num, "pc_scores") && ncol(cont_data) == 1) {
    fallback <- if (isTRUE(commensurable)) "none" else "std"
    warning(
      "With 1 continuous variable, 'pc_scores' is equivalent to variable-wise ",
      "scaling. Switching to method_num='", fallback, "'.",
      call. = FALSE
    )
    method_num <- fallback
  }

  cat_levels <- NULL
  if (!is.null(cat_data)) {
    cat_levels <- purrr::map(cat_data, levels)
  }

  gower_prep <- NULL
  dummy_recipe <- NULL
  u_dep_bw_numeric <- NULL

  if (block_comm && !is.null(cont_data)) {
    u_dep_bw_numeric <- .fit_u_dep_bw_numeric(
      x = cont_data,
      ncomp = ncomp,
      threshold = threshold
    )
  }

  if (preset == "gower") {
    if (is.null(cont_data) && !is.null(cat_data)) {
      gower_prep <- gower_recipe(data = cat_data) |> recipes::prep(training = cat_data)
    } else if (!is.null(cont_data) && is.null(cat_data)) {
      gower_prep <- gower_recipe(data = cont_data) |> recipes::prep(training = cont_data)
    } else if (!is.null(cont_data) && !is.null(cat_data)) {
      gower_prep <- gower_recipe(data = x) |> recipes::prep(training = x)
    }
  }

  if (preset == "euclidean" && !is.null(cat_data)) {
    dummy_recipe <- recipes::recipe(~ ., data = cat_data) |>
      recipes::step_dummy(recipes::all_nominal(), one_hot = TRUE) |>
      recipes::prep(training = cat_data)
  }

  structure(
    list(
      x_train        = x,
      y              = y,
      response_col   = resp_name,
      preset         = preset,
      method_cat     = method_cat,
      method_num     = method_num,
      commensurable  = commensurable,
      comm_eps       = comm_eps,
      block_comm     = block_comm,
      ncomp          = ncomp,
      threshold      = threshold,
      interaction    = interaction,
      prop_nn        = prop_nn,
      score          = score,
      decision       = decision,
      gower_average  = gower_average,
      cont_data      = cont_data,
      cat_data       = cat_data,
      constant_factors = constant_factors,
      cont_names     = names(cont_data),
      cat_names      = names(cat_data),
      cat_levels     = cat_levels,
      gower_prep     = gower_prep,
      dummy_recipe   = dummy_recipe,
      u_dep_bw_numeric = u_dep_bw_numeric
    ),
    class = "mdist_preprocessor"
  )
}

.apply_mdist <- function(prep, new_data = NULL) {
  stopifnot(inherits(prep, "mdist_preprocessor"))

  validate_x <- NULL
  cont_data_val <- NULL
  cat_data_val <- NULL

  if (!is.null(new_data)) {
    validate_x <- tibble::as_tibble(new_data)

    if (!is.null(prep$response_col) && prep$response_col %in% names(validate_x)) {
      validate_x <- validate_x[, setdiff(colnames(validate_x), prep$response_col), drop = FALSE]
    }

    # keep only training columns and in training order
    validate_x <- validate_x |>
      dplyr::select(dplyr::all_of(colnames(prep$x_train)))

    # harmonize factor levels
    if (!is.null(prep$cat_names)) {
      validate_x <- validate_x |>
        dplyr::mutate(dplyr::across(
          dplyr::all_of(prep$cat_names),
          ~ factor(as.character(.x), levels = prep$cat_levels[[dplyr::cur_column()]])
        ))
    }

    if (!is.null(prep$cat_names)) {
      cat_data_val <- validate_x |>
        dplyr::select(dplyr::all_of(prep$cat_names))
      if (ncol(cat_data_val) == 0) cat_data_val <- NULL
    }

    if (!is.null(prep$cont_names)) {
      cont_data_val <- validate_x |>
        dplyr::select(dplyr::all_of(prep$cont_names))
      if (ncol(cont_data_val) == 0) cont_data_val <- NULL
    }
  }

  cont_data <- prep$cont_data
  cat_data  <- prep$cat_data

  if (prep$preset %in% .mdist_generic_presets) {
    if (is.null(cont_data) && is.null(cat_data) && length(prep$constant_factors)) {
      n_train <- nrow(prep$x_train)
      n_query <- if (is.null(validate_x)) n_train else nrow(validate_x)
      return(matrix(0, n_query, n_train))
    }

    distance_mat <- .mdist_generic(
      cont_data = cont_data,
      cat_data = cat_data,
      cont_data_val = cont_data_val,
      cat_data_val = cat_data_val,
      y = prep$y,
      preset = prep$preset,
      method_cat = prep$method_cat,
      commensurable = prep$commensurable,
      comm_eps = prep$comm_eps,
      method_num = prep$method_num,
      ncomp = prep$ncomp,
      threshold = prep$threshold,
      interaction = prep$interaction,
      prop_nn = prep$prop_nn,
      score = prep$score,
      decision = prep$decision,
      u_dep_bw_numeric = prep$u_dep_bw_numeric
    )

  } else if (prep$preset == "gower") {

    if (is.null(validate_x)) {

      df <- if (!is.null(cont_data) && !is.null(cat_data)) {
        prep$x_train
      } else if (!is.null(cont_data)) {
        cont_data
      } else if (!is.null(cat_data)) {
        cat_data
      } else {
        stop("No variables available to compute distance.", call. = FALSE)
      }

      if (isFALSE(prep$commensurable)) {

        distance_mat <- cluster::daisy(df, metric = "gower") |>
          as.matrix()

        if (isFALSE(prep$gower_average)) {
          distance_mat <- ncol(df) * distance_mat
        }

      } else {

        gowerlist <- df |>
          purrr::map(~ cluster::daisy(tibble::as_tibble(.x), metric = "gower") |>
                       as.matrix())

        gowerlist <- tibble::tibble(gowdist = gowerlist) |>
          dplyr::mutate(commgow = purrr::map(.data$gowdist, ~ .safe_comm(.x)))

        distance_mat <- Reduce(`+`, gowerlist$commgow)

        if (isTRUE(prep$gower_average)) {
          distance_mat <- distance_mat / length(gowerlist$commgow)
        }
      }

    } else {

      train_gow <- recipes::bake(prep$gower_prep, new_data = NULL)
      valid_gow <- recipes::bake(prep$gower_prep, new_data = validate_x)

      gowerlist <- purrr::map2(
        .x = tibble::as_tibble(train_gow),
        .y = tibble::as_tibble(valid_gow),
        .f = function(x, xnew) {
          b_v_d <- abs(outer(as.numeric(xnew), as.numeric(x), "-"))
          if (isTRUE(prep$commensurable)) {
            b_v_d / .commensurability_denominator(
              .mean_absolute_training_distance(x)
            )
          } else b_v_d
        }
      )

      distance_mat <- Reduce(`+`, gowerlist)

      if (isTRUE(prep$gower_average)) {
        # One-hot columns encode nominal contributions; they are not separate
        # variables in Gower's average.
        distance_mat <- distance_mat / ncol(prep$x_train)
      }
    }
  }else if (prep$preset == "euclidean") {

    method <- "euclidean"
    commensurable <- prep$commensurable
    method_num <- prep$method_num

    if (is.null(cat_data) && !is.null(cont_data)) {

      distance_mat <- ndist(
        x = cont_data,
        validate_x = cont_data_val,
        method = method,
        commensurable = commensurable,
        scaling = method_num
      ) |>
        as.matrix()

    } else if (!is.null(cat_data) && is.null(cont_data)) {

      cat_data_dummy <- recipes::bake(prep$dummy_recipe, new_data = NULL)

      if (is.null(validate_x)) {
        distance_mat <- ndist(
          x = cat_data_dummy,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()
      } else {
        cat_data_val_dummy <- recipes::bake(prep$dummy_recipe, new_data = cat_data_val)

        distance_mat <- ndist(
          x = cat_data_dummy,
          validate_x = cat_data_val_dummy,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()
      }

    } else if (!is.null(cat_data) && !is.null(cont_data)) {

      cat_data_dummy <- recipes::bake(prep$dummy_recipe, new_data = NULL)

      if (is.null(validate_x)) {
        cont_dist_mat <- ndist(
          x = cont_data,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()

        cat_dist_mat <- ndist(
          x = cat_data_dummy,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()

      } else {
        cont_dist_mat <- ndist(
          x = cont_data,
          validate_x = cont_data_val,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()

        cat_data_val_dummy <- recipes::bake(prep$dummy_recipe, new_data = cat_data_val)

        cat_dist_mat <- ndist(
          x = cat_data_dummy,
          validate_x = cat_data_val_dummy,
          method = method,
          commensurable = commensurable,
          scaling = method_num
        ) |>
          as.matrix()
      }

      distance_mat <- sqrt((cat_dist_mat^2) + (cont_dist_mat^2))

    } else {
      stop("No variables available to compute distance.", call. = FALSE)
    }

  } else if (prep$preset == "gudmm") {

    no_f_cont <- if (!is.null(cont_data)) ncol(cont_data) else 0
    df <- if (!is.null(cont_data) && !is.null(cat_data)) {
      cbind(cont_data, cat_data)
    } else if (!is.null(cont_data)) {
      cont_data
    } else if (!is.null(cat_data)) {
      cat_data
    } else {
      stop("No variables available to compute distance.", call. = FALSE)
    }

    if (is.null(validate_x)) {
      X_matrix <- gudmm_preprocessing(df, no_f_cont)
      Di <- gudmm_distance_dependency_mixed_matrix(X_matrix, no_f_cont, no_f_ord = 0, DM = "DM5")
      distance_mat <- as.matrix(Di)
    } else {
      stop("train to test distances not implemented for this method", call. = FALSE)
    }

  } else if (prep$preset == "dkss") {

    no_f_cont <- if (!is.null(cont_data)) ncol(cont_data) else 0
    df <- if (!is.null(cont_data) && !is.null(cat_data)) {
      cbind(cont_data, cat_data)
    } else if (!is.null(cont_data)) {
      cont_data
    } else if (!is.null(cat_data)) {
      cat_data
    } else {
      stop("No variables available to compute distance.", call. = FALSE)
    }

    if (is.null(validate_x)) {
      df <- dkss_preprocessing(df, no_f_cont)
      dkss_result <- kdml::dkss(
        df = df, bw = "np",
        cFUN = "c_gaussian", uFUN = "u_aitken", oFUN = "o_wangvanryzin",
        stan = TRUE, verbose = FALSE
      )
      distance_mat <- dkss_result$distances
    } else {
      stop("train to test distances not implemented for this method", call. = FALSE)
    }

  } else if (prep$preset == "mod_gower") {

    if (is.null(validate_x)) {
      df <- if (!is.null(cont_data) && !is.null(cat_data)) {
        cbind(cont_data, cat_data)
      } else if (!is.null(cont_data)) {
        cont_data
      } else if (!is.null(cat_data)) {
        cat_data
      } else {
        stop("No variables available to compute distance.", call. = FALSE)
      }

      distance_mat <- mg_gower_mod_matrix(df, use_weights = TRUE) |>
        as.matrix()
    } else {
      stop("train to test distances not implemented for this method", call. = FALSE)
    }

  } else {
    stop("Unknown preset: ", prep$preset, call. = FALSE)
  }

  distance_mat
}


#' Mixed-type dissimilarities for distance-based learning
#'
#' Computes a dissimilarity object for numerical, categorical, or mixed-type
#' data. The function combines continuous and categorical components according
#' to either a predefined `preset` or a user-defined custom specification.
#'
#' `mdist()` is the main distance-construction function in `manydist`. It can
#' return ordinary train-train dissimilarities or rectangular test-to-training
#' dissimilarities when `new_data` is supplied. The resulting object stores both
#' the dissimilarity matrix and metadata about the distance specification that
#' was used.
#'
#' @param x A data frame or matrix containing the training observations. Columns
#'   can be numeric, factors, or a mixture of both.
#' @param new_data Optional data frame or matrix containing new observations.
#'   If supplied, distances are computed from rows of `new_data` to rows of
#'   `x`, producing a rectangular test-to-training dissimilarity matrix.
#' @param response Optional response variable used for response-aware
#'   categorical dissimilarities. It can be supplied as an unquoted column name
#'   or as a character string. The response column is removed from the
#'   predictors before computing distances.
#' @param method_cat Character string specifying the categorical-variable
#'   dissimilarity used when `preset = "custom"`. Common values include
#'   `"matching"` and `"tvd"`. Use [all_dist_method_specs()] to inspect
#'   available methods.
#' @param method_num Character string or `NULL` specifying numerical-variable
#'   preprocessing. With the default `NULL` and `preset = "custom"`, resolves
#'   to `"none"` when `commensurable = TRUE` and `"std"` otherwise. Explicit
#'   choices are retained. Supported values are `"none"` for no preprocessing,
#'   `"std"` for standard-deviation scaling, `"range"` for range scaling,
#'   `"robust"` for inter-quartile-range-based scaling, and `"pc_scores"` for
#'   principal-component score scaling. This argument is used directly when
#'   `preset = "custom"`. When `preset = "euclidean"` and all predictors are
#'   numeric, it can also override the default `"std"` preprocessing; in
#'   particular, `"none"` gives ordinary Euclidean distance on the original
#'   variables.
#' @param commensurable Logical. If `TRUE`, by default each variable with a
#'   positive mean dissimilarity contributes 1 on average on the training data.
#'   Variable-specific means are computed from
#'   training pairs, before aggregation, and never from `new_data`. The current
#'   variable-wise convention includes the zero diagonal of the training square.
#'   See `block_comm` for an alternative numerical-block convention.
#' @param comm_eps Optional positive finite number. With variable-wise
#'   commensurability, divide each dissimilarity by `max(m, comm_eps)`, where
#'   `m` is its training mean after preprocessing. This caps the weight at
#'   `1 / comm_eps`; a variable below the bound contributes less than 1 on
#'   average. The default `NULL` uses each positive mean unchanged and assigns
#'   weight 1 to an exactly zero mean. Choose the bound in the units of the
#'   dissimilarities, using training data only. It also applies to individual
#'   PC scores, but not to a jointly scaled numerical block. With
#'   `block_comm = TRUE`, only categorical variables use the bound.
#' @param block_comm Logical, default `FALSE`. With `method_num = "pc_scores"`
#'   and `commensurable = TRUE`, set `TRUE` to whiten the retained numerical
#'   PCs and scale their complete Manhattan distance as one block, rather than
#'   commensurating components separately. Its mean over distinct training
#'   pairs is the number of original numerical variables, also when components
#'   are dropped. Categorical contributions remain individually commensurated.
#'   The fitted transformation and block scale are reused for `new_data`.
#'   This option is enabled automatically by `preset = "u_dep_bw"`; other
#'   non-custom presets ignore it.
#' @param ncomp Integer or `NULL`. Number of principal components to retain
#'   when `method_num = "pc_scores"` or `preset = "u_dep_bw"`. If `NULL`, all
#'   available components are used unless `threshold` is supplied and supported
#'   by the underlying method.
#' @param threshold Numeric or `NULL`. Optional cumulative variance threshold
#'   used when `method_num = "pc_scores"` or `preset = "u_dep_bw"`.
#' @param preset Character string specifying a predefined distance
#'   specification. Available values include `"custom"`, `"gower"`,
#'   `"unbiased_dependent"`, `"u_dep"`, `"u_dep_bw"`, `"u_indep"`, `"u_mix"`, `"hl"`,
#'   `"gudmm"`, `"dkss"`, `"mod_gower"`, and `"euclidean"`.
#'   When `preset` is not `"custom"`, arguments such as `method_cat`,
#'   `method_num`, `commensurable`, `block_comm`, and `interaction` are handled by
#'   the preset and user-supplied values are ignored. The exception is
#'   `method_num` for `preset = "euclidean"` when all predictors are numeric.
#' @param interaction Logical. If `TRUE`, adds an interaction-aware
#'   continuous-categorical component based on local predictive separability.
#' @param prop_nn Numeric. Proportion of nearest neighbours used when
#'   `interaction = TRUE`.
#' @param score Character string specifying the score used when
#'   `interaction = TRUE`. Available values include `"ba"` for balanced
#'   accuracy and `"logloss"`.
#' @param decision Character string specifying the decision rule used when
#'   `score = "ba"`. The default is `"prior_corrected"`.
#' @param gower_average Logical; only used when `preset = "gower"`. If `TRUE`,
#'   returns the standard Gower dissimilarity averaged over variables, matching
#'   the scale of [cluster::daisy()] with `metric = "gower"`. If `FALSE`,
#'   returns the sum of per-variable Gower contributions, equivalent to
#'   multiplying the averaged Gower dissimilarity by the number of active
#'   variables.
#'
#' @details
#' With `preset = "custom"`, users manually choose the numerical preprocessing,
#' categorical dissimilarity, commensurability, and optional interaction term.
#'
#' For a factor with `q` observed levels, let `p_a` be the training proportion
#' of level `a` and `s_a = sqrt(p_a * (1 - p_a))`. Before commensuration,
#' the cost of a mismatch between levels `a` and `b` is
#' `(1/s_a + 1/s_b) / sqrt(q)` for `"st_dev"`, `1 / (q * s_a * s_b)` for
#' `"cat_dis"`, and `1 / (q * sqrt(p_a * p_b))` for `"mca"`. Matches cost zero.
#'
#' With `"custom"`, `"hl"` and the unbiased presets, factors with only one
#' observed training level contribute zero, including for `new_data`. They
#' are excluded before determining whether unsupervised `"tvd"` must fall
#' back to matching. If all predictors are such factors, all distances are zero.
#'
#' The `"gower"` preset follows the usual Gower construction based on range
#' scaling for continuous variables and matching dissimilarities for categorical
#' variables. The `gower_average` argument controls whether the result is
#' averaged over variables or returned as a sum of variable-wise contributions.
#'
#' The `"u_dep"`, `"unbiased_dependent"`, `"u_indep"`, and `"u_mix"` presets are
#' convenience specifications for unbiased or commensurable mixed-variable
#' dissimilarities. The `"u_indep"` and `"u_mix"` presets use `method_num = "none"`,
#' omitting redundant variable-wise standardization before commensurability.
#' The `"u_dep_bw"` preset uses the same categorical
#' construction as `"u_dep"`, but whitens the retained numerical principal
#' components and scales their complete Manhattan distance by the number of
#' original numerical variables divided by its mean over distinct training
#' pairs. This is equivalent to `method_cat = "tvd"`,
#' `method_num = "pc_scores"`, `commensurable = TRUE`, and `block_comm = TRUE`
#' with `preset = "custom"`. The `"euclidean"` preset computes Euclidean distance after
#' standardizing numerical variables and one-hot encoding and standardizing
#' categorical variables. For numerical-only inputs to this preset, `"std"`
#' remains the default, but `method_num` can be overridden. Setting `method_num = "none"`
#' produces the same numerical distances as [stats::dist()] applied directly
#' to the original variables. The `"gudmm"`, `"dkss"`, and `"mod_gower"`
#' presets provide additional mixed-type distance constructions. Some presets
#' currently support only train-train distances and will stop if `new_data` is
#' supplied.
#'
#' Use [all_dist_method_specs()] to inspect the available distance components
#' and method specifications.
#'
#' @return An object of class `"MDist"`. The object contains the computed
#'   dissimilarity in its `$distance` field, the selected `preset`, the training
#'   data, and a list of parameters describing the fitted distance
#'   specification. Square train-train dissimilarities are stored as
#'   `"dissimilarity"`/`"dist"` objects; rectangular test-to-training
#'   dissimilarities are stored as `"dissimilarity"`/`"matrix"` objects.
#'
#' @seealso [step_mdist()], [all_dist_method_specs()]
#'
#' @examples
#' if (requireNamespace("palmerpenguins", quietly = TRUE) &&
#'     requireNamespace("rsample", quietly = TRUE)) {
#'   data("penguins", package = "palmerpenguins")
#'
#'   penguins_small <- palmerpenguins::penguins |>
#'     dplyr::select(
#'       bill_length_mm, bill_depth_mm, flipper_length_mm,
#'       body_mass_g, species, island, sex
#'     ) |>
#'     tidyr::drop_na()
#'
#'   # Gower distance on mixed-type data
#'   d_gower <- mdist(penguins_small, preset = "gower")
#'   d_gower
#'
#'   # Custom mixed-type specification
#'   d_custom <- mdist(
#'     penguins_small,
#'     preset = "custom",
#'     method_cat = "matching",
#'     method_num = "std",
#'     commensurable = TRUE
#'   )
#'
#'   d_custom
#'
#'   # Train-to-new-data distances
#'   penguin_split <- rsample::initial_split(penguins_small, prop = 0.75)
#'   penguin_train <- rsample::training(penguin_split)
#'   penguin_test  <- rsample::testing(penguin_split)
#'
#'   d_new <- mdist(
#'     penguin_train,
#'     new_data = penguin_test,
#'     preset = "gower"
#'   )
#'
#'   d_new
#'
#'   # Whitened-PC Manhattan distance with numerical-block commensurability
#'   d_block <- mdist(
#'     iris[, 1:4], method_num = "pc_scores",
#'     commensurable = TRUE, block_comm = TRUE
#'   )
#' }
#'
#' @export
mdist <- function(x, new_data = NULL, response = NULL,
                  method_cat = "tvd", method_num = NULL,
                  commensurable = TRUE,
                  ncomp = NULL, threshold = NULL,
                  preset = "custom", interaction = FALSE,
                  prop_nn = 0.1, score = "ba", decision = "prior_corrected",
                  gower_average = TRUE, block_comm = FALSE,
                  comm_eps = NULL) {

  prep <- .prep_mdist(
    x = x,
    response = {{ response }},
    method_cat = method_cat,
    commensurable = commensurable,
    method_num = method_num,
    ncomp = ncomp,
    threshold = threshold,
    preset = preset,
    interaction = interaction,
    prop_nn = prop_nn,
    score = score,
    decision = decision,
    gower_average = gower_average,
    comm_eps = comm_eps,
    block_comm = block_comm
  )

  distance_mat <- .apply_mdist(prep, new_data = new_data)
  distance_mat <- .to_dissimilarity(distance_mat)

  params <- list(
    method_cat  = prep$method_cat,
    method_num  = prep$method_num,
    commensurable = prep$commensurable,
    comm_eps      = prep$comm_eps,
    block_comm    = prep$block_comm,
    gower_average = prep$gower_average,
    ncomp         = prep$ncomp,
    threshold     = prep$threshold,
    rectangular   = (nrow(as.matrix(distance_mat)) != ncol(as.matrix(distance_mat))),
    train_n       = nrow(prep$x_train),
    test_n        = if (!is.null(new_data)) nrow(tibble::as_tibble(new_data)) else NULL,
    cat_p         = if (!is.null(prep$cat_data))  ncol(prep$cat_data)  else 0,
    cont_p        = if (!is.null(prep$cont_data)) ncol(prep$cont_data) else 0,
    response_col  = prep$response_col,
    y             = prep$y,
    numeric_block_mean = prep$u_dep_bw_numeric$block_mean %||% NULL,
    numeric_block_scale = prep$u_dep_bw_numeric$block_scale %||% NULL,
    retained_ncomp = prep$u_dep_bw_numeric$retained_ncomp %||% NULL,
    preprocessor  = prep
  )

  MDist$new(
    distance = distance_mat,
    preset   = prep$preset,
    data     = prep$x_train,
    params   = params
  )
}
