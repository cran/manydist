#' Create a grid or table of `mdist()` method specifications
#'
#' Construct a tibble of valid method specifications that can be passed to
#' [benchmark_mdist()] or iterated over manually to benchmark [mdist()] across
#' multiple configurations.
#'
#' Select named presets or construct custom specifications from the categorical
#' methods and numerical preprocessing options listed in [dist_methods_tbl()].
#' Alternatively, convert an explicit list into a benchmark specification table.
#' This includes distance-only `methods` lists supplied to [compare_lovo_mdist()],
#' with the same optional names and generated labels.
#'
#' @param method_cat Optional character vector restricting the categorical
#'   methods used in custom specifications.
#' @param method_num Optional character vector restricting the numerical
#'   preprocessing methods used in custom specifications.
#' @param preset `NULL` (the default) returns custom combinations only. A
#'   character vector selects named presets; `"all"` selects all named presets.
#'   Include `"custom"` explicitly to also return custom combinations, for
#'   example `c("all", "custom")`. Component filters apply only to custom rows.
#' @param commensurable Optional logical vector restricting the commensurable
#'   values used in custom specifications.
#' @param methods Optional list of individual specifications. Outer list names
#'   are optional. Each element
#'   must be a named list containing a `preset`, or custom `method_cat`,
#'   `method_num`, `commensurable`, and optionally `block_comm` arguments.
#'   Both custom entries and commensurable presets may set `comm_eps` as in
#'   [mdist()]. Missing bounds are recorded as `NA` when this column is present.
#'   Omitted custom arguments use the defaults of [mdist()]. Each element becomes
#'   one row, in the supplied order. Supplied names become display labels;
#'   unnamed presets use their preset names, and unnamed custom entries receive
#'   `"custom_1"`, `"custom_2"`, and so on. Generated labels are made unique.
#'   Cannot be combined with the grid-selection arguments. Arguments not supported
#'   by [benchmark_mdist()] are rejected rather than silently discarded.
#'
#' @return A tibble where each row represents one valid `mdist()` specification.
#'   The tibble contains `preset`, `method_cat`, `method_num`, and
#'   `commensurable`. With `methods`, it also contains `label` and, if supplied
#'   in any entry, `block_comm` and/or `comm_eps`.
#'
#' @details
#' Rows with `preset = "custom"` use the explicit categorical, numerical, and
#' commensurability options. Named presets determine those settings internally.
#'
#' With `commensurable = TRUE`, custom grids retain only `"none"` and
#' `"pc_scores"` numerical preprocessing. Variable-wise affine scaling cancels
#' under commensurability, so `"std"` and `"robust"` are omitted as redundant
#' with `"none"`. Range scaling is also omitted from commensurable grids; it
#' clips new observations outside the training range, so its equivalence on
#' training data does not extend to all new observations. These restrictions
#' affect grid construction, not the options accepted by [mdist()].
#'
#' Named preset rows retain `NA` in their component columns: their settings are
#' determined by the preset. Supplying component filters without requesting
#' custom rows gives an error rather than silently ignoring those filters.
#'
#' With `methods`, no combinations are generated and no explicit numerical
#' scaling choices are removed. Supplied nonblank names must be unique and are
#' preserved unchanged, even when generated labels would otherwise collide.
#' Missing, `NA`, empty, and whitespace-only names are treated as unnamed.
#' Named presets cannot also specify component arguments, since benchmarking uses the
#' preset's settings. Custom `block_comm = TRUE` requires `method_num =
#' "pc_scores"` and `commensurable = TRUE`. Response and clustering options
#' belong in [benchmark_mdist()], not in individual list entries.
#'
#' @examples
#' all_dist_method_specs()
#' all_dist_method_specs(preset = c("gower", "u_indep", "u_dep"))
#' all_dist_method_specs(preset = "all")
#' all_dist_method_specs(preset = c("all", "custom"))
#' all_dist_method_specs(method_cat = c("tvd", "le_and_ho"))
#'
#' variants <- list(
#'   `My distance` = list(method_cat = "matching", method_num = "none", commensurable = TRUE),
#'   list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
#'   list(preset = "gower")
#' )
#' # Labels: My distance, custom_1, gower
#' all_dist_method_specs(methods = variants)
#'
#' @export
all_dist_method_specs <- function(
    method_cat = NULL,
    method_num = NULL,
    preset = NULL,
    commensurable = NULL,
    methods = NULL
) {
  if (!is.null(methods)) {
    if (!is.null(method_cat) || !is.null(method_num) || !is.null(preset) ||
        !is.null(commensurable)) {
      stop("`methods` cannot be combined with grid-selection arguments.",
           call. = FALSE)
    }
    return(.method_specs_from_list(methods))
  }
  tbl <- dist_methods_tbl()

  preset_tbl <- tbl |>
    dplyr::filter(.data$argument == "preset", .data$method != "custom")

  cat_tbl <- tbl |>
    dplyr::filter(.data$argument == "method_cat")

  num_tbl <- tbl |>
    dplyr::filter(.data$argument == "method_num")

  philentropy_to_remove <- c(
    "euclidean",
    "manhattan",
    "gower",
    "minkowski",
    "avg"
  )

  cat_tbl <- cat_tbl |>
    dplyr::filter(
      !(
        .data$engine == "philentropy" &
          .data$method %in% philentropy_to_remove
      )
    )

  validate_names <- function(value, choices, argument) {
    if (!is.null(value) && (!is.character(value) || anyNA(value) ||
                            any(!value %in% choices))) {
      stop("`", argument, "` must be NULL or a character vector containing: ",
           paste(choices, collapse = ", "), ".", call. = FALSE)
    }
  }
  validate_names(preset, c("all", "custom", preset_tbl$method), "preset")
  validate_names(method_cat, cat_tbl$method, "method_cat")
  validate_names(method_num, num_tbl$method, "method_num")
  if (!is.null(commensurable) &&
      (!is.logical(commensurable) || anyNA(commensurable))) {
    stop("`commensurable` must be NULL or a logical vector without missing values.",
         call. = FALSE)
  }

  include_custom <- is.null(preset) || "custom" %in% preset
  component_filters <- !is.null(method_cat) || !is.null(method_num) ||
    !is.null(commensurable)
  if (!include_custom && component_filters) {
    stop("Component filters apply to custom rows. Include 'custom' in `preset` ",
         "or leave `preset = NULL`.", call. = FALSE)
  }

  if (!"all" %in% preset) {
    preset_tbl <- preset_tbl |>
      dplyr::filter(.data$method %in% preset)
  }

  if (!is.null(method_cat)) {
    cat_tbl <- cat_tbl |>
      dplyr::filter(.data$method %in% method_cat)
  }

  if (!is.null(method_num)) {
    num_tbl <- num_tbl |>
      dplyr::filter(.data$method %in% method_num)
  }

  if (is.null(commensurable)) {
    commensurable_vals <- c(TRUE, FALSE)
  } else {
    commensurable_vals <- commensurable
  }

  preset_specs <- preset_tbl |>
    dplyr::transmute(
      preset = .data$method,
      method_cat = NA_character_,
      method_num = NA_character_,
      commensurable = NA
    )

  if (!include_custom) {
    return(preset_specs)
  }

  custom_specs <- tidyr::crossing(
    method_cat = cat_tbl$method,
    method_num = num_tbl$method,
    commensurable = commensurable_vals
  ) |>
    dplyr::mutate(
      preset = "custom"
    ) |>
    dplyr::select(
      preset,
      method_cat,
      method_num,
      commensurable
    ) |>
    dplyr::filter(
      !(
        .data$commensurable == TRUE &
          !.data$method_num %in% c("none", "pc_scores")
      )
    )

  dplyr::bind_rows(preset_specs, custom_specs)
}

# Normalize the explicit-list interface without expanding a grid.
.method_specs_from_list <- function(methods) {
  labels <- .method_list_labels(methods)
  original_names <- names(methods) %||% rep("", length(methods))
  supplied <- !is.na(original_names) & nzchar(trimws(original_names))
  empty <- tibble::tibble(preset = character(), method_cat = character(),
                         method_num = character(), commensurable = logical(),
                         label = character())
  if (length(methods) == 0L) return(empty)

  catalog <- dist_methods_tbl()
  choices <- split(catalog$method, catalog$argument)
  supported <- c("preset", "method_cat", "method_num", "commensurable", "block_comm", "comm_eps")
  defaults <- formals(mdist)
  has_block <- any(vapply(methods, function(x) "block_comm" %in% names(x), logical(1)))
  has_eps <- any(vapply(methods, function(x) "comm_eps" %in% names(x), logical(1)))

  rows <- lapply(seq_along(methods), function(i) {
    entry <- methods[[i]]
    fail <- function(message) {
      entry_name <- if (supplied[[i]]) paste0("'", labels[[i]], "'") else paste0("#", i)
      stop("Invalid `methods` entry ", entry_name, ": ", message, call. = FALSE)
    }
    if (!is.list(entry) || is.data.frame(entry) ||
        (length(entry) > 0L &&
         (is.null(names(entry)) || anyNA(names(entry)) ||
          any(!nzchar(names(entry))) || anyDuplicated(names(entry))))) {
      fail("use a named list of scalar arguments (or list() for the defaults).")
    }
    unknown <- setdiff(names(entry), supported)
    if (length(unknown)) {
      fail(paste0("unsupported argument(s): ", paste(unknown, collapse = ", "),
                  ". Supported arguments: ", paste(supported, collapse = ", "), "."))
    }
    check_name <- function(value, argument) {
      if (!is.character(value) || length(value) != 1L || is.na(value) ||
          !value %in% choices[[argument]]) {
        fail(paste0("`", argument, "` must be one available ", argument, " name."))
      }
    }
    check_flag <- function(value, argument) {
      if (!is.logical(value) || length(value) != 1L || is.na(value)) {
        fail(paste0("`", argument, "` must be TRUE or FALSE."))
      }
    }
    preset <- entry$preset %||% "custom"
    check_name(preset, "preset")
    tryCatch(.check_comm_eps(entry$comm_eps), error = function(e) fail(conditionMessage(e)))
    if (preset != "custom") {
      components <- setdiff(names(entry), c("preset", "comm_eps"))
      components <- components[!vapply(entry[components], is.null, logical(1))]
      if (length(components)) fail("named presets cannot be combined with component arguments.")
      row <- tibble::tibble(preset = preset, method_cat = NA_character_,
                            method_num = NA_character_, commensurable = NA,
                            label = labels[[i]])
      if (has_block) row$block_comm <- FALSE
      if (has_eps) row$comm_eps <- entry$comm_eps %||% NA_real_
      return(row)
    }
    method_cat <- entry$method_cat %||% defaults$method_cat
    commensurable <- entry$commensurable %||% defaults$commensurable
    block_comm <- entry$block_comm %||% defaults$block_comm
    check_name(method_cat, "method_cat")
    check_flag(commensurable, "commensurable")
    check_flag(block_comm, "block_comm")
    method_num <- .resolve_preset("custom", method_cat, commensurable,
                                  entry$method_num, FALSE)$method_num
    check_name(method_num, "method_num")
    if (block_comm && (method_num != "pc_scores" || !commensurable)) {
      fail("`block_comm = TRUE` requires method_num = 'pc_scores' and commensurable = TRUE.")
    }
    row <- tibble::tibble(preset = "custom", method_cat = method_cat,
                          method_num = method_num, commensurable = commensurable,
                          label = labels[[i]])
    if (has_block) row$block_comm <- block_comm
    if (has_eps) row$comm_eps <- entry$comm_eps %||% NA_real_
    row
  })
  dplyr::bind_rows(rows)
}

# Shared display names, independent of the argument validation for each consumer.
.method_list_labels <- function(methods) {
  if (!is.list(methods) || is.data.frame(methods)) {
    stop("`methods` must be a list of named specification lists.", call. = FALSE)
  }
  labels <- names(methods) %||% rep("", length(methods))
  supplied <- !is.na(labels) & nzchar(trimws(labels))
  if (anyDuplicated(labels[supplied])) {
    stop("`methods` must have unique names where names are supplied.", call. = FALSE)
  }
  presets <- vapply(methods, function(entry) {
    preset <- if (is.list(entry) && !is.data.frame(entry)) entry[["preset"]] else NULL
    if (is.character(preset) && length(preset) == 1L && !is.na(preset)) preset else "custom"
  }, character(1))
  used <- labels[supplied]
  custom_number <- 0L
  for (i in which(!supplied)) {
    if (presets[[i]] == "custom") {
      repeat {
        custom_number <- custom_number + 1L
        label <- paste0("custom_", custom_number)
        if (!label %in% used) break
      }
    } else {
      base_label <- presets[[i]]
      label <- base_label
      suffix <- 1L
      while (label %in% used) {
        suffix <- suffix + 1L
        label <- paste0(base_label, "_", suffix)
      }
    }
    labels[[i]] <- label
    used <- c(used, label)
  }
  labels
}
