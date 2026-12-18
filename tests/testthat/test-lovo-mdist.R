lovo_example <- function() {
  tibble::tibble(
    x = c(1, 2, 3, 4, 5, 6, 7, 8),
    y = c(1, 4, 2, 8, 5, 7, 3, 6),
    z = c(8, 1, 6, 2, 7, 3, 5, 4)
  )
}

lovo_methods <- function() {
  list(
    euclidean_std = list(preset = "euclidean"),
    euclidean_range = list(preset = "euclidean", method_num = "range")
  )
}

lovo_plot_example <- function() {
  df <- tidyr::expand_grid(method = c("A", "B"),
                           variable = c("c_low", "c_high", "n_low", "n_high"))
  df$variable_type <- rep(c("categorical", "categorical", "numeric", "numeric"), 2)
  df$relative_distance <- c(0.1, 0.5, 0.8, 0.9, 0.8, 0.6, 0.1, 1)
  df$ari_pam <- df$relative_distance
  manydist:::MDistLOVOCompare$new(df, methods = list(A = list(), B = list()))
}

test_that("LOVO and benchmark lists share optional names and display labels", {
  variants <- list(
    `My distance` = list(method_cat = "matching", method_num = "none", commensurable = TRUE),
    list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
    list(preset = "gower")
  )
  original <- variants
  specs <- all_dist_method_specs(methods = variants)
  result <- compare_lovo_mdist(lovo_example(), methods = variants)
  expect_identical(specs$label, c("My distance", "custom_1", "gower"))
  expect_identical(names(result$methods), specs$label)
  expect_identical(unname(result$methods), unname(variants))
  expect_identical(variants, original)
  expect_identical(levels(result$results$method), specs$label)
  expect_identical(levels(ggplot2::autoplot(result)$data$method), specs$label)
  built <- ggplot2::ggplot_build(ggplot2::autoplot(result))
  expect_identical(built$plot$scales$get_scales("colour")$get_labels(), specs$label)
  printed <- capture.output(print(result))
  summary_output <- capture.output(summarised <- summary(result))
  for (label in specs$label) {
    expect_true(any(grepl(label, printed, fixed = TRUE)))
    expect_true(any(grepl(label, summary_output, fixed = TRUE)))
  }
  expect_setequal(as.character(summarised$method), specs$label)
  for (i in seq_along(variants)) {
    direct <- do.call(lovo_mdist, c(list(x = lovo_example()), variants[[i]]))
    actual <- result$results[result$results$method == specs$label[[i]], ]
    expect_equal(actual[names(direct$results)], direct$results)
  }
  unnamed <- compare_lovo_mdist(lovo_example(), methods = unname(variants))
  expect_identical(names(unnamed$methods), c("custom_1", "custom_2", "gower"))
  expect_equal(unnamed$results[setdiff(names(unnamed$results), "method")],
               result$results[setdiff(names(result$results), "method")])
})

test_that("LOVO generated names handle blank names, presets, and collisions", {
  variants <- list(list(method_cat = "matching"), list(preset = "gower"),
                   list(preset = "gower"), list(method_cat = "matching"),
                   list(preset = "gower"), list(preset = "gower"))
  names(variants) <- c("", "", "", "custom_1", "gower", "gower_2")
  expected <- c("custom_2", "gower_3", "gower_4", "custom_1", "gower", "gower_2")
  result <- compare_lovo_mdist(lovo_example(), methods = variants)
  expect_identical(names(result$methods), expected)
  expect_identical(names(result$methods), all_dist_method_specs(methods = variants)$label)
  expect_false(anyDuplicated(levels(result$results$method)) > 0)
  blank <- setNames(rep(list(list(method_cat = "matching")), 3), c(NA_character_, "", "  "))
  expect_identical(names(compare_lovo_mdist(lovo_example(), methods = blank)$methods),
                   c("custom_1", "custom_2", "custom_3"))
  duplicate <- list(list(), list())
  names(duplicate) <- c("My distance", "My distance")
  expect_error(compare_lovo_mdist(lovo_example(), methods = duplicate), "unique names")
  expect_error(compare_lovo_mdist(lovo_example(), methods = "gower"), "specification lists")
  expect_error(compare_lovo_mdist(lovo_example(), methods = data.frame(a = 1)), "specification lists")
  expect_error(compare_lovo_mdist(lovo_example(), methods = list("gower")), "list of arguments")
  expect_error(compare_lovo_mdist(lovo_example(), methods = list()), "at least one specification")
})

test_that("optional LOVO names retain per-method response and PCA controls", {
  train <- lovo_example()
  train$group <- factor(rep(c("a", "b"), 4))
  variants <- list(
    lovo_method_spec(response = group, method_cat = "matching", response_used = FALSE),
    list(method_cat = "matching", method_num = "pc_scores", ncomp = 1)
  )
  result <- compare_lovo_mdist(train, methods = variants)
  expect_identical(names(result$methods), c("custom_1", "custom_2"))
  expect_identical(unname(result$methods), variants)
  for (i in seq_along(variants)) {
    direct <- do.call(lovo_mdist, c(list(x = train), variants[[i]]))
    actual <- result$results[result$results$method == names(result$methods)[[i]], ]
    expect_equal(actual[names(direct$results)], direct$results)
  }
})

test_that("LOVO comparison reorders within type and preserves background bands", {
  result <- lovo_plot_example()
  p <- ggplot2::autoplot(result, reorder = TRUE)
  expect_identical(levels(p$data$variable), c("c_high", "c_low", "n_high", "n_low"))
  rects <- ggplot2::ggplot_build(p)$data[1:2]
  expect_equal(rects[[1]]$xmin, 0.5)
  expect_equal(rects[[1]]$xmax, 2.5)
  expect_equal(rects[[2]]$xmin, 2.5)
  expect_equal(rects[[2]]$xmax, 4.5)
  expect_identical(as.character(p$data$variable_type[p$data$variable %in%
                      levels(p$data$variable)[1:2]]), rep("categorical", 4))
  expect_identical(levels(ggplot2::autoplot(result)$data$variable),
                   c("c_low", "c_high", "n_low", "n_high"))
})

test_that("LOVO comparison ordering respects metric direction and global top_n", {
  result <- lovo_plot_example()
  p <- ggplot2::autoplot(result, metric = "ari_pam", reorder = TRUE)
  expect_identical(levels(p$data$variable), c("c_low", "c_high", "n_low", "n_high"))
  selected <- ggplot2::autoplot(result, reorder = TRUE, top_n = 3)
  expect_identical(levels(selected$data$variable), c("c_high", "c_low", "n_high"))
  only_numeric <- ggplot2::autoplot(result, reorder = TRUE, top_n = 1)
  expect_identical(levels(only_numeric$data$variable), "n_high")
  result$results$variable_type <- NULL
  global <- ggplot2::autoplot(result, reorder = TRUE)
  expect_identical(levels(global$data$variable), c("n_high", "c_high", "c_low", "n_low"))
})

test_that("single-method LOVO uses the same type-preserving ordering", {
  result <- lovo_mdist(lovo_example(), preset = "euclidean")
  result$results <- lovo_plot_example()$results |>
    dplyr::filter(method == "A")
  p <- ggplot2::autoplot(result, reorder = TRUE)
  expect_identical(levels(p$data$variable), c("c_high", "c_low", "n_high", "n_low"))
  ascending <- ggplot2::autoplot(result, metric = "ari_pam", reorder = TRUE)
  expect_identical(levels(ascending$data$variable), c("c_low", "c_high", "n_low", "n_high"))
})

test_that("LOVO skips MDS diagnostics by default", {
  result <- lovo_mdist(lovo_example(), preset = "euclidean")

  expect_false(result$mds)
  expect_null(result$dims)
  expect_null(result$base_mds)
  expect_false(any(c(
    "cc_importance", "mds_congruence", "ac_importance"
  ) %in% names(result$results)))
  expect_output(print(result), "MDS diagnostics : not computed", fixed = TRUE)
  expect_error(
    ggplot2::autoplot(result, metric = "mds_congruence"),
    "Re-run with `mds = TRUE`",
    fixed = TRUE
  )
})

test_that("relative_distance is the only normalized MAD field and plot metric", {
  result <- lovo_mdist(lovo_example(), preset = "euclidean")
  comparison <- compare_lovo_mdist(lovo_example(), methods = lovo_methods())
  for (obj in list(result, comparison)) {
    expect_true("relative_distance" %in% names(obj$results))
    expect_false(any(c("mad_normalized", "mad_normalised") %in% names(obj$results)))
    expect_s3_class(ggplot2::autoplot(obj, metric = "relative_distance"), "ggplot")
    for (alias in c("mad_normalized", "mad_normalised")) {
      expect_error(ggplot2::autoplot(obj, metric = alias), "should be one of")
    }
    output <- c(capture.output(print(obj)), capture.output(summary(obj)))
    expect_false(any(grepl("mad_normali[sz]ed", output)))
  }
  expect_equal(result$results$relative_distance,
               result$results$mad_importance / sum(result$results$mad_importance))
  for (method in names(comparison$methods)) {
    rows <- comparison$results[comparison$results$method == method, ]
    expect_equal(rows$relative_distance, rows$mad_importance / sum(rows$mad_importance))
  }
  capture.output(summary_table <- summary(comparison))
  expected_means <- tapply(comparison$results$relative_distance,
                           comparison$results$method, mean)
  expect_equal(summary_table$rel_mean,
               as.numeric(expected_means[as.character(summary_table$method)]))
})

test_that("mds requests MDS diagnostics with the selected dimensions", {
  result <- lovo_mdist(
    lovo_example(),
    preset = "euclidean",
    mds = TRUE,
    dims = 2
  )

  expect_true(result$mds)
  expect_equal(result$dims, 2L)
  expect_equal(dim(result$base_mds), c(nrow(lovo_example()), 2L))
  expect_true(all(c(
    "cc_importance", "mds_congruence", "ac_importance"
  ) %in% names(result$results)))
  expect_s3_class(
    ggplot2::autoplot(result, metric = "mds_congruence"),
    "ggplot"
  )
})

test_that("LOVO summary omits response and MDS invocation details", {
  result <- lovo_mdist(
    lovo_example(),
    preset = "gower",
    mds = TRUE,
    dims = 2
  )

  output <- capture.output(summary(result))

  expect_false(any(grepl("response used", output, fixed = TRUE)))
  expect_false(any(grepl("MDS diagnostics", output, fixed = TRUE)))
  expect_false(any(grepl("dims", output, fixed = TRUE)))
  expect_true(any(grepl("preset : gower", output, fixed = TRUE)))
})

test_that("LOVO validates the MDS controls", {
  expect_error(
    lovo_mdist(lovo_example(), preset = "euclidean", mds = NA),
    "mds must be a single TRUE/FALSE value",
    fixed = TRUE
  )
  expect_error(
    lovo_mdist(
      lovo_example(),
      preset = "euclidean",
      mds = TRUE,
      dims = 0
    ),
    "dims must be a single positive integer",
    fixed = TRUE
  )

  expect_warning(
    result <- lovo_mdist(
      lovo_example(),
      preset = "euclidean",
      dims = 1
    ),
    "`dims` is ignored when `mds = FALSE`",
    fixed = TRUE
  )
  expect_false(result$mds)
})

test_that("LOVO comparison supports default-off and requested MDS", {
  without_mds <- compare_lovo_mdist(
    lovo_example(),
    methods = lovo_methods()
  )

  expect_false(without_mds$mds)
  expect_null(without_mds$dims)
  expect_false("mds_congruence" %in% names(without_mds$results))

  without_summary <- NULL
  expect_output(
    without_summary <- summary(without_mds),
    "MDS diagnostics : not computed",
    fixed = TRUE
  )
  expect_false(any(c("mds_min", "mds_max", "mds_mean") %in%
                     names(without_summary)))

  with_mds <- compare_lovo_mdist(
    lovo_example(),
    methods = lovo_methods(),
    mds = TRUE,
    dims = 2
  )

  expect_true(with_mds$mds)
  expect_equal(with_mds$dims, 2L)
  expect_true("mds_congruence" %in% names(with_mds$results))

  with_summary <- NULL
  expect_output(
    with_summary <- summary(with_mds),
    "MDS diagnostics : 2 dimensions",
    fixed = TRUE
  )
  expect_true(all(c("mds_min", "mds_max", "mds_mean") %in%
                    names(with_summary)))
})

test_that("LOVO comparison warns when dims is supplied without MDS", {
  expect_warning(
    result <- compare_lovo_mdist(
      lovo_example(),
      methods = lovo_methods(),
      dims = 1
    ),
    "`dims` is ignored when `mds = FALSE`",
    fixed = TRUE
  )
  expect_false(result$mds)
})

test_that("MDS and clustering diagnostics can be requested independently", {
  skip_if_not_installed("mclust")

  clusters_only <- lovo_mdist(
    lovo_example(),
    preset = "euclidean",
    cluster_k = 2,
    cluster_methods = "pam"
  )

  expect_true("pam_importance" %in% names(clusters_only$results))
  expect_false("mds_congruence" %in% names(clusters_only$results))

  both <- lovo_mdist(
    lovo_example(),
    preset = "euclidean",
    mds = TRUE,
    dims = 2,
    cluster_k = 2,
    cluster_methods = "pam"
  )

  expect_true(all(c("pam_importance", "mds_congruence") %in%
                    names(both$results)))
})
