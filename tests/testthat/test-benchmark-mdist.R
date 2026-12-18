benchmark_example <- function() {
  tibble::tibble(
    group = factor(rep(c("a", "b", "c"), each = 4)),
    category = factor(rep(c("x", "y"), 6)),
    value_1 = c(1, 2, 1, 2, 5, 6, 5, 6, 9, 10, 9, 10),
    value_2 = c(2, 1, 2, 1, 6, 5, 6, 5, 10, 9, 10, 9)
  )
}

benchmark_specs <- function(presets = c("gower", "u_indep")) {
  all_dist_method_specs(
    preset = presets
  )
}

test_that("specification grids use preset alone to distinguish custom settings", {
  specs <- all_dist_method_specs()
  expect_identical(names(specs), c("preset", "method_cat", "method_num", "commensurable"))
  custom <- dplyr::filter(specs, preset == "custom")
  expect_gt(nrow(custom), 0L)
  expect_false(anyNA(custom))
  presets <- all_dist_method_specs(preset = "all")
  expect_false(any(presets$preset == "custom"))
  expect_true(all(is.na(presets$method_cat)))
})

test_that("benchmark dispatch is inferred from preset and ignores legacy type labels", {
  custom <- tibble::tibble(preset = "custom", method_cat = "matching",
                           method_num = "std", commensurable = TRUE)
  specs <- dplyr::bind_rows(benchmark_specs("gower"), custom)
  # Contradictory legacy labels cannot override the actual preset.
  specs$spec_type <- c("component", "preset")
  result <- benchmark_mdist(benchmark_example(), specs = specs)
  expect_true(all(result$ok))
  expect_false("spec_type" %in% names(result))
  expect_identical(result$result[[1]]$preset, "gower")
  expect_identical(result$result[[2]]$preset, "custom")
  expect_equal(result$result[[2]]$distance,
               mdist(benchmark_example(), method_cat = "matching",
                     method_num = "std", commensurable = TRUE)$distance)
  expect_match(attr(result, "method_labels")[2], "matching + std", fixed = TRUE)
  expect_output(print(result), "Methods:", fixed = TRUE)
  expect_error(benchmark_mdist(benchmark_example(),
                               specs = dplyr::mutate(custom, preset = NA_character_)),
               "nonmissing, nonempty")
})

test_that("benchmark_mdist retains its tibble interface", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs()
  )

  expect_s3_class(result, "MDistBenchmark")
  expect_s3_class(result, "tbl_df")
  expect_true(all(c("result", "ok", "error") %in% names(result)))
  expect_true(all(result$ok))

  selected <- dplyr::select(result, preset, ok)
  expect_equal(names(selected), c("preset", "ok"))
  expect_output(print(selected), "preset")

  reordered <- dplyr::arrange(result, dplyr::desc(.data$preset))
  expect_output(print(reordered), "preset")
})

test_that("benchmark printing is compact and reports failures", {
  successful <- benchmark_specs("gower") |>
    dplyr::mutate(label = "Gower")
  failed <- successful |>
    dplyr::mutate(
      label = "Invalid preset",
      preset = "not_a_preset"
    )

  result <- benchmark_mdist(
    benchmark_example(),
    specs = dplyr::bind_rows(successful, failed)
  )

  output <- capture.output(print(result))

  expect_true(any(grepl("MDistBenchmark", output, fixed = TRUE)))
  expect_true(any(grepl("specifications : 2", output, fixed = TRUE)))
  expect_true(any(grepl("successful     : 1", output, fixed = TRUE)))
  expect_true(any(grepl("failed         : 1", output, fixed = TRUE)))
  expect_true(any(grepl("Methods:", output, fixed = TRUE)))
  expect_true(any(grepl("Failures:", output, fixed = TRUE)))
  expect_true(any(grepl("Invalid preset", output, fixed = TRUE)))
  expect_true(any(grepl("summary(x)", output, fixed = TRUE)))
})

test_that("benchmark summary displays tables and returns the complete pairwise tibble", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs(c("gower", "u_indep", "u_dep")),
    mds = TRUE
  )
  stored <- attr(result, "comparisons")
  expect_output(
    visible_result <- withVisible(summary(result, n = 1L)),
    "Pairwise diagnostics",
    fixed = TRUE
  )
  expect_false(visible_result$visible)
  expect_s3_class(visible_result$value, "tbl_df")
  expect_identical(visible_result$value, stored)
  expect_equal(nrow(visible_result$value), 3L)
  expect_true(all(c("method_1", "method_2", "mad", "relative_distance",
                    "mds_congruence", "alienation") %in% names(stored)))
})

test_that("benchmark summary selects and formats upper-triangular measures", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs(c("gower", "u_indep", "u_dep")),
    mds = TRUE
  )
  stored <- attr(result, "comparisons")
  stored$mad <- c(1.23456, 2.34567, NA_real_)
  attr(result, "comparisons") <- stored
  output <- capture.output(returned <- summary(result, metric = "mad", digits = 2))
  expect_identical(returned, stored)
  expect_true(any(grepl("upper triangle; diagonal omitted", output, fixed = TRUE)))
  expect_equal(sum(grepl("1.23", output, fixed = TRUE)), 1L)
  expect_equal(sum(grepl("2.35", output, fixed = TRUE)), 1L)
  expect_true(any(grepl("NA", output, fixed = TRUE)))
  expect_false(any(grepl("relative_distance:", output, fixed = TRUE)))
  last_label <- tail(attr(result, "method_labels")[result$ok], 1)
  last_row <- output[grepl(paste0("^", last_label, " +$"), output)]
  expect_length(last_row, 0L)
  expect_true(any(grepl(last_label, output, fixed = TRUE)))

  all_output <- capture.output(summary(result))
  for (metric in c("mad", "relative_distance", "mds_congruence", "alienation")) {
    expect_true(any(all_output == paste0(metric, ":")))
  }
  expect_error(summary(result, metric = "unknown"), "Unknown benchmark metric")
  expect_error(summary(result, metric = "ari"), "No ARI metrics")
  expect_error(summary(result, metric = character()), "non-empty character")
  expect_error(summary(result, digits = -1), "digits")
  expect_error(summary(result, digits = Inf), "digits")
  expect_error(summary(result, n = 0), "`n`", fixed = TRUE)
  expect_error(summary(result, width = 1), "width")
})

test_that("summary omits the displayed empty first column and final row", {
  result <- benchmark_mdist(benchmark_example(),
                            specs = benchmark_specs(c("gower", "u_indep", "u_dep")))
  stored <- attr(result, "comparisons")
  labels <- attr(result, "method_labels")
  for (n in c(2, 3, Inf)) {
    output <- capture.output(returned <- summary(result, metric = "mad", n = n, width = 120))
    expect_identical(returned, stored)
    final_label <- labels[min(length(labels), n)]
    expect_false(any(grepl(paste0("^", final_label, " +$"), output)))
    expect_true(any(grepl(final_label, output, fixed = TRUE)))
    header <- output[match("mad:", output) + 1L]
    expect_false(grepl(labels[[1]], header, fixed = TRUE))
    for (label in labels[seq.int(2L, min(length(labels), n))]) {
      expect_true(grepl(label, header, fixed = TRUE))
    }
    expect_true(any(startsWith(output, paste0(labels[[1]], " "))))
  }
  output <- capture.output(returned <- summary(result, n = 1))
  expect_true(any(grepl("At least two methods", output, fixed = TRUE)))
  expect_identical(returned, stored)
  expect_identical(attr(result, "comparisons"), stored)
})

test_that("summary handles failed methods and ARI selection without refitting", {
  specs <- benchmark_specs(c("gower", "u_indep", "u_dep"))
  specs$preset[2] <- "not_a_preset"
  result <- benchmark_mdist(benchmark_example(), specs = specs,
                            cluster_k = 3, cluster_methods = c("pam", "hclust"))
  output <- capture.output(summary(result, metric = "ari"))
  expect_true(any(output == "ari_pam:"))
  expect_true(any(output == "ari_hclust:"))
  expect_false(any(output == "mad:"))
  expect_false(any(grepl("not_a_preset", output, fixed = TRUE)))
  output <- capture.output(summary(result, metric = c("mad", "ari_pam")))
  expect_true(any(output == "mad:"))
  expect_true(any(output == "ari_pam:"))
  expect_false(any(output == "ari_hclust:"))
  old_width <- getOption("width")
  capture.output(summary(result, n = 1, width = 60))
  expect_identical(getOption("width"), old_width)
})

test_that("the obsolete benchmark extractor is not exported", {
  expect_false("benchmark_comparisons" %in% getNamespaceExports("manydist"))
})

test_that("benchmark summary handles fewer than two successful methods", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs("gower")
  )

  metric_summary <- NULL
  expect_output(
    metric_summary <- summary(result),
    "No pairwise diagnostics are available",
    fixed = TRUE
  )
  expect_equal(nrow(metric_summary), 0L)
  expect_identical(metric_summary, attr(result, "comparisons"))
})

test_that("pairwise metrics are zero or one for identical specifications", {
  one_spec <- benchmark_specs("gower")
  specs <- dplyr::bind_rows(one_spec, one_spec)

  result <- benchmark_mdist(benchmark_example(), specs = specs, mds = TRUE)
  capture.output(comparisons <- summary(result))

  expect_equal(nrow(comparisons), 1L)
  expect_equal(comparisons$mad, 0)
  expect_equal(comparisons$relative_distance, 0)
  expect_equal(comparisons$mds_congruence, 1, tolerance = 1e-10)
  expect_equal(comparisons$alienation, 0, tolerance = 1e-7)
})

test_that("benchmark creates one row per unique method pair", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs(c("gower", "u_indep", "u_dep")),
    mds = TRUE
  )
  capture.output(comparisons <- summary(result))

  expect_equal(nrow(comparisons), choose(sum(result$ok), 2))
  expect_true(all(
    c("mad", "relative_distance", "mds_congruence", "alienation") %in%
      names(comparisons)
  ))
  expect_false(any(grepl("^ari_", names(comparisons))))
})

test_that("cluster_k controls optional pairwise ARI diagnostics", {
  one_spec <- benchmark_specs("gower")
  specs <- dplyr::bind_rows(one_spec, one_spec)

  without_clusters <- benchmark_mdist(
    benchmark_example(),
    specs = specs,
    cluster_k = NULL
  )
  expect_false("ari_pam" %in% names(
    attr(without_clusters, "comparisons")
  ))

  with_clusters <- benchmark_mdist(
    benchmark_example(),
    specs = specs,
    cluster_k = 3,
    cluster_methods = "pam"
  )
  capture.output(comparisons <- summary(with_clusters))

  expect_true("ari_pam" %in% names(comparisons))
  expect_equal(comparisons$ari_pam, 1)

  cluster_summary <- NULL
  expect_output(
    cluster_summary <- summary(with_clusters),
    "Pairwise diagnostics",
    fixed = TRUE
  )
  expect_true("ari_pam" %in% names(cluster_summary))
})

test_that("benchmark clustering arguments are validated", {
  expect_error(
    benchmark_mdist(
      benchmark_example(),
      specs = benchmark_specs(),
      cluster_k = 1
    ),
    "between 2 and nrow"
  )

  expect_error(
    benchmark_mdist(
      benchmark_example(),
      specs = benchmark_specs(),
      cluster_k = 3,
      cluster_methods = "unknown"
    ),
    "must be a subset"
  )
})

test_that("autoplot draws pairwise and clustering heatmaps", {
  one_spec <- benchmark_specs("gower")
  specs <- dplyr::bind_rows(one_spec, one_spec)

  result <- benchmark_mdist(
    benchmark_example(),
    specs = specs,
    cluster_k = 3,
    cluster_methods = "pam",
    mds = TRUE
  )

  expect_s3_class(
    ggplot2::autoplot(result, metric = "relative_distance"),
    "ggplot"
  )
  expect_s3_class(
    ggplot2::autoplot(result, metric = "ari", cluster_method = "pam"),
    "ggplot"
  )

  for (metric in c(
    "relative_distance", "mad", "alienation", "mds_congruence", "ari", "ari_pam"
  )) {
    plot <- ggplot2::autoplot(result, metric = metric)
    fill_scale <- plot$scales$get_scales("fill")
    expect_equal(
      fill_scale$palette(c(0, 1)),
      c("#E76F51", "#008CFF"),
      info = metric
    )
    expect_equal(plot$layers[[2]]$aes_params$colour, "white", info = metric)
    expect_equal(plot$layers[[2]]$aes_params$fontface, "plain", info = metric)
    expect_false(any(plot$data$method_1 == plot$data$method_2), info = metric)
    expect_false(plot$scales$get_scales("x")$drop, info = metric)
    expect_false(plot$scales$get_scales("y")$drop, info = metric)
    labels <- attr(result, "method_labels")[result$ok]
    expect_identical(levels(plot$data$x_method), tail(labels, -1L), info = metric)
    expect_identical(levels(plot$data$y_method), rev(head(labels, -1L)), info = metric)
    if (startsWith(metric, "ari")) {
      expect_equal(fill_scale$limits, c(0, 1), info = metric)
    } else {
      expect_null(fill_scale$limits, info = metric)
    }
  }
})

test_that("heatmaps omit both empty margins without losing comparisons or facets", {
  specs <- benchmark_specs(c("gower", "u_indep", "u_dep"))
  result <- benchmark_mdist(benchmark_example(), specs = specs,
                            cluster_k = 3, cluster_methods = c("pam", "hclust"))
  stored <- attr(result, "comparisons")
  labels <- attr(result, "method_labels")[result$ok]
  for (metric in c("mad", "relative_distance", "ari_pam", "ari")) {
    plot <- ggplot2::autoplot(result, metric = metric)
    built <- ggplot2::ggplot_build(plot)
    expect_identical(levels(plot$data$x_method), tail(labels, -1L))
    expect_identical(levels(plot$data$y_method), rev(head(labels, -1L)))
    expect_false(anyNA(plot$data$y_method))
    expect_false(anyNA(plot$data$x_method))
    expect_equal(nrow(plot$data), nrow(stored) * if (metric == "ari") 2 else 1)
    for (panel in built$layout$panel_params) {
      expect_equal(length(panel$x$breaks), 2L)
      expect_equal(length(panel$y$breaks), 2L)
    }
  }
  expect_identical(attr(result, "comparisons"), stored)
  specs$preset[2] <- "invalid"
  failed <- benchmark_mdist(benchmark_example(), specs = specs)
  plot <- ggplot2::autoplot(failed)
  expect_equal(length(levels(plot$data$x_method)), 1L)
  expect_equal(length(levels(plot$data$y_method)), 1L)
  expect_equal(nrow(plot$data), 1L)
})

test_that("MDS comparisons are opt-in and independent of clustering", {
  specs <- benchmark_specs(c("gower", "u_indep", "u_dep"))
  off <- benchmark_mdist(benchmark_example(), specs = specs,
                          cluster_k = 3, cluster_methods = "pam")
  on <- benchmark_mdist(benchmark_example(), specs = specs,
                         cluster_k = 3, cluster_methods = "pam", mds = TRUE)
  off_pairs <- attr(off, "comparisons")
  on_pairs <- attr(on, "comparisons")
  expect_false(any(c("mds_congruence", "alienation") %in% names(off_pairs)))
  expect_true(all(c("mds_congruence", "alienation", "ari_pam") %in% names(on_pairs)))
  expect_identical(off_pairs, on_pairs[names(off_pairs)])
  expect_false(attr(off, "benchmark_parameters")$mds)
  expect_null(attr(off, "benchmark_parameters")$dims)
  expect_identical(attr(on, "benchmark_parameters")$dims, 2L)
  output <- capture.output(summary(off))
  expect_false(any(grepl("alienation|mds_congruence", output)))
  expect_output(print(off), "not computed", fixed = TRUE)
  for (metric in c("alienation", "mds_congruence")) {
    expect_error(summary(off, metric = metric), "mds = TRUE", fixed = TRUE)
    expect_error(ggplot2::autoplot(off, metric = metric), "mds = TRUE", fixed = TRUE)
  }
  for (enabled in c(FALSE, TRUE)) {
    empty <- benchmark_mdist(benchmark_example(), specs = specs[1, ], mds = enabled)
    expect_equal(nrow(attr(empty, "comparisons")), 0L)
    expect_identical("alienation" %in% names(attr(empty, "comparisons")), enabled)
  }
})

test_that("disabled MDS performs no fitting and ignores dims consistently with LOVO", {
  local_mocked_bindings(.benchmark_mds = function(...) stop("Unexpected MDS fit"),
                        congruence_coeff = function(...) stop("Unexpected congruence"))
  expect_no_warning(result <- benchmark_mdist(benchmark_example(), specs = benchmark_specs()))
  expect_true(all(result$ok))
  expect_warning(benchmark_mdist(benchmark_example(), specs = benchmark_specs(), dims = NA),
                  "ignored when `mds = FALSE`", fixed = TRUE)
  expect_error(benchmark_mdist(benchmark_example(), specs = benchmark_specs(), mds = NA), "`mds`")
  expect_error(benchmark_mdist(benchmark_example(), specs = benchmark_specs(), mds = 1), "`mds`")
  expect_error(benchmark_mdist(benchmark_example(), specs = benchmark_specs(), mds = logical()), "`mds`")
})

test_that("MDS dimensions are validated only when enabled", {
  for (dims in list(NA, Inf, 0, 1.5, 12, "two")) {
    expect_error(benchmark_mdist(benchmark_example(), specs = benchmark_specs(),
                                 mds = TRUE, dims = dims), "`dims`")
  }
})

test_that("ARI colours are fixed across observed ranges and retain negatives", {
  result <- benchmark_mdist(
    benchmark_example(),
    specs = benchmark_specs(),
    cluster_k = 3,
    cluster_methods = "pam"
  )

  capture.output(comparisons <- summary(result))
  comparisons$ari_pam <- 0.6
  attr(result, "comparisons") <- comparisons
  high_plot <- ggplot2::autoplot(result, metric = "ari")
  high_scale <- ggplot2::ggplot_build(high_plot)$plot$scales$get_scales("fill")
  expect_equal(high_scale$get_limits(), c(0, 1))
  expect_equal(high_scale$map(0.6), high_scale$palette(0.6))

  comparisons$ari_pam <- -0.2
  attr(result, "comparisons") <- comparisons
  negative_plot <- ggplot2::autoplot(result, metric = "ari")
  negative_build <- ggplot2::ggplot_build(negative_plot)
  negative_scale <- negative_build$plot$scales$get_scales("fill")
  expect_equal(negative_scale$map(0.6), high_scale$map(0.6))
  expect_equal(negative_build$data[[1]]$fill, "#E76F51")
  expect_equal(negative_build$data[[2]]$label, "-0.20")
  expect_equal(length(negative_build$layout$panel_params[[1]]$x$breaks), 1L)
  expect_equal(length(negative_build$layout$panel_params[[1]]$y$breaks), 1L)
})
