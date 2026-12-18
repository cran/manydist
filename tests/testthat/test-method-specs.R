test_that("preset selection replaces mode without including unwanted rows", {
  expect_false("mode" %in% names(formals(all_dist_method_specs)))
  expect_error(all_dist_method_specs(mode = "full"), "unused argument")
  custom <- all_dist_method_specs()
  expect_true(all(custom$preset == "custom"))
  expect_false(anyNA(custom))

  selected <- all_dist_method_specs(preset = c("gower", "u_indep", "u_dep"))
  expect_setequal(selected$preset, c("gower", "u_indep", "u_dep"))
  expect_equal(nrow(selected), 3L)
  expect_true(all(is.na(selected$method_cat)))

  presets <- all_dist_method_specs(preset = "all")
  catalogue <- dist_methods_tbl() |>
    dplyr::filter(argument == "preset", method != "custom")
  expect_setequal(presets$preset, catalogue$method)
  expect_false("custom" %in% presets$preset)
  expect_identical(all_dist_method_specs(preset = "custom"), custom)
  full <- all_dist_method_specs(preset = c("all", "custom"))
  expect_equal(nrow(full), nrow(presets) + nrow(custom))
  expect_identical(dplyr::filter(full, preset == "custom"), custom)
  expect_equal(nrow(all_dist_method_specs(preset = c("gower", "gower"))), 1L)
  expect_equal(nrow(all_dist_method_specs(preset = character())), 0L)
})

test_that("component arguments filter custom grids and can accompany named presets", {
  selected <- all_dist_method_specs(
    method_cat = c("matching", "tvd"),
    method_num = c("none", "std", "robust", "pc_scores"), commensurable = TRUE
  )
  expect_equal(nrow(selected), 4L)
  expect_setequal(selected$method_num, c("none", "pc_scores"))
  expect_true(all(selected$commensurable))

  mixed <- all_dist_method_specs(
    preset = c("gower", "custom"), method_cat = "matching",
    method_num = "none", commensurable = TRUE
  )
  expect_equal(nrow(mixed), 2L)
  expect_setequal(mixed$preset, c("gower", "custom"))
  expect_true(is.na(mixed$commensurable[mixed$preset == "gower"]))

  unscaled <- all_dist_method_specs(method_cat = "matching", commensurable = FALSE)
  expect_setequal(unscaled$method_num, c("none", "std", "robust", "range", "pc_scores"))
  expect_equal(nrow(all_dist_method_specs(method_cat = character())), 0L)
  expect_equal(nrow(all_dist_method_specs(commensurable = logical())), 0L)
})

test_that("specification selection rejects invalid or silently ignored filters", {
  expect_error(all_dist_method_specs(preset = "unknown"), "`preset`")
  expect_error(all_dist_method_specs(preset = NA_character_), "`preset`")
  expect_error(all_dist_method_specs(preset = TRUE), "`preset`")
  expect_error(all_dist_method_specs(method_num = "unknown"), "`method_num`")
  expect_error(all_dist_method_specs(method_cat = NA_character_), "`method_cat`")
  expect_error(all_dist_method_specs(commensurable = NA), "`commensurable`")
  expect_error(all_dist_method_specs(commensurable = 1), "`commensurable`")
  expect_error(all_dist_method_specs(preset = "all", commensurable = TRUE),
               "Component filters apply to custom rows")
})

test_that("explicit method lists preserve candidates, labels, and defaults", {
  variants <- list(
    Gower = list(preset = "gower"),
    Default = list(),
    Raw = list(method_cat = "matching", commensurable = FALSE),
    Range = list(method_num = "range", method_cat = "matching"),
    Duplicate = list(method_num = "range", method_cat = "matching")
  )
  specs <- all_dist_method_specs(methods = variants)
  expect_identical(names(specs), c("preset", "method_cat", "method_num", "commensurable", "label"))
  expect_identical(specs$label, names(variants))
  expect_equal(nrow(specs), length(variants))
  expect_true(all(is.na(specs[1, c("method_cat", "method_num", "commensurable")])))
  expect_identical(specs$method_cat[-1], c("tvd", "matching", "matching", "matching"))
  expect_identical(specs$method_num[-1], c("none", "std", "range", "range"))
  expect_identical(specs$commensurable[-1], c(TRUE, FALSE, TRUE, TRUE))
  nulls <- all_dist_method_specs(methods = list(Default = list(
    preset = NULL, method_num = NULL, method_cat = NULL, commensurable = NULL
  )))
  expect_identical(nulls, specs[2, ])
  expect_equal(nrow(all_dist_method_specs(methods = list())), 0L)
  expect_identical(names(all_dist_method_specs(methods = list())), names(specs))
})

test_that("explicit method lists retain numerical-block settings", {
  specs <- all_dist_method_specs(methods = list(
    Preset = list(preset = "u_dep_bw"),
    Block = list(method_num = "pc_scores", block_comm = TRUE),
    Component = list(method_num = "pc_scores", block_comm = FALSE)
  ))
  expect_identical(specs$block_comm, c(FALSE, TRUE, FALSE))
  expect_identical(specs$preset, c("u_dep_bw", "custom", "custom"))
  expect_error(all_dist_method_specs(methods = list(Bad = list(block_comm = TRUE))),
               "requires method_num")
  expect_error(all_dist_method_specs(methods = list(Bad = list(
    method_num = "pc_scores", block_comm = TRUE, commensurable = FALSE
  ))), "requires method_num")
})

test_that("explicit method lists reject ambiguity and silently ignored arguments", {
  expect_error(all_dist_method_specs(methods = "gower"), "specification lists")
  expect_error(all_dist_method_specs(methods = setNames(list(list(), list()), c("A", "A"))), "unique names")
  expect_error(all_dist_method_specs(methods = data.frame(a = 1)), "specification lists")
  for (entry in list("gower", list("gower"), list(preset = "gower", preset = "hl"))) {
    expect_error(all_dist_method_specs(methods = list(Bad = entry)), "named list")
  }
  for (entry in list(list(ncomp = 2), list(response = "species"), list(label = "A"))) {
    expect_error(all_dist_method_specs(methods = list(Bad = entry)), "unsupported argument")
  }
  for (entry in list(list(preset = "all"), list(preset = NA_character_),
                    list(method_num = c("std", "range")), list(method_cat = "unknown"),
                    list(commensurable = NA), list(commensurable = 1),
                    list(block_comm = c(TRUE, FALSE)))) {
    expect_error(all_dist_method_specs(methods = list(Bad = entry)), "Invalid `methods` entry")
  }
  expect_error(all_dist_method_specs(methods = list(Gower = list(
    preset = "gower", method_num = "none"
  ))), "cannot be combined with component")
  for (args in list(list(preset = "all"), list(method_num = "std"),
                   list(method_cat = "tvd"), list(commensurable = TRUE))) {
    expect_error(do.call(all_dist_method_specs, c(list(methods = list(A = list())), args)),
                 "cannot be combined with grid")
  }
})

test_that("explicit lists accept omitted and partial names", {
  variants <- list(
    `My distance` = list(method_cat = "matching", method_num = "none", commensurable = TRUE),
    list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
    list(preset = "gower")
  )
  specs <- all_dist_method_specs(methods = variants)
  expect_identical(specs$label, c("My distance", "custom_1", "gower"))
  expect_identical(specs$preset, c("custom", "custom", "gower"))
  expect_identical(specs$method_num, c("none", "robust", NA_character_))
  expect_identical(specs$commensurable, c(TRUE, FALSE, NA))
  unnamed <- all_dist_method_specs(methods = unname(variants))
  expect_identical(unnamed$label, c("custom_1", "custom_2", "gower"))
  expect_identical(unnamed[setdiff(names(unnamed), "label")], specs[setdiff(names(specs), "label")])
  blank <- all_dist_method_specs(methods = setNames(list(list(), list(), list()),
                                                   c(NA_character_, "", "  ")))
  expect_identical(blank$label, c("custom_1", "custom_2", "custom_3"))
  expect_identical(names(variants), c("My distance", "", ""))
  expect_error(all_dist_method_specs(methods = list(list(method_cat = "unknown"))),
               "Invalid `methods` entry #1", fixed = TRUE)
})

test_that("generated labels reserve all supplied names without changing them", {
  variants <- list(list(), list(preset = "gower"), list(preset = "gower"),
                   list(), list(), list())
  names(variants) <- c("", "", "", "custom_1", "gower", "gower_2")
  specs <- all_dist_method_specs(methods = variants)
  expect_identical(specs$label, c("custom_2", "gower_3", "gower_4",
                                 "custom_1", "gower", "gower_2"))
  expect_false(anyDuplicated(specs$label) > 0)
  repeated <- all_dist_method_specs(methods = list(list(preset = "gower"), list(preset = "gower")))
  expect_identical(repeated$label, c("gower", "gower_2"))
  expect_identical(specs, all_dist_method_specs(methods = variants))
})

test_that("mixed-list labels reach benchmark summaries and plots", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7),
                      a = factor(c("a", "a", "b", "b")),
                      b = factor(c("x", "x", "y", "y")))
  variants <- list(
    `My distance` = list(method_cat = "matching", method_num = "none", commensurable = TRUE),
    list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
    list(preset = "gower")
  )
  specs <- all_dist_method_specs(methods = variants)
  benchmark <- benchmark_mdist(train, specs = specs)
  expect_true(all(benchmark$ok))
  expect_identical(attr(benchmark, "method_labels"), specs$label)
  for (i in seq_along(variants)) {
    direct <- do.call(mdist, c(list(x = train), variants[[i]]))
    expect_equal(benchmark$result[[i]]$distance, direct$distance)
  }
  output <- capture.output(pairwise <- summary(benchmark, metric = "mad"))
  for (label in specs$label) expect_true(any(grepl(label, output, fixed = TRUE)))
  expect_setequal(c(pairwise$method_1, pairwise$method_2), specs$label)
  plot <- ggplot2::autoplot(benchmark)
  expect_identical(levels(plot$data$x_method), utils::tail(specs$label, -1L))
  expect_identical(levels(plot$data$y_method), rev(utils::head(specs$label, -1L)))
})

test_that("explicit specifications reproduce direct mdist and benchmark labels", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7),
                      a = factor(c("a", "a", "b", "b")),
                      b = factor(c("x", "x", "y", "y")))
  variants <- list(
    Gower = list(preset = "gower"),
    Default = list(),
    Raw = list(method_cat = "matching", commensurable = FALSE),
    Range = list(method_cat = "matching", method_num = "range"),
    Block = list(method_num = "pc_scores", block_comm = TRUE)
  )
  specs <- all_dist_method_specs(methods = variants)
  benchmark <- benchmark_mdist(train, specs = specs)
  expect_true(all(benchmark$ok))
  expect_identical(attr(benchmark, "method_labels"), names(variants))
  for (i in seq_along(variants)) {
    direct <- do.call(mdist, c(list(x = train), variants[[i]]))
    expect_equal(benchmark$result[[i]]$distance, direct$distance)
  }
  comparison <- compare_lovo_mdist(train, methods = variants[c(1, 3)])
  expect_setequal(unique(comparison$results$method), specs$label[c(1, 3)])
})

test_that("affine representatives remain equivalent with fitted training means", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7))
  test <- data.frame(z = c(1, 100), w = c(3, -100))
  for (new_data in list(NULL, test)) {
    standard <- mdist(train, new_data = new_data, method_num = "std")
    robust <- mdist(train, new_data = new_data, method_num = "robust")
    none <- mdist(train, new_data = new_data, method_num = "none")
    expect_equal(standard$distance, robust$distance)
    expect_equal(standard$distance, none$distance)
  }
})

test_that("mdist chooses numerical defaults according to commensurability", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7))
  test <- data.frame(z = c(1, 100), w = c(3, -100))
  expect_null(formals(mdist)$method_num)
  for (new_data in list(NULL, test)) {
    weighted <- mdist(train, new_data = new_data)
    expect_identical(weighted$params$method_num, "none")
    expect_identical(weighted$distance,
                     mdist(train, new_data = new_data, method_num = "none")$distance)
    raw <- mdist(train, new_data = new_data, commensurable = FALSE)
    expect_identical(raw$params$method_num, "std")
    expect_identical(raw$distance,
                     mdist(train, new_data = new_data, commensurable = FALSE,
                           method_num = "std")$distance)
    for (method in c("std", "robust", "range", "pc_scores")) {
      expect_identical(mdist(train, new_data = new_data,
                             method_num = method)$params$method_num, method)
    }
  }
  range <- mdist(train, new_data = test, method_num = "range")
  none <- mdist(train, new_data = test, method_num = "none")
  expect_false(isTRUE(all.equal(range$distance, none$distance)))
  constant <- mdist(data.frame(z = 1:4, constant = 3))
  expect_true(all(is.finite(as.matrix(constant$distance))))
})

test_that("preset defaults remove only redundant scaling", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7),
                       a = factor(c("a", "a", "b", "b")),
                       b = factor(c("x", "y", "y", "x")))
  for (preset in c("u_indep", "u_mix")) {
    expected_cat <- if (preset == "u_indep") "matching" else "tvd"
    for (new_data in list(NULL, train[1:2, ])) {
      result <- mdist(train, new_data = new_data, preset = preset)
      old <- mdist(train, new_data = new_data, method_num = "std",
                    method_cat = expected_cat)
      expect_identical(result$params$method_num, "none")
      expect_equal(result$distance, old$distance, tolerance = 1e-12)
    }
  }
  numeric <- train[, 1:2]
  for (preset in c("euclidean", "hl")) {
    expect_identical(mdist(numeric, preset = preset)$params$method_num, "std")
  }
  expect_identical(mdist(numeric, preset = "euclidean", method_num = "none")$
                     params$method_num, "none")
  expect_identical(mdist(numeric, preset = "gower")$params$method_num, "range")
  for (preset in c("u_dep", "u_dep_bw")) {
    expect_identical(mdist(numeric, preset = preset)$params$method_num, "pc_scores")
  }
})

test_that("recipes use the same commensurable preset defaults", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7))
  for (preset in c("u_indep", "u_mix", "euclidean", "hl")) {
    rec <- recipes::recipe(~ ., data = train) |>
      step_mdist(recipes::all_predictors(), preset = preset) |>
      recipes::prep(training = train)
    expected <- if (preset %in% c("u_indep", "u_mix")) "none" else "std"
    expect_identical(rec$steps[[1]]$method_num, expected)
    expect_equal(unname(as.matrix(recipes::bake(rec, new_data = train[1:2, ]))),
                 unname(as.matrix(mdist(train, new_data = train[1:2, ],
                                        preset = preset)$distance)))
  }
  grid <- all_dist_method_specs(commensurable = TRUE)
  expect_setequal(grid$method_num, c("none", "pc_scores"))
  expect_equal(nrow(all_dist_method_specs()), 413L)
})
