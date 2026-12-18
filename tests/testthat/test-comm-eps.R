test_that("a lower bound caps weights without changing the default", {
  x <- data.frame(g = factor(c(rep("common", 99), "rare")))
  d <- function(...) as.matrix(mdist(x, preset = "u_indep", ...)$distance)
  raw <- d()
  expect_identical(raw, d(comm_eps = NULL))
  expect_identical(raw, d(comm_eps = 0.01))
  expect_equal(raw[1, 100], 1 / 0.0198)
  capped <- d(comm_eps = 0.05)
  expect_equal(capped[1, 100], 20)
  expect_equal(mean(capped), 0.0198 / 0.05)

  constant <- data.frame(z = rep(2, 4))
  expect_equal(mean(as.matrix(mdist(constant, comm_eps = 0.5)$distance)), 0)
  test <- data.frame(z = 3)
  expect_equal(as.numeric(mdist(constant, new_data = test)$distance), rep(1, 4))
  expect_equal(as.numeric(mdist(constant, new_data = test, comm_eps = 0.5)$distance),
               rep(2, 4))
})

test_that("the bound is applied per variable on training data before aggregation", {
  train <- data.frame(z = c(0, 0, 0, 0.01), w = c(0, 1, 2, 3),
                      g = factor(c("a", "a", "a", "b")))
  test <- train[c(1, 4), ]
  test$z <- c(1, 1000)
  expected <- function(x) {
    abs(outer(x$z, train$z, "-")) / 0.5 +
      abs(outer(x$w, train$w, "-")) / 1.25 +
      outer(x$g, train$g, "!=") / 0.5
  }
  fit <- mdist(train, preset = "u_indep", comm_eps = 0.5)
  expect_equal(unname(as.matrix(fit$distance)), expected(train))
  expect_equal(fit$params$comm_eps, 0.5)
  expect_output(print(fit), "minimum mean dissimilarity: 0.5")
  expect_output(summary(fit), "Minimum mean dissimilarity")

  rec <- recipes::recipe(~ ., data = train) |>
    step_mdist(recipes::all_predictors(), preset = "u_indep", comm_eps = 0.5) |>
    recipes::prep(training = train)
  for (x in list(test, test[1, , drop = FALSE])) {
    d <- mdist(train, new_data = x, preset = "u_indep", comm_eps = 0.5)
    expect_equal(unname(as.matrix(d$distance)), expected(x))
    baked <- recipes::bake(rec, new_data = x)
    expect_equal(unname(as.matrix(baked[, grep("^dist_", names(baked))])), expected(x))
  }
})

test_that("positive bounds operate after preprocessing, not on a shared PC block", {
  train <- data.frame(z = c(0, 2, 8, 10), w = c(1, 5, 2, 7))
  scaled <- mdist(train, method_num = "std", comm_eps = 10)
  expect_equal(as.numeric(scaled$distance),
               as.numeric(stats::dist(scale(train), method = "manhattan")) / 10)
  scores <- stats::prcomp(train, scale. = TRUE)$x
  pc <- mdist(train, method_num = "pc_scores", comm_eps = 10)
  expect_equal(as.numeric(pc$distance),
               as.numeric(stats::dist(scores, method = "manhattan")) / 10)
  block <- mdist(train, method_num = "pc_scores", block_comm = TRUE)
  train$g <- factor(c("a", "a", "a", "b"))
  mixed <- mdist(train, method_num = "pc_scores", block_comm = TRUE,
                 method_cat = "matching", comm_eps = 10)
  expect_equal(unname(as.matrix(mixed$distance)),
               unname(as.matrix(block$distance)) + outer(train$g, train$g, "!=") / 10)
})

test_that("indicator and profile dissimilarities use the same floor on new data", {
  train <- data.frame(g = factor(c("a", "a", "a", "b")),
                      h = factor(c("x", "x", "y", "y")))
  for (method in list("matching", "tvd", "none", "st_dev", "HL", "cat_dis",
                      "HLeucl", "mca", c("matching", "tvd"))) {
    capped <- mdist(train, method_cat = method, comm_eps = 50)
    new <- mdist(train, new_data = train[1:2, ], method_cat = method, comm_eps = 50)
    expect_equal(unname(as.matrix(new$distance)),
                 unname(as.matrix(capped$distance)[1:2, ]), info = paste(method, collapse = ","))
    # Test the same variable-wise construction at two binding bounds. Some
    # methods change how they aggregate categories when commensurable = FALSE.
    tighter <- mdist(train, method_cat = method, comm_eps = 100)
    expect_equal(as.numeric(tighter$distance), as.numeric(capped$distance) / 2,
                 info = paste(method, collapse = ","))
    expect_true(any(as.numeric(tighter$distance) > 0))
  }
})

test_that("bounds are optional in benchmark specifications and validated", {
  x <- data.frame(z = c(0, 0, 0, 0.01), w = c(0, 1, 2, 3))
  for (value in list(0, -1, NA_real_, Inf, NaN, "1", TRUE, c(1, 2), matrix(1))) {
    expect_error(mdist(x, comm_eps = value), "comm_eps")
  }
  expect_warning(g <- mdist(x, preset = "gower", comm_eps = 1), "comm_eps.*ignored")
  expect_null(g$params$comm_eps)
  expect_identical(g$distance, mdist(x, preset = "gower")$distance)
  specs <- all_dist_method_specs(methods = list(
    Default = list(), Capped = list(comm_eps = 0.1),
    Preset = list(preset = "u_indep", comm_eps = 0.2)
  ))
  expect_equal(specs$comm_eps, c(NA, 0.1, 0.2))
  result <- benchmark_mdist(x, specs = specs)
  expect_true(all(result$ok))
  expect_identical(result$result[[1]]$distance, mdist(x)$distance)
  expect_identical(result$result[[2]]$distance, mdist(x, comm_eps = 0.1)$distance)
  expect_identical(result$result[[3]]$distance,
                   mdist(x, preset = "u_indep", comm_eps = 0.2)$distance)
})
