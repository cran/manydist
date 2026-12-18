test_that("MCA retains frequency-dependent mismatch costs after weighting", {
  train <- data.frame(g = factor(rep(c("A", "B", "C"), c(6, 3, 1))))
  p <- c(A = 0.6, B = 0.3, C = 0.1)
  delta <- 1 / (length(p) * sqrt(outer(p, p)))
  diag(delta) <- 0
  labels <- as.character(train$g)
  raw <- unname(delta[labels, labels])
  expected <- raw / mean(raw)
  distance <- function(...) {
    unname(as.matrix(mdist(train, method_cat = "mca", ...)$distance))
  }

  expect_equal(distance(commensurable = FALSE), raw)
  expect_equal(distance(), expected)
  expect_equal(distance(comm_eps = 2), raw / 2)
  expect_equal(distance(new_data = train[10, , drop = FALSE]),
               expected[10, , drop = FALSE])
  expect_equal(distance(new_data = train[c(10, 7), , drop = FALSE], comm_eps = 2),
               raw[c(10, 7), ] / 2)

  # Frequencies belong to labels, even if the test factor is ordered differently.
  rows <- c(10, 7, 1)
  test <- train[rows, , drop = FALSE]
  train$g <- factor(train$g, levels = c("C", "B", "A"))
  expect_equal(distance(), expected)
  expect_equal(distance(new_data = test), expected[rows, ])
  expect_equal(distance(new_data = test, commensurable = FALSE), raw[rows, ])
})

test_that("MCA scales each variable separately using only training frequencies", {
  train <- data.frame(
    g = factor(rep(c("A", "B", "C"), c(6, 3, 1))),
    h = factor(rep(c("x", "y"), c(8, 2)))
  )
  expected <- Reduce(`+`, lapply(train, function(x) {
    p <- as.numeric(prop.table(table(x)))[x]
    d <- outer(x, x, "!=") / (nlevels(x) * sqrt(outer(p, p)))
    d / mean(d)
  }))
  fit <- mdist(train, method_cat = "mca")
  expect_equal(unname(as.matrix(fit$distance)), expected)
  expect_equal(mean(as.matrix(fit$distance)), 2)

  rows <- c(10, 7, 10, 1)
  test <- train[rows, ]
  direct <- mdist(train, new_data = test, method_cat = "mca")
  expect_equal(unname(as.matrix(direct$distance)), expected[rows, ])
  rec <- recipes::recipe(~ ., data = train) |>
    step_mdist(recipes::all_predictors(), method_cat = "mca", commensurable = TRUE) |>
    recipes::prep(training = train)
  baked <- recipes::bake(rec, new_data = test)
  expect_equal(unname(as.matrix(baked[, grep("^dist_", names(baked))])), expected[rows, ])
})
