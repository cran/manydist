test_that("indicator scaling uses the training frequencies and each factor's own q", {
  train <- data.frame(
    g = factor(rep(c("A", "B", "C"), c(6, 3, 1)), levels = c("C", "A", "B")),
    h = factor(rep(c("x", "y"), c(8, 2)))
  )
  rows <- c(10, 7, 1, 7)
  test <- train[rows, ]
  test$g <- factor(as.character(test$g))
  for (method in c("st_dev", "cat_dis", "mca")) {
    parts <- lapply(train, function(g) {
      q <- nlevels(g)
      p <- as.numeric(prop.table(table(g)))[g]
      sd <- sqrt(p * (1 - p))
      mismatch <- outer(g, g, "!=")
      switch(method,
        st_dev = mismatch * outer(1 / sd, 1 / sd, "+") / sqrt(q),
        cat_dis = mismatch / (q * outer(sd, sd)),
        mca = mismatch / (q * sqrt(outer(p, p)))
      )
    })
    distance <- function(...) {
      unname(as.matrix(mdist(train, method_cat = method, ...)$distance))
    }
    raw <- Reduce("+", parts)
    weighted <- Reduce("+", lapply(parts, function(d) d / mean(d)))
    expect_equal(distance(commensurable = FALSE), raw, info = method)
    expect_equal(distance(), weighted, info = method)
    expect_equal(distance(new_data = test), weighted[rows, ], info = method)
    expect_equal(distance(new_data = test, comm_eps = 10), raw[rows, ] / 10,
                 info = method)
  }
})

test_that("training-constant factors add zero, including when scoring a new category", {
  train <- data.frame(
    fixed = factor(rep("a", 6), levels = c("a", "b")),
    g = factor(c("A", "A", "B", "A", "B", "C"))
  )
  test <- train[c(6, 1), ]
  test$fixed[1] <- "b"
  for (method in c("none", "HL", "HLeucl", "st_dev", "cat_dis", "mca", "matching")) {
    distance <- function(x, ...) {
      unname(as.matrix(mdist(x, method_cat = method, ...)$distance))
    }
    expect_equal(distance(train), distance(train["g"]), info = method)
    expect_equal(distance(train, new_data = test, comm_eps = 2),
                 distance(train["g"], new_data = test["g"], comm_eps = 2),
                 info = method)
    expect_equal(distance(train["fixed"]), matrix(0, 6, 6), info = method)
    expect_equal(distance(train["fixed"], new_data = test["fixed"],
                          commensurable = FALSE), matrix(0, 2, 6), info = method)
  }
  expect_warning(fit <- mdist(train), "Switching to 'matching'")
  expect_equal(fit$distance, mdist(train["g"], method_cat = "matching")$distance)
  rec <- recipes::recipe(~ ., data = train) |>
    step_mdist(recipes::all_predictors(), method_cat = "st_dev", commensurable = TRUE) |>
    recipes::prep(training = train)
  baked <- recipes::bake(rec, new_data = test)
  expected <- mdist(train["g"], method_cat = "st_dev", new_data = test["g"])
  expect_equal(unname(as.matrix(baked[, grep("^dist_", names(baked))])),
               unname(as.matrix(expected$distance)))
})
