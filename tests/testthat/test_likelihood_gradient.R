testthat::test_that("winner and survivor scores cover every distribution", {
  cases <- list(lognormal = c(-.6, .41), normal = c(-.05, .5),
                gamma = c(.87, 2), exgauss = c(.35, .25, .11),
                LBA = c(1.5, .4, .6, .75), RDM = c(1.5, .4, .6, .75))
  for (kind in names(cases)) {
    model <- race_spec() |>
      add_accumulator("A", kind) |> add_accumulator("B", kind) |>
      add_outcome("A", "A") |> add_outcome("B", "B") |>
      test_separate_all_parameters() |> finalize_model()
    ctx <- make_context(model)
    data <- prepare_data(model, data.frame(trials = 1:3, R = c("A", "B", "A"),
                                           rt = c(.25, .55, 1.3)))
    p <- setNames(c(cases[[kind]], .11, cases[[kind]], .13), par_names(model))
    value <- function(x) log_likelihood(ctx, data, build_param_matrix(model, x, 3), sum = FALSE)
    result <- log_likelihood_gradient(ctx, data, build_param_matrix(model, p, 3), sum = FALSE)
    fd <- vapply(names(p), function(name) {
      h <- 1e-6 * (names(p) == name)
      (value(p + h) - value(p - h)) / 2e-6
    }, numeric(3))
    testthat::expect_identical(result$log_likelihood, value(p))
    testthat::expect_equal(result$gradient, fd, tolerance = 1e-6, info = kind)
  }
})

testthat::test_that("a moving gamma convolution differentiates both support limits", {
  model <- race_spec() |>
    add_accumulator("X", "gamma") |>
    add_accumulator("Y", "gamma", onset = after("X")) |>
    add_outcome("Y", "Y") |> finalize_model()
  t <- c(.05, .3, 1)
  data <- prepare_data(model, data.frame(trials = 1:3, R = "Y", rt = t + .2))
  p <- build_param_matrix(model, c(shape = .1, rate = 2, t0 = .1), 3)
  g <- log_likelihood_gradient(make_context(model), data, p, sum = FALSE)$gradient
  expected <- cbind(shape = 2 * (log(2 * t) - digamma(.2)), rate = .1 - t,
                    t0 = 2 * (2 + .8 / t))
  testthat::expect_equal(g, expected, tolerance = 1e-7)
})

testthat::test_that("censoring at tied onsets keeps both delay derivatives", {
  model <- race_spec() |>
    add_accumulator("X", "gamma") |> add_accumulator("Y", "RDM") |>
    add_outcome("X", "X") |> add_outcome("Y", "Y") |>
    test_separate_all_parameters() |> finalize_model()
  data <- prepare_data(model, data.frame(trials = 1, R = "X", rt = NA_real_,
                                         LC = .6, missingness = 1L))
  p <- build_param_matrix(model, c(X.shape = .02, X.rate = 1, X.t0 = .1,
                                   Y.v = 1, Y.B = 1, Y.A = 0, Y.s = 1, Y.t0 = .1))
  g <- log_likelihood_gradient(make_context(model), data, p)$gradient

  # Delaying the loser adds the overlap of the two densities. Delaying
  # both clocks moves the censoring limit by the same amount.
  fy <- function(t) dnorm((1 - t) / sqrt(t)) / t^1.5
  sy <- 1 - integrate(fy, 0, .5, rel.tol = 1e-10)$value
  mass <- pgamma(.5, .02) - integrate(function(t) fy(t) * (pgamma(.5, .02) - pgamma(t, .02)),
                                      0, .5, rel.tol = 1e-10)$value
  dy <- integrate(function(t) fy(t) * dgamma(t, .02), 0, .5, rel.tol = 1e-10)$value
  testthat::expect_equal(g[["Y.t0"]], dy / mass, tolerance = 1e-7)
  testthat::expect_equal(g[["X.t0"]], -(dy + dgamma(.5, .02) * sy) / mass, tolerance = 1e-7)
})

testthat::test_that("compressed trials preserve shared, cell and masked scores", {
  model <- race_spec() |>
    add_accumulator("A", "lognormal") |> add_accumulator("B", "lognormal") |>
    add_trigger("q", c("A", "B")) |>
    add_outcome("A", "A") |> add_outcome("B", "B") |> finalize_model()
  ctx <- make_context(model)
  x <- data.frame(trials = 1:4, R = c("A", "B", "A", "B"), rt = c(.3, .5, .3, .05))
  d <- prepare_data(model, x, compress = TRUE)
  p <- build_param_matrix(model, c(m = -1, s = .3, t0 = .1, q = .2), 3)
  g <- log_likelihood_gradient(ctx, d, p, sum = FALSE)
  testthat::expect_equal(g$gradient[, "q"], c(-1.25, -1.25, -1.25, 0))
  testthat::expect_equal(log_likelihood_gradient(ctx, d, p)$gradient, colSums(g$gradient))
  cells <- log_likelihood_gradient(ctx, d, p, by = "cell")$gradient
  testthat::expect_equal(sum(cells[, "p1"]), sum(g$gradient[, "m"]))
  testthat::expect_equal(sum(cells[, "q"]), -3.75)
  masked <- log_likelihood_gradient(ctx, d, p, ok = c(TRUE, FALSE, TRUE))
  testthat::expect_equal(masked$gradient, 2 * g$gradient[1, ])
})

testthat::test_that("latent mixture weights include the reference component", {
  model <- latent_sampled_mixture_spec()
  ctx <- make_context(model)
  data <- prepare_data(model, data.frame(trials = 1, R = "Target", rt = .3))
  params <- function(w) build_param_matrix(model, latent_sampled_mixture_params(w))
  value <- function(w) log_likelihood(ctx, data, params(w))
  g <- log_likelihood_gradient(ctx, data, params(.2))$gradient
  testthat::expect_equal(g[["p.fast"]], (value(.20001) - value(.19999)) / 2e-5)
})
