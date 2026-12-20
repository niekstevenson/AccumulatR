joint_source_density <- function(spec, data) {
  model <- finalize_model(spec)
  exp(log_likelihood(make_context(model), prepare_data(model, data),
    build_param_matrix(model, c(shape = 1, rate = 1, t0 = 0), nrow(data)),
    sum = FALSE, min_ll = -Inf))
}

testthat::test_that("hidden onsets remain shared across ranked observations", {
  spec <- race_spec(n_outcomes = 3) |> add_accumulator("G", "gamma")
  for (id in c("A", "B", "C")) {
    spec <- spec |> add_accumulator(id, "gamma", onset = after("G")) |>
      add_outcome(id, id)
  }
  a <- c(0.2, 0.7, 1.1)
  b <- a + 0.3
  c <- b + 0.2
  one <- data.frame(R = "A", rt = a)
  two <- data.frame(one, R2 = "B", rt2 = b)
  three <- data.frame(two, R3 = "C", rt3 = c)
  testthat::expect_equal(as.numeric(joint_source_density(spec, one)),
    exp(-3 * a) * expm1(2 * a) / 2, tolerance = 1e-7)
  testthat::expect_equal(as.numeric(joint_source_density(spec, two)),
    exp(-a - 2 * b) * expm1(2 * a) / 2, tolerance = 1e-7)
  testthat::expect_equal(as.numeric(joint_source_density(spec, three)),
    exp(-a - b - c) * expm1(2 * a) / 2, tolerance = 1e-7)
})

testthat::test_that("pool onsets retain their conditional release atoms", {
  base <- race_spec(n_outcomes = 2) |>
    add_accumulator("A", "gamma") |> add_accumulator("B", "gamma")
  a <- c(0.2, 0.7, 1.1)
  c <- a + 0.4
  for (k in 1:2) {
    spec <- base |> add_pool("P", c("A", "B"), k = k) |>
      add_accumulator("C", "gamma", onset = after("P"))
    marginal <- spec |> add_outcome("C", "C")
    marginal$observation$n_outcomes <- 1L
    testthat::expect_equal(as.numeric(joint_source_density(marginal, data.frame(R = "C", rt = 1))),
      if (k == 1) 2 * (exp(-1) - exp(-2)) else 2 * exp(-2), tolerance = 1e-7)
    joint <- spec |> add_outcome("A", "A") |> add_outcome("C", "C")
    expected <- if (k == 1) exp(-a - c) * (1 + a) else
      exp(-a) * (-expm1(-a) * exp(-(c - a)) + (c - a) * exp(-c))
    testthat::expect_equal(as.numeric(joint_source_density(joint,
      data.frame(R = "A", rt = a, R2 = "C", rt2 = c))), expected, tolerance = 1e-7)
  }
})


testthat::test_that("nested pools count a shared release once", {
  for (k in 1:2) {
    spec <- race_spec() |> add_accumulator("A", "gamma") |>
      add_accumulator("B", "gamma") |> add_pool("P", c("A", "B"), k = k) |>
      add_pool("Q", c("A", "P"), k = k) |> add_outcome("Q", "Q")
    t <- c(0.2, 0.7, 1.1)
    expected <- if (k == 1) 2 * exp(-2 * t) else 2 * exp(-t) * -expm1(-t)
    testthat::expect_equal(as.numeric(joint_source_density(spec, data.frame(R = "Q", rt = t))),
      expected, tolerance = 1e-7)
  }
})


testthat::test_that("shared latent completions can precede time zero", {
  spec <- race_spec(n_outcomes = 2) |> add_accumulator("G", "gamma", onset = -0.5) |>
    add_accumulator("A", "gamma", onset = after("G")) |>
    add_accumulator("B", "gamma", onset = after("G")) |>
    add_outcome("A", "A") |> add_outcome("B", "B")
  a <- c(0.2, 0.7, 1.1)
  b <- a + 0.3
  expected <- exp(-a - b - 0.5) * (exp(a) - exp(-0.5))
  model <- finalize_model(spec)
  data <- prepare_data(model, data.frame(trials = 1:3, R = "A", rt = a, R2 = "B", rt2 = b))
  params <- build_param_matrix(model, c(shape = 1, rate = 1, t0 = 0), 3)
  score <- log_likelihood_gradient(make_context(model), data, params, sum = FALSE, by = "cell")
  testthat::expect_equal(exp(score$log_likelihood), expected, tolerance = 1e-7)
  inv <- 1 / expm1(a + 0.5)
  testthat::expect_equal(score$gradient[, "t0"], as.vector(rbind(1 - inv, -inv, 1)),
    tolerance = 1e-6)
})

testthat::test_that("ranked choices retain their guards across motor stages", {
  spec <- race_spec(n_outcomes = 2)
  for (i in 1:2) {
    a <- paste0("A", i); b <- paste0("B", i); p <- paste0("P", i); m <- paste0("M", i)
    spec <- spec |> add_accumulator(a, "gamma") |> add_accumulator(b, "gamma") |>
      add_pool(p, c(a, b), k = 1) |> add_accumulator(m, "gamma", onset = after(p)) |>
      add_outcome(a, all_of(m, inhibit(a, b))) |> add_outcome(b, all_of(m, inhibit(b, a)))
  }
  a <- c(0.2, 0.7, 40)
  b <- a + 0.3
  expected <- exp(-a - b) * -expm1(-a) * -expm1(-b)
  density <- joint_source_density(spec, data.frame(R = "A1", rt = a, R2 = "B2", rt2 = b))
  testthat::expect_equal(log(as.numeric(density)), log(expected), tolerance = 1e-6)
  testthat::expect_equal(as.numeric(joint_source_density(spec,
    data.frame(R = "A1", rt = a[1:2]))),
    exp(-2 * a[1:2]) * -expm1(-a[1:2]) * (2 - exp(-a[1:2])), tolerance = 1e-6)
})

testthat::test_that("guarded kth releases preserve shared onsets and parallel children", {
  a <- c(0.2, 0.7)
  b <- a + 0.3
  onset <- -0.2
  for (k in 1:3) {
    spec <- race_spec(n_outcomes = 2) |> add_accumulator("G", "gamma", onset = onset)
    for (id in c("A", "B", "C")) spec <- add_accumulator(spec, id, "gamma", onset = after("G"))
    spec <- spec |> add_pool("P", c("A", "B", "C"), k = k)
    first <- if (k == 1) inhibit("A", "B") else inhibit("B", "A")
    second <- if (k == 3) inhibit("C", "A") else inhibit("A", "C")
    for (id in c("M", "N")) spec <- spec |>
      add_accumulator(id, "gamma", onset = after("P")) |>
      add_outcome(id, all_of(id, first, second))
    expected <- vapply(seq_along(a), function(i) {
      exp(-b[i] + onset) * integrate(function(d) {
        -expm1(-(a[i] - onset - d)) * exp(-(3 - k) * d) * (-expm1(-d))^(k - 1)
      }, 0, a[i] - onset, rel.tol = 1e-10)$value
    }, numeric(1))
    testthat::expect_equal(as.numeric(joint_source_density(spec,
      data.frame(R = "M", rt = a, R2 = "N", rt2 = b))), expected, tolerance = 1e-7)
  }
})

testthat::test_that("a concentrated latent completion retains its probability mass", {
  model <- race_spec() |>
    add_accumulator("X", "exgauss") |>
    add_accumulator("Y", "gamma") |>
    add_accumulator("Z", "gamma") |>
    add_outcome("R", all_of("Y", inhibit("X", by = "Z"))) |>
    finalize_model()
  t <- seq(.5, .9, length.out = 12)
  pars <- c(mu = .26, sigma = .002104202, tau = .003690557, shape = 1, rate = .001, t0 = 0)
  obs <- log_likelihood(make_context(model),
    prepare_data(model, data.frame(trials = seq_along(t), R = "R", rt = t)),
    build_param_matrix(model, pars, length(t)), sum = FALSE)
  # Both tails beyond [0,t] are negligible. E[exp(-rate * X)] is analytic.
  expected <- with(as.list(pars), log(rate) - rate * (t + mu) +
    (rate * sigma)^2 / 2 - log1p(rate * tau))
  testthat::expect_equal(as.numeric(obs), expected, tolerance = 1e-8)
})

testthat::test_that("summing independent gamma times preserves both endpoint singularities", {
  model <- race_spec() |>
    add_accumulator("X", "gamma") |>
    add_accumulator("Y", "gamma", onset = after("X")) |>
    add_outcome("Y", "Y") |>
    finalize_model()
  t <- c(.05, .3, 1)
  data <- prepare_data(model, data.frame(trials = seq_along(t), R = "Y", rt = t))
  pars <- build_param_matrix(model, c(shape = .1, rate = 1, t0 = 0), length(t))
  testthat::expect_equal(as.numeric(log_likelihood(make_context(model), data, pars, sum = FALSE)),
                        dgamma(t, .2, log = TRUE), tolerance = 1e-8)
})
