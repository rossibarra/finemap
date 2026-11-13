# Shared approved nonlinear least-squares fit.
fit_class <- function(raw, category) {
  d <- data.frame(r = raw$recombination_rate * 1e8, pi = raw[[paste0("pi_", category)]])
  d <- d[is.finite(d$pi), ]
  stopifnot(nrow(d) > 2, all(d$r > 0), length(unique(d$r)) >= 2)
  # pi = theta0_hat * exp(-u_hat/r), unweighted nonlinear least squares.
  # The fitted asymptote is free; the dotted reference is fixed at nominal 4Nmu.
  objective <- function(p) sum((1000 * d$pi - exp(p[1]) * exp(-exp(p[2]) / d$r))^2)
  candidates <- lapply(c(.01, .1, 1, 5, 10, 50, 100, 500), function(u)
    optim(log(c(20, u)), objective, method = "L-BFGS-B",
          lower = log(c(1e-6, 1e-8)), upper = log(c(1000, 1e6)),
          control = list(maxit = 2000, factr = 1e5)))
  candidates <- Filter(function(x) x$convergence == 0 && is.finite(x$value), candidates)
  if (!length(candidates)) stop("No converged fit for ", category)
  best <- candidates[[which.min(vapply(candidates, function(x) x$value, numeric(1)))]]
  theta_hat <- exp(best$par[1]) / 1000
  u_hat <- exp(best$par[2])
  fitted <- theta_hat * exp(-u_hat / d$r)
  grid <- data.frame(r = 10^seq(log10(min(d$r)), log10(max(d$r)), length.out = 500))
  grid$pi <- theta_hat * exp(-u_hat / grid$r)
  list(data = d, grid = grid, optimizer = best,
       summary = data.frame(class = category, n_windows = nrow(d), theta0_hat = theta_hat,
         u_hat_cM_per_Mb = u_hat, R2 = 1 - sum((d$pi-fitted)^2)/sum((d$pi-mean(d$pi))^2)))
}
