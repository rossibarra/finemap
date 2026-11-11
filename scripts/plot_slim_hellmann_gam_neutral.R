#!/usr/bin/env Rscript
# Run with Rscript --vanilla to avoid user-specific editor startup hooks.
suppressPackageStartupMessages(library(mgcv))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
folder <- args[[1]]
prefix <- file.path(folder, "broad_map_hellmann_bgs_gam_neutral")
outputs <- paste0(prefix, c(".png", ".pdf", "_fits.tsv", "_predictions.tsv", "_models.rds"))
if (any(file.exists(outputs))) stop("Refusing to overwrite existing outputs")
raw <- do.call(rbind, lapply(1:10, function(i) {
  d <- read.delim(file.path(folder, sprintf("replicate_%02d.tsv", i)))
  stopifnot(nrow(d) == 1000, all(d$scenario == "broad"), all(d$replicate == i))
  d
}))
classes <- c("synonymous", "intergenic", "nonsynonymous")
models <- list()
summaries <- list()
predictions <- list()
for (category in classes) {
  d <- data.frame(r = raw$recombination_rate * 1e8,
                  pi = raw[[paste0("pi_", category)]], replicate = raw$replicate)
  d <- d[is.finite(d$pi), ]
  d$log_r <- log10(d$r)
  stopifnot(length(unique(round(d$log_r, 8))) == 5)
  # Hellmann et al. (2008), background selection: pi = pi_inf * exp(-u/r).
  # Multiple starts; log parameters enforce positivity. Scaling pi improves
  # numerical conditioning without changing the least-squares solution.
  objective <- function(p) sum((1000 * d$pi - exp(p[1]) * exp(-exp(p[2]) / d$r))^2)
  candidates <- lapply(c(.01, .1, 1, 5, 10, 50, 100, 500), function(u) {
    optim(log(c(20, u)), objective, method = "L-BFGS-B",
          lower = log(c(1e-6, 1e-8)), upper = log(c(1000, 1e6)),
          control = list(maxit = 2000, factr = 1e5))
  })
  candidates <- Filter(function(x) x$convergence == 0 && is.finite(x$value), candidates)
  stopifnot(length(candidates) > 0)
  fit <- candidates[[which.min(vapply(candidates, function(x) x$value, numeric(1)))]]
  pi_inf <- exp(fit$par[1]) / 1000
  u <- exp(fit$par[2])
  bgs_fitted <- pi_inf * exp(-u / d$r)
  smooth <- gam(pi ~ s(log_r, k = 4, bs = "tp"), data = d, family = gaussian(), method = "REML")
  grid <- data.frame(r = 10^seq(min(d$log_r), max(d$log_r), length.out = 500))
  grid$log_r <- log10(grid$r)
  grid$bgs <- pi_inf * exp(-u / grid$r)
  grid$gam <- as.numeric(predict(smooth, newdata = grid, type = "response"))
  grid$class <- category
  r_squared <- function(fitted) 1 - sum((d$pi - fitted)^2) / sum((d$pi - mean(d$pi))^2)
  summaries[[category]] <- data.frame(class = category, n_windows = nrow(d),
    pi_inf = pi_inf, u_cM_per_Mb = u, bgs_R2 = r_squared(bgs_fitted),
    gam_R2 = r_squared(fitted(smooth)), gam_smooth_edf = sum(smooth$edf) - 1)
  predictions[[category]] <- grid
  models[[category]] <- list(data = d, bgs = fit, gam = smooth, grid = grid)
}
summary_table <- do.call(rbind, summaries)
prediction_table <- do.call(rbind, predictions)
draw <- function() {
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1), oma = c(3.5, 0, 3.2, 0),
      mgp = c(2.7, .8, 0), las = 1, cex = .9)
  yrange <- range(0, unlist(lapply(models, function(m) c(m$data$pi, m$grid$gam))))
  for (category in classes) {
    m <- models[[category]]
    d <- m$data
    plot(d$r, d$pi, log = "x", ylim = yrange, type = "n", bty = "l",
         main = paste0(toupper(substr(category, 1, 1)), substring(category, 2)),
         xlab = "Recombination rate (cM/Mb)",
         ylab = if (category == "synonymous") expression(pi~"per class opportunity") else "")
    abline(h = axTicks(2), col = "#EEEEEE", lwd = .6)
    abline(h = 0.02, col = "#444444", lwd = 1.6, lty = 3)
    points(d$r, d$pi, pch = 16, cex = .45, col = adjustcolor("#607F96", alpha.f = .10))
    lines(m$grid$r, m$grid$bgs, col = "#C54032", lwd = 2.2)
    lines(m$grid$r, m$grid$gam, col = "#196FA6", lwd = 2.2, lty = 2)
    s <- summaries[[category]]
    legend("topleft", legend = c(sprintf("BGS R² = %.3f", s$bgs_R2),
                                sprintf("GAM R² = %.3f", s$gam_R2)), bty = "n", cex = .85)
  }
  mtext("Broad map: Hellmann background-selection model and GAM", side = 3, outer = TRUE, line = 1.3, cex = 1.25)
  mtext("10 replicates pooled; points are individual 10 kb windows", side = 3, outer = TRUE, line = -.1, cex = .9)
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA)
  plot.new()
  legend("bottom", inset = .015, horiz = TRUE, bty = "n", lwd = 2.2,
         col = c("#C54032", "#196FA6", "#444444"), lty = c(1, 2, 3),
         legend = c("Hellmann BGS", "GAM: s(log10 r), k = 4, REML", "Neutral reference: 4Nmu = 0.02"), cex = .95)
}
png(outputs[1], width = 2800, height = 1050, res = 220,
    type = if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo")
draw()
dev.off()
pdf(outputs[2], width = 12.73, height = 4.77, useDingbats = FALSE)
draw()
dev.off()
write.table(summary_table, outputs[3], sep = "\t", quote = FALSE, row.names = FALSE)
write.table(prediction_table, outputs[4], sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(models = models, session = sessionInfo(),
             note = "Descriptive pooled fits; no independent-window inference or confidence intervals."), outputs[5])
print(summary_table)
