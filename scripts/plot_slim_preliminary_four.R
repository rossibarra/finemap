#!/usr/bin/env Rscript
# Preliminary figure: four completed replicates (2-5) per scenario. Requires only base R.
# Rscript --vanilla scripts/plot_slim_preliminary_four.R INPUT_ROOT NEW_OUTPUT_DIR [both|broad|hotspots]
# INPUT_ROOT contains broad/ and hotspots/; for one scenario, a flat input directory also works.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 3) stop("Supply INPUT_ROOT NEW_OUTPUT_DIR [both|broad|hotspots]")
root <- args[1]
out <- args[2]
choice <- if (length(args) == 3) args[3] else "both"
stopifnot(choice %in% c("both", "broad", "hotspots"))
scenarios <- if (choice == "both") c("broad", "hotspots") else choice
if (file.exists(out)) stop("Output directory must be new; existing figures are never overwritten")

style <- list(
  theta0 = .02, classes = c("synonymous", "intergenic", "nonsynonymous"),
  titles = c(broad = "Diffuse recombination", hotspots = "Gene-associated recombination"),
  subtitles = c(broad = "no gene density/recombination correlation | preliminary: 4 replicates",
                hotspots = "positive gene density/recombination correlation | preliminary: 4 replicates"),
  point_color = "#607F96", point_alpha = .10, point_cex = .45,
  fit_color = "#C54032", fit_width = 2.2,
  reference_color = "#444444", reference_width = 1.6, reference_lty = 3,
  png_width = 2800, png_height = 1050, dpi = 220,
  pdf_width = 12.73, pdf_height = 4.77
)

all_data <- lapply(scenarios, function(scenario) {
  folder <- file.path(root, scenario)
  if (!dir.exists(folder) && length(scenarios) == 1) folder <- root
  do.call(rbind, lapply(2:5, function(i) {
    d <- read.delim(file.path(folder, sprintf("replicate_%02d.tsv", i)))
    stopifnot(nrow(d) == 1000, all(d$scenario == scenario), all(d$replicate == i))
    d
  }))
})
names(all_data) <- scenarios
yrange <- range(0, style$theta0, unlist(lapply(all_data, function(d)
  unlist(d[paste0("pi_", style$classes)]))), na.rm = TRUE)
xrange <- range(unlist(lapply(all_data, function(d) d$recombination_rate * 1e8)))
stopifnot(all(is.finite(xrange)), min(xrange) > 0)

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

dir.create(out, recursive = TRUE)
for (scenario in scenarios) {
  models <- lapply(style$classes, function(category) fit_class(all_data[[scenario]], category))
  names(models) <- style$classes
  draw <- function() {
    par(mfrow = c(1,3), mar = c(4.5,4.5,3,1), oma = c(3.5,0,3.2,0),
        mgp = c(2.7,.8,0), las = 1, cex = .9)
    for (category in style$classes) {
      m <- models[[category]]
      plot(m$data$r, m$data$pi, log = "x", xlim = xrange, ylim = yrange, type = "n", bty = "l",
           main = paste0(toupper(substr(category,1,1)),substring(category,2)),
           xlab = "Recombination rate (cM/Mb)",
           ylab = if (category == "synonymous") expression(pi~"per class opportunity") else "")
      abline(h = axTicks(2), col = "#EEEEEE", lwd = .6)
      points(m$data$r, m$data$pi, pch = 16, cex = style$point_cex,
             col = adjustcolor(style$point_color, alpha.f = style$point_alpha))
      abline(h = style$theta0, col = style$reference_color,
             lwd = style$reference_width, lty = style$reference_lty)
      lines(m$grid$r, m$grid$pi, col = style$fit_color, lwd = style$fit_width)
      legend("topleft", legend = sprintf("R² = %.3f",m$summary$R2), bty = "n", cex = .85)
    }
    mtext(style$titles[[scenario]], side = 3, outer = TRUE, line = 1.3, cex = 1.25)
    mtext(style$subtitles[[scenario]], side = 3, outer = TRUE, line = -.1, cex = .9)
    par(fig = c(0,1,0,1), new = TRUE, mar = c(0,0,0,0), oma = c(0,0,0,0), xpd = NA)
    plot.new()
    legend("bottom", inset = .015, horiz = TRUE, bty = "n",
           lwd = c(style$fit_width,style$reference_width),
           col = c(style$fit_color,style$reference_color), lty = c(1,style$reference_lty),
           legend = expression(hat(pi)(r)==hat(theta)[0]*e^{-hat(u)/r}, theta[0]==4*N*mu~"="~0.02),
           cex = 1.05)
  }
  prefix <- file.path(out, scenario)
  png(paste0(prefix,".png"), width = style$png_width, height = style$png_height, res = style$dpi,
      type = if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo")
  draw(); dev.off()
  pdf(paste0(prefix,".pdf"), width = style$pdf_width, height = style$pdf_height, useDingbats = FALSE)
  draw(); dev.off()
  write.table(do.call(rbind,lapply(models,function(m)m$summary)), paste0(prefix,"_fits.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(list(models = models, style = style, scenario = scenario, session = sessionInfo()),
          paste0(prefix,"_models.rds"))
}
cat("Saved approved-style figures to",out,"\n")
