#!/usr/bin/env Rscript
# Synonymous diversity vs distance from the TSS, diffuse vs Mimulus recombination.
# Columns: selection strength. Rows: genes in gene-dense (30-40 genes/Mb) and
# gene-sparse (4-18 genes/Mb) Mb bins. Each replicate is first averaged over the
# genes in a row; curves are GAMs over replicate means with 95% bands from
# resampling replicates.
# Input: syn_gene_profile/completed from slim_syn_gene_profile_farm.sh.
# Usage: Rscript --vanilla scripts/plot_slim_syn_gene_profile.R COMPLETED_DIR OUTPUT_PREFIX
suppressMessages(library(mgcv))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[1]; prefix <- args[2]
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)

STRENGTHS <- c(weak = '3x weaker selection', same = 'Original selection', strong = '3x stronger selection')
MAPS <- c(diffuse = '#3A7CA5', mimulus = '#B44B40')
CLASSES <- list(dense = c(30, 40), sparse = c(4, 8, 18))
CLASS_LABEL <- c(dense = 'Gene-dense Mb (30-40 genes)', sparse = 'Gene-sparse Mb (4-18 genes)')
THETA <- 0.02; GRID <- '#E1E0D9'; INK <- '#52514E'; NBOOT <- 500

read_condition <- function(condition) {
  files <- list.files(file.path(root, condition), pattern = '_syn_gene_profile.tsv.gz$', full.names = TRUE)
  if (!length(files)) return(NULL)
  d <- do.call(rbind, lapply(files, read.delim))
  d$class <- ifelse(d$genes_in_Mb %in% CLASSES$dense, 'dense', 'sparse')
  d$distance_kb <- (d$distance_start + d$distance_end) / 2000
  aggregate(pi_synonymous ~ condition + replicate + class + distance_kb, d, mean)
}
conditions <- as.vector(outer(names(STRENGTHS), names(MAPS), paste, sep = '_'))
data <- Filter(Negate(is.null), setNames(lapply(conditions, read_condition), conditions))
stopifnot(length(data) > 0)
# Draw only selection strengths with both maps present (allows partial results).
STRENGTHS <- STRENGTHS[sapply(names(STRENGTHS), function(x) all(paste(x, names(MAPS), sep = '_') %in% names(data)))]
stopifnot(length(STRENGTHS) > 0)
counts <- sapply(data, function(d) length(unique(d$replicate)))
cat('Replicates per condition:\n'); print(counts)

set.seed(20261111)
grid <- data.frame(distance_kb = seq(.05, 4.95, length.out = 200))
fit_curve <- function(d) {
  fit <- function(x) as.numeric(predict(gam(pi_synonymous ~ s(distance_kb, bs = 'cr', k = 10),
                                             data = x, method = 'REML'), grid))
  reps <- unique(d$replicate)
  boot <- replicate(NBOOT, fit(do.call(rbind, lapply(sample(reps, replace = TRUE),
                                                      function(r) d[d$replicate == r, ]))))
  data.frame(grid, fit = fit(d), lower = apply(boot, 1, quantile, .025),
             upper = apply(boot, 1, quantile, .975))
}
curves <- list()
for (cond in names(data)) for (cl in names(CLASSES)) {
  d <- data[[cond]][data[[cond]]$class == cl, ]
  if (length(unique(d$replicate)) >= 2) curves[[paste(cond, cl)]] <- cbind(condition = cond, class = cl, fit_curve(d))
}
ylim <- range(THETA, unlist(lapply(curves, function(x) c(x$lower, x$upper))),
              unlist(lapply(data, function(d) d$pi_synonymous)))
ylim <- ylim + c(-1, 1) * diff(ylim) * .05

draw <- function() {
  par(mfrow = c(2, length(STRENGTHS)), mar = c(3.2, 4.6, 2.4, .8), oma = c(3.4, 2.6, 3.6, .5),
      mgp = c(3.2, .6, 0), las = 1, tcl = -.3, cex = .9)
  for (cl in names(CLASSES)) for (s in names(STRENGTHS)) {
    plot(NA, xlim = c(0, 5), ylim = ylim, xaxs = 'i', axes = FALSE, xlab = '',
         ylab = if (s == names(STRENGTHS)[1]) expression(pi[syn]) else '')
    abline(h = axTicks(2), col = GRID, lwd = .7)
    abline(h = THETA, lty = 3, col = INK)
    for (m in names(MAPS)) {
      cond <- paste(s, m, sep = '_')
      if (!is.null(data[[cond]])) {
        d <- data[[cond]][data[[cond]]$class == cl, ]
        points(d$distance_kb, d$pi_synonymous, pch = 16, cex = .4, col = adjustcolor(MAPS[m], .25))
      }
      cv <- curves[[paste(cond, cl)]]
      if (is.null(cv)) next
      polygon(c(cv$distance_kb, rev(cv$distance_kb)), c(cv$lower, rev(cv$upper)),
              col = adjustcolor(MAPS[m], .2), border = NA)
      lines(cv$distance_kb, cv$fit, col = MAPS[m], lwd = 2.2)
    }
    axis(1, at = 0:5, labels = c('TSS', 1:4, 'TES'), lwd = .7)
    axis(2, lwd = 0, lwd.ticks = .7)
    if (cl == 'dense') title(STRENGTHS[s], cex.main = 1.05)
    if (s == names(STRENGTHS)[1]) mtext(CLASS_LABEL[cl], side = 2, line = 5.2, las = 0, font = 2, cex = .85)
  }
  mtext('Synonymous diversity along genes: diffuse vs Mimulus recombination', side = 3, outer = TRUE,
        line = 1.9, cex = 1.15, font = 2)
  mtext(sprintf('Replicates per condition: %s. 5 kb genes, 100 bp bins; dotted line: neutral theta = %.2f',
                paste(unique(range(counts)), collapse = '-'), THETA), side = 3, outer = TRUE, line = .5, cex = .8, col = INK)
  mtext('Distance from TSS (kb)', side = 1, outer = TRUE, line = .9, cex = .9)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = 0:1, ylim = 0:1, axes = FALSE, xlab = '', ylab = '')
  labels <- c('diffuse map', 'Mimulus map', 'points: replicate means; curves: GAM with 95% replicate-bootstrap band')
  legend('bottom', labels, col = c(MAPS, NA), lwd = c(2.2, 2.2, NA), horiz = TRUE, bty = 'n',
         cex = .85, inset = .005, text.width = strwidth(labels, cex = .85))
}

W <- 2 + 3.4 * length(STRENGTHS)
pdf(paste0(prefix, '.pdf'), width = W, height = 7.5, useDingbats = FALSE); draw(); invisible(dev.off())
png(paste0(prefix, '.png'), width = round(W * 220), height = 1650, res = 220, type = 'quartz'); draw(); invisible(dev.off())
write.table(do.call(rbind, curves), paste0(prefix, '_curves.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
cat('Wrote', prefix, '\n')
