#!/usr/bin/env Rscript
# Diversity vs local recombination rate (10 kb windows), diffuse vs Mimulus map.
# Rows: map. Columns: selection strengths that have results for both maps.
# Curves are the shared fit pi(r) = theta_hat * exp(-u_hat / r) from slim_fit_helpers.R.
# Input: a folder of CONDITION/replicate_XX.tsv runner tables (success/factorial).
# Optional WINDOW_BP (multiple of 10 kb) merges runner windows: pi per class is
# opportunity-weighted, rate is the mean over the merged window.
# Usage: Rscript --vanilla scripts/plot_slim_pi_rec_maps.R WINDOWS_DIR OUTPUT_PREFIX [WINDOW_BP]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
root <- args[1]; prefix <- args[2]
WINDOW <- if (length(args) == 3) as.integer(args[3]) else 10000L
stopifnot(WINDOW >= 10000, WINDOW %% 10000 == 0, 1e7 %% WINDOW == 0)
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
script_dir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)))
source(file.path(script_dir, 'slim_fit_helpers.R'))

STRENGTHS <- c(weak = '3x weaker selection', same = 'Original selection', strong = '3x stronger selection')
MAPS <- c(diffuse = 'Diffuse map', mimulus = 'Mimulus map')
CLASSES <- c(synonymous = '#0072B2', intergenic = '#009E73', nonsynonymous = '#D55E00')
THETA <- 0.02; YMAX <- 0.03

read_condition <- function(condition) {
  files <- list.files(file.path(root, condition), pattern = '^replicate_[0-9]+[.]tsv$', full.names = TRUE)
  if (!length(files)) return(NULL)
  d <- do.call(rbind, lapply(files, read.delim))
  stopifnot(nrow(d) == 1000 * length(files), all(d$scenario == condition))
  if (WINDOW == 10000) return(d)
  d$block <- d$start %/% WINDOW
  out <- aggregate(cbind(recombination_rate) ~ scenario + replicate + block, d, mean)
  for (k in names(CLASSES)) {
    opp <- d[[paste0(k, '_opportunities')]]
    num <- ifelse(opp > 0, d[[paste0('pi_', k)]] * opp, 0)
    agg <- aggregate(cbind(num = num, opp = opp) ~ scenario + replicate + block, cbind(d[c('scenario', 'replicate', 'block')], num = num, opp = opp), sum)
    out[[paste0('pi_', k)]] <- ifelse(agg$opp > 0, agg$num / agg$opp, NaN)[match(paste(out$replicate, out$block), paste(agg$replicate, agg$block))]
  }
  out
}
conditions <- as.vector(outer(names(STRENGTHS), names(MAPS), paste, sep = '_'))
data <- Filter(Negate(is.null), setNames(lapply(conditions, read_condition), conditions))
STRENGTHS <- STRENGTHS[sapply(names(STRENGTHS), function(s) all(paste(s, names(MAPS), sep = '_') %in% names(data)))]
stopifnot(length(STRENGTHS) > 0)
reps <- sapply(data, function(d) length(unique(d$replicate)))
models <- lapply(data, function(d) setNames(lapply(names(CLASSES), function(k) fit_class(d, k)), names(CLASSES)))
xrange <- range(unlist(lapply(data, function(d) d$recombination_rate * 1e8)))

draw <- function() {
  par(mfrow = c(2, length(STRENGTHS)), mar = c(2.8, 4.6, 2.1, .7), oma = c(5, 3, 4, 1),
      mgp = c(3.3, .6, 0), las = 1, cex = .85)
  for (m in names(MAPS)) for (s in names(STRENGTHS)) {
    cond <- paste(s, m, sep = '_'); fits <- models[[cond]]
    plot(NA, log = 'x', xlim = xrange, ylim = c(0, YMAX), yaxs = 'i', xaxt = 'n', bty = 'l', xlab = '',
         ylab = if (s == names(STRENGTHS)[1]) expression(pi ~ 'per class opportunity') else '',
         main = if (m == names(MAPS)[1]) STRENGTHS[s] else '')
    axis(1, at = 10^(-2:4), labels = c('0.01', '0.1', '1', '10', '100', '1000', '10000'))
    abline(h = axTicks(2), col = '#EEEEEE', lwd = .6)
    for (k in c('intergenic', 'synonymous', 'nonsynonymous'))
      points(fits[[k]]$data$r, fits[[k]]$data$pi, pch = 16, cex = .42, col = adjustcolor(CLASSES[k], .10))
    abline(h = THETA, col = '#444444', lwd = 1.4, lty = 3)
    for (k in names(CLASSES)) lines(fits[[k]]$grid$r, fits[[k]]$grid$pi, col = CLASSES[k], lwd = 1.9)
    clipped <- vapply(fits, function(z) sum(z$data$pi > YMAX), integer(1))
    legend('topleft', paste0('Above ', YMAX, ' (S / I / N): ', paste(clipped, collapse = ' / ')), bty = 'n', cex = .62)
    mtext(paste(reps[cond], 'replicates'), side = 3, line = .15, adj = 1, cex = .65, col = '#555555')
  }
  mtext('Diversity vs local recombination: diffuse vs Mimulus map', side = 3, outer = TRUE, line = 2, cex = 1.2)
  mtext(sprintf('Same genes and per-Mb cM in both maps; h = 0.25; %g kb windows', WINDOW / 1000), side = 3, outer = TRUE, line = .65, cex = .9)
  mtext(MAPS, side = 2, outer = TRUE, at = c(.75, .25), line = 1.4, las = 0, font = 2, cex = .95)
  mtext('Recombination rate in window (cM/Mb)', side = 1, outer = TRUE, line = .55, cex = .95)
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA)
  plot.new()
  legend('bottom', inset = .012, horiz = TRUE, bty = 'n', cex = .82,
         col = c(CLASSES, '#444444'), lwd = c(1.9, 1.9, 1.9, 1.4), lty = c(1, 1, 1, 3),
         legend = c('Synonymous', 'Intergenic', 'Nonsynonymous', expression(theta[0] == 4 * N * mu ~ '=' ~ 0.02)))
  mtext(expression('Curves: ' * hat(pi)(r) == hat(theta)[0] * e^{-hat(u)/r}), side = 1, line = -2.6, cex = .75)
}
W <- 2.5 + 4.2 * length(STRENGTHS)
png(paste0(prefix, '.png'), width = round(W * 220), height = 2000, res = 220, type = 'quartz'); draw(); invisible(dev.off())
pdf(paste0(prefix, '.pdf'), width = W, height = 9.1, useDingbats = FALSE); draw(); invisible(dev.off())
fits <- do.call(rbind, lapply(names(models), function(c) do.call(rbind, lapply(names(CLASSES), function(k)
  cbind(condition = c, models[[c]][[k]]$summary)))))
write.table(fits, paste0(prefix, '_fits.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
print(fits)
