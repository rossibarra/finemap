#!/usr/bin/env Rscript
# Cartoon of the Mimulus recombination model: (A) meta-gene crossover profile,
# (B) local rate along the simulated chromosome with gene positions, (C) zooms
# into a gene-dense and a gene-sparse region. Reads a slim_mimulus.py design.
# Usage: Rscript --vanilla scripts/plot_slim_mimulus_cartoon.R DESIGN_DIR OUTPUT_PREFIX
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[1]; prefix <- args[2]
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)

REC <- '#B44B40'; GENE <- '#253F58'; BROAD <- '#898781'; GRID <- '#E1E0D9'; INK <- '#52514E'
prof <- read.table(file.path(root, 'mimulus_profile.tsv'), header = TRUE, sep = '\t')
g <- read.table(file.path(root, 'same_mimulus', 'genes.bed'))
r <- read.table(file.path(root, 'same_mimulus', 'recombination.bed'))
params <- jsonlite::fromJSON(file.path(root, 'same_mimulus', 'parameters.json'))
src <- params$source_design
b <- read.table(file.path(src, 'same_broad', 'recombination.bed'))
stopifnot(nrow(g) == 200, all(r$V3 > 0))
cmmb <- function(x) log10(x * 1e8)   # per-bp rate -> log10 cM/Mb

step <- function(x0, x1, y, ...) lines(as.vector(rbind(x0, x1)), rep(y, each = 2), ...)
gene_track <- function(starts, ends, y, h, xl) {
  segments(xl[1], y, xl[2], y, col = '#9BA4AC', lwd = 1)
  rect(starts, y - h, ends, y + h, col = GENE, border = GENE, lwd = .6)
}

draw <- function() {
  layout(matrix(c(1, 1, 2, 2, 3, 4), 3, byrow = TRUE), heights = c(1.05, 1, 1))
  par(mar = c(4.2, 5.6, 3.2, 1.5), mgp = c(2.6, .6, 0), las = 1, tcl = -.3, cex = 1)

  # (A) meta-gene profile on a 5 kb simulated gene
  up <- prof[prof$region == 'upstream', ]; dn <- prof[prof$region == 'downstream', ]
  bd <- prof[prof$region == 'body_decile', ]
  x0 <- c(up$from, bd$from * 500, 5000 + dn$from) / 1000
  x1 <- c(up$to, bd$to * 500, 5000 + dn$to) / 1000
  m <- c(up$multiplier, bd$multiplier, dn$multiplier)
  xl <- c(-4, 9)
  plot(NA, xlim = xl, ylim = c(-5, 27), xaxs = 'i', yaxs = 'i', axes = FALSE, xlab = '', ylab = '')
  abline(h = seq(0, 25, 5), col = GRID, lwd = .7)
  abline(h = 1, col = BROAD, lty = 2)
  polygon(c(xl[1], rbind(x0, x1), xl[2], xl[2], xl[1]),
          c(1, rep(m, each = 2), 1, 0, 0), col = adjustcolor(REC, .18), border = NA)
  lines(c(xl[1], rbind(x0, x1), xl[2]), c(1, rep(m, each = 2), 1), col = REC, lwd = 2)
  axis(2, at = seq(0, 25, 5), lwd = 0, lwd.ticks = .7)
  mtext('Crossover rate\n(x background)', side = 2, line = 2.6, las = 0, cex = .85)
  gene_track(0, 5, -2.6, .9, xl)
  arrows(0, -2.6 + .9, 0, -0.3, length = 0, col = GENE, lwd = 1.5)
  arrows(0, -0.3, .7, -0.3, length = .07, col = GENE, lwd = 1.5)
  axis(1, at = c(-3, 0, 5, 8), labels = c('-3 kb', 'TSS', 'TES', '+3 kb'), pos = -4.2, lwd = .7)
  text(9 - .1, 1, 'background', adj = c(1, -.4), col = INK, cex = .8)
  text(2.5, 22, 'gene body: 10 scaled bins', col = INK, cex = .85)
  title('A   Crossovers around a generic gene', adj = 0, cex.main = 1.15)
  mtext('Shaped to mimic the Mimulus crossover landscape; flanks in absolute distance, gene body scaled',
        side = 3, line = .2, adj = 0, cex = .75, col = INK)

  # (B) whole chromosome
  ylb <- c(-1.6, 4.6)
  plot(NA, xlim = c(0, 10), ylim = ylb, xaxs = 'i', yaxs = 'i', axes = FALSE, xlab = '', ylab = '')
  abline(v = 0:10, h = 0:4, col = GRID, lwd = .7)
  step(b$V1 / 1e6, b$V2 / 1e6, cmmb(b$V3), col = BROAD, lwd = 1.6, lty = 2)
  step(r$V1 / 1e6, r$V2 / 1e6, cmmb(r$V3), col = REC, lwd = .7)
  gene_track(g$V1 / 1e6, g$V2 / 1e6, -1.05, .25, c(0, 10))
  axis(2, at = 0:4, labels = c('1', '10', '100', '1,000', '10,000'), lwd = 0, lwd.ticks = .7)
  axis(1, at = 0:10, pos = ylb[1], lwd = .7)
  mtext('Local rate (cM/Mb, log)', side = 2, line = 3.4, las = 0, cex = .85)
  mtext('Chromosome position (Mb)', side = 1, line = 2.2, cex = .85)
  legend(5.25, 4.45, c('Mimulus map', 'diffuse map (control)', 'genes'),
         col = c(REC, BROAD, GENE), lty = c(1, 2, NA), lwd = c(2, 1.6, NA), pch = c(NA, NA, 15),
         pt.cex = 1.4, bty = 'o', box.col = NA, bg = 'white', cex = .8, horiz = TRUE,
         xjust = .5, yjust = 1)
  title('B   Recombination along the simulated chromosome', adj = 0, cex.main = 1.15)
  mtext('Each Mb keeps the broad map\'s cM; genes per Mb: 40, 30, 18, 8, 4, 4, 8, 18, 30, 40',
        side = 3, line = .2, adj = 0, cex = .75, col = INK)
  for (z in list(list(c(0, .2), 'C'), list(c(4.05, 4.45), 'D'))) {
    rect(z[[1]][1], ylb[1], z[[1]][2], 4.3, border = INK, lwd = .8)
    text(mean(z[[1]]), 4.3, z[[2]], pos = 3, offset = .2, font = 2, cex = .85, col = INK, xpd = NA)
  }

  # (C) zooms, shared y-axis
  zooms <- list(list(c(0, .2), 'C   Gene-dense region (0-0.2 Mb, 40 genes/Mb)'),
                list(c(4.05, 4.45), 'D   Gene-sparse region (4.05-4.45 Mb, 4 genes/Mb)'))
  for (z in zooms) {
    xr <- z[[1]]
    plot(NA, xlim = xr * 1000, ylim = ylb, xaxs = 'i', yaxs = 'i', axes = FALSE, xlab = '', ylab = '')
    abline(h = 0:4, col = GRID, lwd = .7)
    keep <- r$V2 / 1e6 > xr[1] & r$V1 / 1e6 < xr[2]
    kb <- b$V2 / 1e6 > xr[1] & b$V1 / 1e6 < xr[2]
    step(pmax(b$V1[kb] / 1e3, xr[1] * 1e3), pmin(b$V2[kb] / 1e3, xr[2] * 1e3), cmmb(b$V3[kb]),
         col = BROAD, lwd = 1.6, lty = 2)
    step(pmax(r$V1[keep] / 1e3, xr[1] * 1e3), pmin(r$V2[keep] / 1e3, xr[2] * 1e3),
         cmmb(r$V3[keep]), col = REC, lwd = 1.2)
    gk <- g$V2 / 1e6 > xr[1] & g$V1 / 1e6 < xr[2]
    gene_track(g$V1[gk] / 1e3, g$V2[gk] / 1e3, -1.05, .25, xr * 1000)
    axis(2, at = 0:4, labels = c('1', '10', '100', '1,000', '10,000'), lwd = 0, lwd.ticks = .7)
    axis(1, pos = ylb[1], lwd = .7)
    mtext('Local rate (cM/Mb, log)', side = 2, line = 3.4, las = 0, cex = .85)
    mtext('Position (kb)', side = 1, line = 2.2, cex = .85)
    title(z[[2]], adj = 0, cex.main = 1.05)
  }
}

pdf(paste0(prefix, '.pdf'), width = 12, height = 11, useDingbats = FALSE)
draw(); dev.off()
png(paste0(prefix, '.png'), width = 2640, height = 2420, res = 220, type = 'quartz')
draw(); dev.off()
