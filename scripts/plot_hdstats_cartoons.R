#!/usr/bin/env Rscript

# Cartoon hypnodensities for HDSTATS slide decks.
#
# Usage:
#   Rscript scripts/plot_hdstats_cartoons.R [output-directory]
#
# Produces one slide-ready PDF per topic (and a matching PNG when the optional
# Poppler utility `pdftoppm` is available). These are deliberately synthetic,
# two-state (W/S) examples: the quantities are calculated with the same core
# definitions used by pops/hdstats.cpp, while keeping the pictures easy to
# talk through.  The mix page also includes an N2/N3 example.

out_dir <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(out_dir)) out_dir[[1]] else "hdstats-cartoons"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cols <- c(W = "#E68613", S = "#167AC6", N2 = "#3AAA35", N3 = "#7B3FB2")
ink <- "#202124"
muted <- "#70757A"
grid_col <- "#E5E7EB"
accent <- "#C62828"

epoch <- 1:60

clip01 <- function(x) pmax(0, pmin(1, x))
blend <- function(a, b, n) seq(a, b, length.out = n)

# A compact data frame representing a W/S hypnodensity.
ws <- function(w, label = "") {
  stopifnot(length(w) > 1)
  data.frame(epoch = seq_along(w), W = clip01(w), S = clip01(1 - w), label = label)
}

# These reproduce the HDSTATS per-sample definitions for a probability matrix.
hd_values <- function(p, lag = 8) {
  p <- as.matrix(p)
  entropy <- -rowSums(ifelse(p > 0, p * log(p), 0))
  sorted <- t(apply(p, 1, sort, decreasing = TRUE))
  conf <- sorted[, 1]
  margin <- sorted[, 1] - sorted[, 2]
  ps <- c(0, rowSums(abs(p[-1, , drop = FALSE] - p[-nrow(p), , drop = FALSE])) / 2)
  ps_lag <- rep(0, nrow(p))
  if (nrow(p) > lag) {
    ps_lag[(lag + 1):nrow(p)] <- rowSums(abs(p[(lag + 1):nrow(p), , drop = FALSE] -
                                            p[1:(nrow(p) - lag), , drop = FALSE])) / 2
  }
  list(H = entropy, CONF = conf, MG = margin, PS = ps, PS_LAG = ps_lag)
}

metrics <- function(d, lag = 8, conf_th = .80) {
  z <- hd_values(d[, c("W", "S")], lag)
  c(H = mean(z$H), H_P90 = unname(quantile(z$H, .90)),
    CONF = mean(z$CONF), FRAC_LOW_CONF = mean(z$CONF < conf_th), MG = mean(z$MG),
    PS = mean(z$PS), PS_P90 = unname(quantile(z$PS, .90)), PS_LAG = mean(z$PS_LAG),
    CORR_H_PS = if (sd(z$H) == 0 || sd(z$PS) == 0) NA_real_ else cor(z$H, z$PS))
}

clean_panel <- function(xlab = "epoch", ylab = "posterior probability") {
  plot(NA, xlim = c(1, 60), ylim = c(0, 1), xlab = xlab, ylab = ylab,
       axes = FALSE, bty = "n")
  axis(1, at = c(1, 20, 40, 60), labels = c(1, 20, 40, 60), col = muted,
       col.axis = muted, cex.axis = .8, tck = -.02)
  axis(2, at = c(0, .5, 1), labels = c("0", ".5", "1"), las = 1, col = muted,
       col.axis = muted, cex.axis = .8, tck = -.02)
  abline(h = c(0, .5, 1), col = grid_col, lwd = 1)
}

draw_hd <- function(d, main, show_legend = FALSE, lwd = 3) {
  clean_panel()
  lines(d$epoch, d$W, col = cols[["W"]], lwd = lwd)
  lines(d$epoch, d$S, col = cols[["S"]], lwd = lwd)
  title(main, line = .6, cex.main = 1.05, font.main = 2, col.main = ink)
  if (show_legend) legend("topright", names(cols)[1:2], col = cols[1:2], lwd = lwd,
                          bty = "n", cex = .85)
}

draw_signal <- function(x, main, col = accent, ylim = range(c(0, x), finite = TRUE),
                        ylab = "derived signal", vline = NULL) {
  plot(seq_along(x), x, type = "n", xlim = c(1, 60), ylim = ylim, xlab = "epoch",
       ylab = ylab, axes = FALSE, bty = "n")
  axis(1, at = c(1, 20, 40, 60), labels = c(1, 20, 40, 60), col = muted,
       col.axis = muted, cex.axis = .8, tck = -.02)
  axis(2, las = 1, col = muted, col.axis = muted, cex.axis = .8, tck = -.02)
  abline(h = pretty(ylim), col = grid_col, lwd = 1)
  if (!is.null(vline)) abline(v = vline, lty = 2, col = muted)
  lines(seq_along(x), x, col = col, lwd = 3)
  title(main, line = .6, cex.main = 1.05, font.main = 2, col.main = ink)
}

metric_tag <- function(x, digits = 2) {
  if (is.na(x)) "not defined" else formatC(x, digits = digits, format = "f")
}

open_page <- function(stem, width = 12, height = 7) {
  pdf(file.path(out_dir, paste0(stem, ".pdf")), width = width, height = height,
      family = "Helvetica", pointsize = 11)
}

close_page <- function() dev.off()

page_title <- function(text) {
  mtext(text, outer = TRUE, line = .4, cex = 1.25, font = 2, col = ink)
}

# Synthetic trajectories ----------------------------------------------------
stable <- ws(rep(.94, 60), "settled")
mixed <- ws(rep(.53, 60), "mixed")
gradual <- ws(c(rep(.94, 20), blend(.94, .06, 22), rep(.06, 18)), "gradual transition")
abrupt <- ws(c(rep(.94, 29), rep(.06, 31)), "abrupt transition")
jitter <- ws(clip01(c(rep(.94, 16), .5 + .34 * sin(seq(0, 8 * pi, length.out = 28)), rep(.06, 16))),
             "jitter")

# 01. Mixedness -------------------------------------------------------------
open_page("01_mixedness_entropy_confidence_margin")
par(mfrow = c(3, 3), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
for (d in list(stable, mixed)) {
  m <- metrics(d)
  draw_hd(d, paste0(if (identical(d$label[1], "settled")) "LOW H / high CONF, MG" else "HIGH H / low CONF, MG"),
          show_legend = identical(d$label[1], "settled"))
  text(30, .16, paste0("H ", metric_tag(m["H"]), "   CONF ", metric_tag(m["CONF"]),
                       "   MG ", metric_tag(m["MG"])), col = ink, cex = .9)
}
plot.new()
text(.5, .62, "Mixedness", cex = 1.5, font = 2, col = ink)
text(.5, .38, "same posterior at every epoch", cex = .9, col = muted)
for (d in list(stable, mixed)) {
  z <- hd_values(d[, c("W", "S")])
  draw_signal(z$H, if (identical(d$label[1], "settled")) "entropy H: low" else "entropy H: high",
              col = "#6A3D9A", ylim = c(0, log(2)), ylab = "H (nats)")
}
for (d in list(stable, mixed)) {
  z <- hd_values(d[, c("W", "S")])
  draw_signal(z$CONF, if (identical(d$label[1], "settled")) "confidence CONF: high" else "confidence CONF: low",
              col = "#2C7FB8", ylim = c(.45, 1), ylab = "CONF")
}
for (d in list(stable, mixed)) {
  z <- hd_values(d[, c("W", "S")])
  draw_signal(z$MG, if (identical(d$label[1], "settled")) "margin MG: high" else "margin MG: low",
              col = "#238B45", ylim = c(0, 1), ylab = "MG")
}
page_title("HDSTATS mixedness: H, H_P90, CONF, FRAC_LOW_CONF, MG")
close_page()

# 02. Instability -----------------------------------------------------------
slow_drift <- ws(c(rep(.94, 10), blend(.94, .06, 40), rep(.06, 10)), "slow drift")
open_page("02_instability_ps_and_lag")
par(mfrow = c(2, 3), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
for (d in list(gradual, jitter, slow_drift)) {
  z <- hd_values(d[, c("W", "S")])
  title0 <- switch(d$label[1], "gradual transition" = "LOW PS: smooth change",
                   "jitter" = "HIGH PS: epoch-to-epoch motion", "slow drift" = "LOW PS, HIGH PS_LAG")
  draw_hd(d, title0, show_legend = identical(d$label[1], "gradual transition"))
  text(30, .16, paste0("PS ", metric_tag(mean(z$PS)), "   PS_LAG ", metric_tag(mean(z$PS_LAG))), cex = .9)
}
for (d in list(gradual, jitter, slow_drift)) {
  z <- hd_values(d[, c("W", "S")])
  draw_signal(z$PS, "PS = 1-step probability shift", col = accent, ylim = c(0, 1), ylab = "PS")
}
page_title("HDSTATS instability: PS, PS_P90, PS_LAG")
close_page()

# 03. H–PS relationship -----------------------------------------------------
# Both cartoons contain a mixed period.  In the first it is also moving; in
# the second it is a flat, mixed plateau while motion occurs separately.
linked <- ws(c(rep(.94, 13), .5 + .28 * sin(seq(0, 7 * pi, length.out = 34)), rep(.06, 13)), "linked")
dissociated <- ws(c(rep(.94, 10), rep(.5, 20), .94, .06, .94, .06, .94, .06, rep(.06, 24)), "dissociated")
open_page("03_entropy_probability_shift_correlation")
par(mfrow = c(2, 2), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
for (d in list(linked, dissociated)) {
  z <- hd_values(d[, c("W", "S")])
  r <- cor(z$H, z$PS)
  draw_hd(d, if (d$label[1] == "linked") "positive H–PS association" else "H and PS dissociated",
          show_legend = d$label[1] == "linked")
  text(30, .16, paste0("CORR_H_PS = ", metric_tag(r)), cex = 1, font = 2)
  plot(z$H, z$PS, pch = 16, cex = .8, col = adjustcolor(accent, .72), xlab = "entropy H",
       ylab = "PS", bty = "n", main = if (d$label[1] == "linked") "high H tends to move" else "not necessarily together",
       cex.main = 1.05, font.main = 2, col.main = ink)
  abline(lm(z$PS ~ z$H), col = ink, lwd = 2)
  grid(col = grid_col)
}
page_title("HDSTATS association: CORR_H_PS")
close_page()

# 04. Stable, unstable, bouts ----------------------------------------------
many_bouts <- ws(c(rep(.94, 12), blend(.94, .06, 8), rep(.06, 12), blend(.06, .94, 8), rep(.94, 20)), "two bouts")
open_page("04_stable_unstable_and_bouts")
par(mfrow = c(2, 2), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
draw_hd(stable, "HIGH PCT_STABLE: a settled bout", show_legend = TRUE)
rect(1, -.03, 60, .08, col = adjustcolor("#2E7D32", .35), border = NA)
text(30, .03, "stable", cex = .85, font = 2)
draw_hd(jitter, "LOW PCT_STABLE: no sustained core")
rect(1, -.03, 60, .08, col = adjustcolor(accent, .28), border = NA)
text(30, .03, "unstable", cex = .85, font = 2)
draw_hd(many_bouts, "BOUT_TRANS: two settled states", show_legend = TRUE)
rect(1, -.03, 16, .08, col = adjustcolor("#2E7D32", .35), border = NA)
rect(25, -.03, 36, .08, col = adjustcolor("#2E7D32", .35), border = NA)
rect(45, -.03, 60, .08, col = adjustcolor("#2E7D32", .35), border = NA)
abline(v = c(20, 40), lty = 2, col = accent, lwd = 2)
text(c(20, 40), .16, "bout\ntransition", cex = .72, col = accent)
plot.new()
text(.5, .65, "Stable / unstable contrasts", cex = 1.25, font = 2, col = ink)
text(.5, .43, "H_RATIO_UN_ST  •  CONF_DIFF_UN_ST  •  PS_RATIO_UN_ST", cex = .92, col = muted)
text(.5, .24, "BOUT_TRANS_N / DENS / DUR / PEAK_H / MIN_CONF / TOT_PS", cex = .82, col = muted)
text(.5, .10, "TRANS_N_MATCHED / TRANS_PCT_MATCHED: event agrees with adjacent bouts", cex = .72, col = muted)
page_title("HDSTATS stability and bouts: PCT_STABLE, contrasts, BOUT_TRANS")
close_page()

# 05. Transition shape ------------------------------------------------------
slow_transition <- ws(c(rep(.94, 15), blend(.94, .06, 30), rep(.06, 15)), "wide")
repeated <- ws(c(rep(.94, 10), blend(.94, .06, 8), rep(.06, 8), blend(.06, .94, 8),
                 rep(.94, 8), blend(.94, .06, 8), rep(.06, 10)), "many")
open_page("05_transition_shape")
par(mfrow = c(2, 3), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
for (d in list(abrupt, slow_transition, repeated)) {
  z <- hd_values(d[, c("W", "S")])
  title0 <- switch(d$label[1], "abrupt transition" = "short / sharp transition",
                   "wide" = "long / diffuse transition", "many" = "many transitions")
  draw_hd(d, title0, show_legend = d$label[1] == "abrupt transition")
  events <- which(z$PS > .12)
  if (length(events)) abline(v = events, lty = 3, col = accent)
}
for (d in list(abrupt, slow_transition, repeated)) {
  z <- hd_values(d[, c("W", "S")])
  draw_signal(z$H, "H rises around a diffuse boundary", col = "#6A3D9A", ylim = c(0, log(2)), ylab = "H")
}
page_title("HDSTATS transition shape: TRANS_N, DENS, DUR, PEAK_H, MIN_CONF, TOT_PS")
close_page()

# 06. Mixing ----------------------------------------------------------------
n23_clear <- data.frame(epoch = epoch, N2 = rep(.94, 60), N3 = rep(.06, 60))
n23_mixed <- data.frame(epoch = epoch, N2 = rep(.50, 60), N3 = rep(.50, 60))
draw_pair <- function(d, main, a, b, cl) {
  clean_panel()
  lines(d$epoch, d[[a]], col = cl[[a]], lwd = 3)
  lines(d$epoch, d[[b]], col = cl[[b]], lwd = 3)
  title(main, line = .6, cex.main = 1.05, font.main = 2, col.main = ink)
  legend("topright", c(a, b), col = cl[c(a, b)], lwd = 3, bty = "n", cex = .85)
}
open_page("06_state_set_mixing")
par(mfrow = c(2, 2), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
draw_hd(stable, "LOW W/S mixing", show_legend = TRUE)
text(30, .16, "min(W, S) ≈ 0", cex = .95)
draw_hd(mixed, "HIGH W/S mixing")
text(30, .16, "min(W, S) = 0.50", cex = .95)
draw_pair(n23_clear, "LOW N2/N3 mixing", "N2", "N3", cols)
text(30, .16, "min(N2, N3) ≈ 0", cex = .95)
draw_pair(n23_mixed, "HIGH N2/N3 mixing", "N2", "N3", cols)
text(30, .16, "min(N2, N3) = 0.50", cex = .95)
page_title("HDSTATS state-set mixing: MIX HD_MINS and HD_DENS")
close_page()

# 07. Soft hypnogram metrics ------------------------------------------------
night <- ws(c(rep(.95, 11), blend(.95, .12, 8), rep(.12, 23), blend(.12, .90, 8), rep(.90, 10)), "night")
rem <- c(rep(.02, 32), blend(.02, .55, 6), rep(.55, 22))
open_page("07_soft_hypnogram_metrics")
par(mfrow = c(2, 3), mar = c(3.1, 3.4, 2.3, .7), oma = c(0, 0, 1.8, 0))
draw_hd(night, "soft sleep period", show_legend = TRUE)
abline(v = c(12, 50), lty = 2, col = accent, lwd = 2)
text(12, .78, "HD_SOL", col = accent, pos = 4, cex = .85)
text(50, .78, "sleep offset", col = accent, pos = 2, cex = .85)
draw_signal(night$S, "sleep mass", col = cols[["S"]], ylim = c(0, 1), ylab = "P(S)")
abline(h = .60, lty = 2, col = accent)
text(45, .65, "onset / offset threshold", col = accent, cex = .78)
draw_signal(night$W, "wake mass inside sleep period = HD_WASO", col = cols[["W"]], ylim = c(0, 1), ylab = "P(W)")
draw_signal(rem, "REM latency from sleep onset", col = "#8E24AA", ylim = c(0, 1), ylab = "P(R)")
abline(v = c(12, 37), lty = 2, col = accent)
text(c(12, 37), c(.82, .82), c("sleep\nonset", "HD_REM_LAT"), col = accent, cex = .75)
plot.new()
text(.5, .68, "Soft hypnogram summaries", cex = 1.25, font = 2, col = ink)
text(.5, .47, "HD_TST  •  HD_SPT  •  HD_WASO  •  HD_SME", cex = 1.05, col = muted)
text(.5, .28, "HD_MINS / HD_PCT / HD_DENS by W, N1, N2, N3, R, NR, S", cex = .85, col = muted)
text(.5, .12, "HD_REM_LAT and HD_REM_LAT2 use the same soft-mass idea", cex = .82, col = muted)
page_title("HDSTATS soft hypnogram metrics")
close_page()

# Let the vector PDFs remain the canonical slide assets. Convert a matching
# raster version when Poppler is installed; this avoids an R/X11 dependency.
pdftoppm <- Sys.which("pdftoppm")
if (nzchar(pdftoppm)) {
  for (pdf_file in list.files(out_dir, pattern = "\\.pdf$", full.names = TRUE)) {
    stem <- sub("\\.pdf$", "", pdf_file)
    status <- system2(pdftoppm, c("-png", "-r", "180", pdf_file, stem), stdout = FALSE, stderr = FALSE)
    generated <- paste0(stem, "-1.png")
    if (identical(status, 0L) && file.exists(generated)) file.rename(generated, paste0(stem, ".png"))
  }
}

message("Wrote HDSTATS cartoon figures to: ", normalizePath(out_dir))
