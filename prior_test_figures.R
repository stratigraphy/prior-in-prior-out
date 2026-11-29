# Prior in, prior out: all figures from the saved results, without running the analysis again ####
# This script only draws: it reads the results of prior_test_from_saved_runs.R (or prior_test_complete_analysis.R)
# and makes Figures 1 to 3, S1 and S2. Nothing is run, read or fitted again, so a figure can be changed and drawn
# again in seconds. Every figure has its own section (# Figure ... ####): after the section "Saved results" has been
# run once, a single figure can be drawn again by running only its section (and the helper sections above it).
# Inputs, relative to the project folder (open prior_test.Rproj in RStudio, then source this script or run it part by
# part):
#   data/prior_test_runs.csv and data/AstroGeo22.txt (the Farhat et al. (2022) solution)
#   data/GTS_eras_periods.csv                     eras and periods of the time scale (ICS chart: ages and colours)
#   output/saved_results/readings.rds             the readings of the 56 estimates (Table 1)
#   output/saved_results/kcurve_all.csv           the curve of k against age from all estimates set by the data or by
#   output/saved_results/kcurve_strong.csv        an observation, and from the strong estimates only
#   output/saved_results/runs_prior_test/         the 560 saved runs of the prior test (Figures 3 and S1 draw the
#                                                 samples of every run)
#   output/saved_results/runs_synthetic/          the 60 saved runs of the synthetic test and synthetic_runs.csv
#                                                 (Figure 2)
# Output: output/figures/, every figure as PDF (and as TIFF and PNG when added to figure_formats).

# Packages and settings ####
library(astrochron)
# folders (relative to the project folder)
data_dir <- "data"
if (!dir.exists(data_dir)) {
  stop("Folder data/ not found. Open prior_test.Rproj, or set the working directory to the folder that holds ",
       "this script, and run it again.")
}
figures_dir <- file.path("output", "figures")
tables_dir <- file.path("output", "tables")
results_dir <- file.path("output", "saved_results")
runs_dir <- file.path(results_dir, "runs_prior_test")
for (d in c(figures_dir, tables_dir, results_dir)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
}
# run settings
runs <- read.csv(file.path(data_dir, "prior_test_runs.csv"), stringsAsFactors = FALSE)
runs$shift <- as.character(runs$shift)
k_now <- 50.475838
pm <- "\u00b1"

# Saving the figures ####
# Every figure is drawn once on a PDF null device and recorded (start_figure() ... end_figure()), then written to
# output/figures/ in each format of figure_formats: PDF (Helvetica; the text stays editable in Illustrator) and, when
# added, TIFF (LZW) and PNG at 300 dpi.
# The PDF uses the CP1250 encoding, which holds every letter of the record names (Pozar, Paslek, Vaureal with their
# accents) and the plus-minus sign. The check marks and crosses of the readings are drawn as lines (draw_mark()),
# because no standard PDF font holds them. pdf() sets every "-" as a minus sign: in the PDF, a "-" after a letter,
# digit, ")" or "~" is therefore written as a soft hyphen, which pdf() sets as a hyphen; numbers keep the minus sign.
figure_formats <- c("pdf")
# for bitmap copies as well: figure_formats <- c("pdf", "tiff", "png")
pdf_encoding <- "CP1250"
start_figure <- function(width, height) {
  pdf(NULL, width = width, height = height, family = "Helvetica", encoding = pdf_encoding)
  dev.control("enable")
}
soft_hyphen <- function(v) {
  if (inherits(v, "NativeSymbolInfo")) {
    return(v)
  }
  if (is.character(v)) {
    return(gsub("(?<=[[:alnum:])~])-", "\u00ad", v, perl = TRUE))
  }
  # the display list is a pairlist: changing it element by element takes a time that grows with the square of its
  # length (100,000 elements in Figure 3), so it is changed as a list and turned back into a pairlist
  if (is.pairlist(v) && length(v) > 0) {
    items <- as.list(v)
    for (i in seq_along(items)) {
      if (!is.null(items[[i]]) && !is.symbol(items[[i]])) {
        items[[i]] <- soft_hyphen(items[[i]])
      }
    }
    return(as.pairlist(items))
  }
  if (is.list(v) || is.call(v) || is.expression(v)) {
    for (i in seq_along(v)) {
      if (!is.null(v[[i]]) && !is.symbol(v[[i]])) {
        v[[i]] <- soft_hyphen(v[[i]])
      }
    }
  }
  v
}
end_figure <- function(name) {
  size <- dev.size("in")
  fig <- recordPlot()
  invisible(dev.off())
  for (format in figure_formats) {
    extension <- c(pdf = ".pdf", tiff = ".tif", png = ".png")[[format]]
    file <- file.path(figures_dir, paste0(name, extension))
    # a file that is open in a viewer or in Illustrator is locked on Windows and cannot be replaced
    if (file.exists(file) && !file.remove(file)) {
      stop("Cannot replace ", file, ": close it in the PDF viewer or Illustrator and run this section again.")
    }
    if (format == "pdf") {
      pdf(file, width = size[1], height = size[2], onefile = FALSE, bg = "white", family = "Helvetica",
          encoding = pdf_encoding, useDingbats = FALSE)
      fig_pdf <- fig
      fig_pdf[[1]] <- soft_hyphen(fig[[1]])
      replayPlot(fig_pdf)
    } else if (format == "tiff") {
      tiff(file, width = size[1], height = size[2], units = "in", res = 300, compression = "lzw", family = "sans",
           bg = "white")
      replayPlot(fig)
    } else {
      png(file, width = size[1], height = size[2], units = "in", res = 300, family = "sans", bg = "white")
      replayPlot(fig)
    }
    invisible(dev.off())
  }
  cat("written:", name, paste0("(", paste(figure_formats, collapse = ", "), ")"), "\n")
}

# Check marks and crosses of the readings, drawn as lines ####
# x: left edge, y: middle of the mark (user coordinates); returns the width of the mark and a space.
draw_mark <- function(x, y, type, cex, col, lwd = 1.2) {
  w <- 0.75 * strwidth("M", cex = cex)
  h <- 0.75 * strheight("M", cex = cex)
  if (type == "check") {
    lines(x + w * c(0, 0.38, 1), y - h / 2 + h * c(0.45, 0, 1), col = col, lwd = lwd, xpd = NA)
  }
  if (type == "cross") {
    segments(x + c(0, 0), y - h / 2 + h * c(0, 1), x + c(w, w), y - h / 2 + h * c(1, 0), col = col, lwd = lwd,
             xpd = NA)
  }
  w + strwidth(" ", cex = cex)
}

# Saved results ####
needed <- file.path(results_dir, c("readings.rds", "kcurve_all.csv", "kcurve_strong.csv"))
if (!all(file.exists(needed))) {
  stop("Missing: ", paste(needed[!file.exists(needed)], collapse = ", "), ". Run prior_test_from_saved_runs.R ",
       "once first.")
}
n_runs <- sum(file.exists(file.path(runs_dir, runs$output_file)))
cat(n_runs, "of", nrow(runs), "runs of the prior test found in", runs_dir, "\n")
readings <- readRDS(file.path(results_dir, "readings.rds"))
table1 <- readings$readings
nine_shifts <- c("-2", "-1.5", "-1", "-0.5", "0", "0.5", "1", "1.5", "2")
curve_all <- read.csv(file.path(results_dir, "kcurve_all.csv"))
curve_strong <- read.csv(file.path(results_dir, "kcurve_strong.csv"))

# Figures 1 to 3, S1 and S2 ####
# Nothing is reweighted or interpolated between runs: every run is drawn from its own samples.
# Names of the records in the panel titles ####
panel_name <- c(PozarCS = "Po\u017e\u00e1r-CS", DalesGorgeZhou = "Dales Gorge", ChuanlinggouShi = "Chuanlinggou (Shi)",
                Chuanlinggou = "Chuanlinggou (Zhou)", PodBarrandovem = "Pod Barrandovem",
                StAudrieA = "St Audrie's Bay A", StAudrieL = "St Audrie's Bay L", WanheS1 = "Wanhe S1",
                WanheS2 = "Wanhe S2", LuokunS1 = "Luokun S1", LuokunS3 = "Luokun S3", FengchengCAL = "Fengcheng CAL",
                FengchengGR = "Fengcheng GR", EstelleMine = "Estelle Mine", TorreDeBusi = "Torre de Busi",
                SerreChaitieu = "Serre Chaitieu", SopelanaL = "Sopelana L", SopelanaMS = "Sopelana MS",
                WalvisRidge = "Walvis Ridge (M&M)", WalvisWu = "Walvis Ridge (Wu)",
                NewfoundlandRidge = "Newfoundland Ridge", DatangpoWu = "Datangpo (Wu)", Datangpo = "Datangpo (Zhou)",
                LiangjiashanWu = "Liangjiashan (Wu)", Liangjiashan = "Liangjiashan (Huang)", Paslek = "Pas\u0142ek",
                Vaureal = "Vaur\u00e9al")
panel_name_of <- function(record) {
  if (record %in% names(panel_name)) {
    return(panel_name[[record]])
  }
  record
}

# Badges of the readings ####
badge_text <- c("D strong" = "D", "D weak" = "D (w)", "O" = "O", "M" = "~ M", "P" = "P", "X" = "X", "none" = "-")
badge_mark <- c("D strong" = "check", "D weak" = "check", "O" = "check", "M" = "none", "P" = "cross", "X" = "cross",
                "none" = "none")
badge_colour <- c("D strong" = "#239B56", "D weak" = "#239B56", "O" = "#E67E22", "M" = "#F5B041", "P" = "#C0392B",
                  "X" = "#C0392B", "none" = "#B7950B")
# x_left: left edge of the area of the runs (user coordinates)
draw_badge <- function(reading, cex_b, x_left = par("usr")[1]) {
  label <- badge_text[[reading]]
  mark <- badge_mark[[reading]]
  usr <- par("usr")
  pad <- 0.02 * diff(usr[1:2])
  mark_width <- 0
  if (mark != "none") {
    mark_width <- 0.75 * strwidth("M", cex = cex_b) + strwidth(" ", cex = cex_b, font = 2)
  }
  bx <- x_left + 0.03 * diff(usr[1:2])
  by <- usr[4] - 0.03 * diff(usr[3:4])
  bw <- mark_width + strwidth(label, cex = cex_b, font = 2) + 2 * pad
  bh <- 1.6 * strheight(label, cex = cex_b, font = 2)
  rect(bx, by - bh, bx + bw, by, col = badge_colour[[reading]], border = NA)
  if (mark != "none") {
    draw_mark(bx + pad, by - bh / 2, mark, cex_b, "white", lwd = 1.5)
  }
  text(bx + pad + mark_width, by - bh / 2, label, adj = c(0, 0.5), cex = cex_b, col = "white", font = 2)
}

# Samples of k of one run after the burn-in (20%) ####
load_run <- function(record, shift) {
  file <- file.path(runs_dir, paste0(record, "_bmcmc_", shift, ".rds"))
  if (!file.exists(file)) {
    return(NULL)
  }
  z <- readRDS(file)
  if (!is.numeric(z$k) || length(z$k) < 1000) {
    return(NULL)
  }
  n <- length(z$k)
  z$k[(floor(0.2 * n) + 1):n]
}

# Axis range of the panel of one record: the Farhat et al. (2022) value +/- the same half-width on both axes ####
panel_range <- function(q, runs) {
  m0 <- q$farhat_mean
  s0 <- q$farhat_sd
  limits <- NULL
  for (k in runs) {
    if (length(k) > 50) {
      limits <- c(limits, quantile(k, c(q$probs_low, q$probs_high)))
    }
  }
  rng <- range(c(m0 - 2.3 * s0, m0 + 2.3 * s0, limits, q$published_mean))
  rng <- c(max(rng[1], max(k_now, m0 - 5 * s0) - 0.5), min(rng[2], m0 + 5 * s0))
  # centred on the Farhat et al. (2022) value, so that its two lines cross in the middle of the panel
  h <- max(m0 - rng[1], rng[2] - m0)
  m0 + c(-h, h)
}

# Samples of the nine runs and of the wide run of one record inside its plausible range ####
record_samples <- function(q) {
  highest <- q$farhat_mean + 5 * q$farhat_sd
  lowest <- max(k_now, q$floor)
  runs <- list()
  for (s in nine_shifts) {
    k <- load_run(q$record, s)
    if (!is.null(k)) {
      runs[[s]] <- k[k >= lowest & k <= highest]
    }
  }
  wide <- numeric(0)
  wide_all <- numeric(0)
  k <- load_run(q$record, "w")
  if (!is.null(k)) {
    wide <- k[k >= lowest & k <= highest]
    wide_all <- k
  }
  list(runs = runs, wide = wide, wide_all = wide_all)
}

# The Farhat et al. (2022) solution (AstroGeo22) and the TimeOptB prior of k ####
astrogeo <- read.table(file.path(data_dir, "AstroGeo22.txt"), skip = 1)
names(astrogeo) <- c("T", "a", "amin", "amax", "lod", "lodmin", "lodmax", "obl", "oblmin", "oblmax", "pre", "premin",
                     "premax")
astrogeo$age <- 1000 * astrogeo$T
astrogeo$lo <- pmin(astrogeo$premin, astrogeo$premax)
astrogeo$hi <- pmax(astrogeo$premin, astrogeo$premax)
astrogeo_2700 <- astrogeo[astrogeo$age <= 2700, ]
prior_age <- seq(0, 2600, by = 10)
prior_mean <- rep(NA, length(prior_age))
prior_sd <- rep(NA, length(prior_age))
for (i in seq_along(prior_age)) {
  p <- astrochron:::.getpriorpdfastropara(max(prior_age[i], 1) / 1000, 2)
  prior_mean[i] <- p$mu[6]
  prior_sd[i] <- p$sigma[6]
}
prior_mean[1] <- k_now

# Broken time axis of Figures 1 and S2: 0-700 Ma over 60% of the width, 700-2600 Ma over 40% ####
t_break <- 700
tx <- function(a) {
  ifelse(a <= t_break, 0.6 * a / t_break, 0.6 + 0.4 * (a - t_break) / (2600 - t_break))
}
axis_time <- function(break_marks) {
  at1 <- seq(0, 700, by = 100)
  at2 <- seq(1000, 2600, by = 400)
  axis(1, at = tx(c(at1, at2)), labels = c(at1, at2))
  if (break_marks) {
    for (dx in c(-0.006, 0.006)) {
      segments(tx(t_break) + dx - 0.004, par("usr")[3] - 0.02 * diff(par("usr")[3:4]), tx(t_break) + dx + 0.004,
               par("usr")[3] + 0.02 * diff(par("usr")[3:4]), xpd = NA, lwd = 1.2)
    }
  }
  abline(v = tx(t_break), lty = 3, col = "grey60")
}

# Geological time scale above Figures 1 and S2 (eras and periods: boundaries and colours of the ICS chart) ####
gts <- read.csv(file.path(data_dir, "GTS_eras_periods.csv"), stringsAsFactors = FALSE)
gts <- gts[gts$top < 2600, ]
gts$bot <- pmin(gts$bot, 2600)
gts_bar <- function(ylo, yhi) {
  h <- (yhi - ylo) / 2
  for (lev in c("Period", "Era")) {
    g <- gts[gts$type == lev, ]
    y0 <- ylo
    if (lev == "Era") {
      y0 <- ylo + h
    }
    for (i in seq_len(nrow(g))) {
      x0 <- tx(g$top[i])
      x1 <- tx(g$bot[i])
      rect(x0, y0, x1, y0 + h, col = rgb(g$R[i], g$G[i], g$B[i], maxColorValue = 255), border = "grey30",
           lwd = 0.4, xpd = NA)
      label <- sub("_Period", "", g$name[i])
      if (strwidth(label, cex = 0.55) > 0.95 * (x1 - x0)) {
        label <- substr(label, 1, 2)
      }
      if (strwidth(label, cex = 0.55) < 0.95 * (x1 - x0)) {
        text((x0 + x1) / 2, y0 + h / 2, label, cex = 0.55, xpd = NA)
      }
    }
  }
}

# Background of Figures 1 and S2: TimeOptB prior, Farhat et al. (2022) solution and present-day k ####
time_background <- function() {
  axis(2, at = c(50, 55, 60, 70, 80, 90, 100, 110, 120), las = 1)
  polygon(tx(c(prior_age, rev(prior_age))), c(prior_mean - 2 * prior_sd, rev(prior_mean + 2 * prior_sd)),
          col = "#E5E7E9", border = NA)
  lines(tx(prior_age), prior_mean, lty = 2, col = "grey45")
  polygon(tx(c(astrogeo_2700$age, rev(astrogeo_2700$age))), c(astrogeo_2700$lo, rev(astrogeo_2700$hi)),
          col = "#2C3E5040", border = NA)
  lines(tx(astrogeo_2700$age), astrogeo_2700$pre, lwd = 1.4, col = "black")
}

# Figure 1: the published estimates ####
method_pch <- c("TimeOptMCMC" = 17, "TimeOptB" = 16, "TimeOptBMCMC" = 15)
method_colour <- c("TimeOptMCMC" = "#7D3C98", "TimeOptB" = "#2E86C1", "TimeOptBMCMC" = "#B9770E")
start_figure(10, 5.2)
layout(matrix(1:2, ncol = 1), heights = c(1, 0.16))
par(mar = c(3.8, 4.2, 2.6, 1), mgp = c(2.4, 0.7, 0))
plot(NA, xlim = c(0, 1), ylim = c(48, 125), log = "y", xaxs = "i", xaxt = "n", yaxt = "n", xlab = "Age (Ma)",
     ylab = "k (arcsec/yr, log scale)")
axis_time(TRUE)
time_background()
abline(h = k_now, lty = 4, col = "grey40")
colours <- method_colour[table1$published_method]
arrows(tx(table1$age_Ma), table1$published_mean - table1$published_sd, tx(table1$age_Ma),
       table1$published_mean + table1$published_sd, angle = 90, code = 3, length = 0.012, col = colours)
points(tx(table1$age_Ma), table1$published_mean, pch = method_pch[table1$published_method], col = colours, cex = 1)
box()
u <- par("usr")
gts_bar(10^u[4] * 1.005, 10^u[4] * 1.10)
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", ncol = 3, bty = "n", cex = 0.8,
       pch = c(16, 17, 15, NA, NA, NA, NA), lty = c(NA, NA, NA, 1, 2, 4, NA),
       col = c(method_colour[c("TimeOptB", "TimeOptMCMC", "TimeOptBMCMC")], "black", "grey45", "grey40", NA),
       lwd = c(NA, NA, NA, 1.6, 1, 1, NA),
       legend = c("TimeOptB", "TimeOptMCMC", "TimeOptBMCMC", "Farhat et al. (2022) solution and envelope",
                  "TimeOptB prior and 2 sd band", "Present-day k", ""))
end_figure("Figure1")

# Figure 3: one column per TimeOptBMCMC run ####
# x: the prior mean of k of the nine runs (each run fills a column 0.5 SD wide, centred on its prior mean); y: k.
# The colour of a cell is the density of the run's samples relative to the highest density of that run: darkest
# within 2 times of the maximum, then 10, 100, 10^3 and 10^4 times less. Points: posterior mean of each run.
blues <- c("#DEEBF7", "#C6DBEF", "#9ECAE1", "#4292C6", "#08519C")
levels_log10 <- c(-4, -3, -2, -1, log10(0.5))
# The two extra columns of a panel: published k +/- 1 SD (left, "publ.") and the run with the wide prior (right,
# "wide"), each 0.5 SD wide and set apart from the nine runs by a thin line; the x range of the panel is widened by
# column_space on both sides to hold them.
column_space <- 1.1
publ_fill <- "#F1948A"
publ_border <- "#C0392B"
greys <- c("#F2F3F4", "#D5D8DC", "#ABB2B9", "#808B96", "#566573")
# short = TRUE: the single letters "P" (published) and "W" (wide prior) instead of "publ." and "wide", large enough to
# read in the small panels of Figures 3 and S1
extra_columns <- function(q, rng, xlim, wide, style, cex_l, wide_all, short = FALSE) {
  s0 <- q$farhat_sd
  abline(v = rng, col = "grey40", lwd = 0.8)
  xp <- (xlim[1] + rng[1]) / 2
  rect(xp - 0.25 * s0, q$published_mean - q$published_sd, xp + 0.25 * s0, q$published_mean + q$published_sd,
       col = publ_fill, border = publ_border, lwd = 0.8)
  segments(xp - 0.25 * s0, q$published_mean, xp + 0.25 * s0, q$published_mean, col = "#922B21", lwd = 2, lend = 1)
  xw <- (rng[2] + xlim[2]) / 2
  if (length(wide) > 50) {
    if (style == "density") {
      ny <- 300
      yg <- seq(rng[1], rng[2], length.out = ny + 1)
      d <- density(wide, n = 1024, from = rng[1], to = rng[2], bw = max(bw.nrd0(wide), diff(rng) / 400))
      dy <- approx(d$x, d$y, xout = (yg[-1] + yg[-(ny + 1)]) / 2)$y
      class <- findInterval(log10(pmax(dy, 1e-300) / max(dy)), levels_log10)
      for (j in which(class > 0)) {
        rect(xw - 0.25 * s0, yg[j], xw + 0.25 * s0, yg[j + 1], col = greys[class[j]], border = greys[class[j]],
             lwd = 0.3)
      }
    } else {
      d <- density(wide, n = 256, from = min(wide), to = max(wide))
      w <- 0.22 * s0 * d$y / max(d$y)
      polygon(c(xw - w, rev(xw + w)), c(d$x, rev(d$x)), col = "#ABB2B9", border = "#566573", lwd = 0.3)
      segments(xw, mean(wide) - sd(wide), xw, mean(wide) + sd(wide), lwd = 0.7)
    }
    points(xw, mean(wide), pch = 23, bg = "white", col = "black", cex = 0.9, lwd = 0.8)
  }
  # the labels are made smaller where needed, so that they stay inside their column
  fit <- 0.85 * column_space * s0 / max(strwidth(c("publ.", "wide"), cex = 1, font = 3))
  cex_fit <- min(cex_l, fit)
  # (almost) no sample of the run with the wide prior inside the plausible range: an arrowhead at the edge of the
  # panel points to where its samples lie (below the geological floor or above the model value + 5 SD), with their
  # mean
  if (length(wide) <= 50 && length(wide_all) > 50) {
    above <- mean(wide_all) > rng[2]
    y_arrow <- rng[1] + 0.05 * diff(rng)
    y_value <- rng[1] + 0.13 * diff(rng)
    pch_arrow <- 25
    if (above) {
      y_arrow <- rng[2] - 0.17 * diff(rng)
      y_value <- rng[2] - 0.25 * diff(rng)
      pch_arrow <- 24
    }
    points(xw, y_arrow, pch = pch_arrow, bg = "black", col = "black", cex = 0.8)
    cex_value <- cex_fit
    if (short) {
      cex_value <- 0.9 * cex_l
    }
    text(xw, y_value, sprintf("%.0f", mean(wide_all)), cex = cex_value, font = 2)
  }
  y_top <- rng[2] - 0.03 * diff(rng)
  labels <- c("publ.", "wide")
  font_l <- 3
  if (short) {
    labels <- c("P", "W")
    font_l <- 2
    cex_fit <- 1.3 * cex_l
  }
  # on a white box, so that a label stays readable where the column below it is drawn up to the top
  for (j in 1:2) {
    x_mid <- c(xp, xw)[j]
    label <- labels[j]
    half <- 0.55 * strwidth(label, cex = cex_fit, font = font_l)
    rect(x_mid - half, y_top - 1.3 * strheight(label, cex = cex_fit, font = font_l), x_mid + half,
         y_top + 0.2 * strheight(label, cex = cex_fit, font = font_l), col = "white", border = NA)
    text(x_mid, y_top, label, cex = cex_fit, font = font_l, adj = c(0.5, 1))
  }
}

matrix_panel <- function(i, label, cex_t = 0.68, cex_b = 1) {
  q <- table1[i, ]
  m0 <- q$farhat_mean
  s0 <- q$farhat_sd
  samples <- record_samples(q)
  q$probs_low <- 0.002
  q$probs_high <- 0.998
  rng <- panel_range(q, samples$runs)
  xlim <- rng + c(-1, 1) * column_space * s0
  plot(NA, xlim = xlim, ylim = rng, xlab = "", ylab = "", las = 1, xaxs = "i", yaxs = "i", xaxt = "n")
  # ticks only below the nine runs, not below the two extra columns
  ticks <- axTicks(1)
  axis(1, at = ticks[ticks >= rng[1] & ticks <= rng[2]])
  ny <- 300
  yg <- seq(rng[1], rng[2], length.out = ny + 1)
  for (s in names(samples$runs)) {
    k <- samples$runs[[s]]
    if (length(k) < 50) {
      next
    }
    x0 <- m0 + (as.numeric(s) - 0.25) * s0
    x1 <- m0 + (as.numeric(s) + 0.25) * s0
    d <- density(k, n = 1024, from = rng[1], to = rng[2], bw = max(bw.nrd0(k), diff(rng) / 400))
    dy <- approx(d$x, d$y, xout = (yg[-1] + yg[-(ny + 1)]) / 2)$y
    relative <- log10(pmax(dy, 1e-300) / max(dy))
    class <- findInterval(relative, levels_log10)
    for (j in which(class > 0)) {
      rect(x0, yg[j], x1, yg[j + 1], col = blues[class[j]], border = blues[class[j]], lwd = 0.3)
    }
    points((x0 + x1) / 2, mean(k), pch = 21, bg = "white", col = "black", cex = 0.65, lwd = 0.6)
  }
  if (q$floor > rng[1]) {
    rect(xlim[1] - 100, rng[1] - 100, xlim[2] + 100, q$floor, col = "grey80", border = NA)
  }
  clip(rng[1], rng[2], rng[1], rng[2])
  abline(0, 1, lty = 3, col = "grey20")
  do.call("clip", as.list(par("usr")))
  abline(h = m0, v = m0, lty = 5, col = "#1E8449")
  extra_columns(q, rng, xlim, samples$wide, "density", cex_b, samples$wide_all, short = TRUE)
  box()
  # title on two lines (code and record, then age), so that it can be set larger than the width of the panel allows
  mtext(paste0(label, "  ", panel_name_of(q$record)), side = 3, line = 1.05, cex = cex_t, font = 2)
  mtext(paste0(round(q$age_Ma), " Ma"), side = 3, line = 0.2, cex = cex_t)
  draw_badge(q$reading, cex_b, rng[1])
}
matrix_legend <- function(cex) {
  leg <- legend("center", ncol = 2, bty = "n", cex = cex, x.intersp = 0.8, text.width = c(0.33, 0.33),
                pch = c(22, 22, 22, 22, 22, 21, NA, NA, 22, 22, 25, 22, 22, 22, 22, 22),
                pt.bg = c(rev(blues), "white", NA, NA, publ_fill, greys[4], "black", "grey80", "#239B56", "#E67E22",
                          "#F5B041", "#C0392B"),
                pt.cex = c(1.6, 1.6, 1.6, 1.6, 1.6, 0.9, NA, NA, 1.6, 1.6, 0.8, 1.6, 1.6, 1.6, 1.6, 1.6),
                lty = c(NA, NA, NA, NA, NA, NA, 3, 5, NA, NA, NA, NA, NA, NA, NA, NA),
                col = c(rep("grey40", 5), "black", "grey20", "#1E8449", publ_border, greys[5], "black", "grey80",
                        "#239B56", "#E67E22", "#F5B041", "#C0392B"),
                legend = c("Density of one run: within 2x of its maximum", "10x less", "100x less", "1000x less",
                           "10^4x less", "Posterior mean of the run", "Posterior = prior mean (1:1 line)",
                           "Farhat et al. (2022) value at that age",
                           paste("P: published k", pm, "1 SD (line: mean)"),
                           "W: run with a five-times wider prior",
                           "Arrowhead and value: its mean, outside the plausible range",
                           "Below the geological floor", "     D: set by the data (w: weak)",
                           "     O: a stated observation picks the solution",
                           "~ M: a solution at the model value (an observation is needed)",
                           "     P: prior in, prior out; X: no plausible answer"))
  # the check marks and the cross in front of D, O and P
  marks <- c(13, 14, 16)
  types <- c("check", "check", "cross")
  for (j in seq_along(marks)) {
    draw_mark(leg$text$x[marks[j]], leg$text$y[marks[j]], types[j], cex, "black")
  }
}
n_records <- nrow(table1)
n_columns <- 7
n_rows <- ceiling(n_records / n_columns)

# Figure 2: the readings, shown with synthetic records with a known k ####
# Synthetic records with a known k (the TimeOptB value at their age: 58.30 arcsec/yr at 300 Ma, 52.15 arcsec/yr at
# 70 Ma), each run as the published estimates: nine runs with the prior mean at -2 to +2 SD of the TimeOptB prior SD
# (1.55 and 0.35 arcsec/yr) and one run with a five times wider prior (wide). Colour: density of the samples of a run
# relative to its maximum, as in Figure 3; dots: posterior means; green dashed lines: the true k. Samples below
# the present-day k are kept. Pull: least-squares slope of the posterior mean against the prior mean over the nine
# runs. The design of the records is in synthetic_runs.csv (Part 6 of prior_test_complete_analysis.R).
synthetic_dir <- file.path(results_dir, "runs_synthetic")
synthetic_runs <- read.csv(file.path(results_dir, "synthetic_runs.csv"), stringsAsFactors = FALSE)
synthetic_runs$shift <- as.character(synthetic_runs$shift)
# the records in the order of the panels, with their titles
# top row: set by the data (D), bottom row: prior in, prior out (P), read as the published results (Text S1)
synthetic_panels <- c(flat_c = "D strong: set by the data (40 m, SNR 2)",
                      flat = "D weak: two chains stuck (50 m, SNR 4)",
                      flat_b = "D weak: one chain stuck (50 m, SNR 1)",
                      prior70 = "P: one solution (70 Ma, 30 m, SNR 0.4)",
                      multimodal = "P: several solutions (50 m, SNR 2, rate change)",
                      steep = "P: solution jumps (50 m, SNR 2, rate change)")
load_synthetic <- function(record, shift) {
  file <- file.path(synthetic_dir, paste0("synthetic_", record, "_", shift, ".rds"))
  if (!file.exists(file)) {
    return(NULL)
  }
  k <- readRDS(file)$k
  k[(floor(0.2 * length(k)) + 1):length(k)]
}
# One column of density cells (x_mid +/- half), coloured relative to the highest density of the run ####
density_column <- function(k, x_mid, half, rng, palette) {
  ny <- 300
  yg <- seq(rng[1], rng[2], length.out = ny + 1)
  d <- density(k, n = 1024, from = rng[1], to = rng[2], bw = max(bw.nrd0(k), diff(rng) / 400))
  dy <- approx(d$x, d$y, xout = (yg[-1] + yg[-(ny + 1)]) / 2)$y
  class <- findInterval(log10(pmax(dy, 1e-300) / max(dy)), levels_log10)
  for (j in which(class > 0)) {
    rect(x_mid - half, yg[j], x_mid + half, yg[j + 1], col = palette[class[j]], border = palette[class[j]],
         lwd = 0.3)
  }
}
synthetic_panel <- function(record, label, cex_t) {
  # true k and prior SD of the record: the prior of its run at 0 SD
  centre <- synthetic_runs[synthetic_runs$record == record & synthetic_runs$shift == "0", ]
  k_true <- centre$prior_mean
  s0 <- centre$prior_sd
  shifts <- as.character(seq(-2, 2, by = 0.5))
  runs_k <- list()
  for (shift in shifts) {
    runs_k[[shift]] <- load_synthetic(record, shift)
  }
  wide <- load_synthetic(record, "w")
  # axes centred on the true k, wide enough for 99.6% of the samples of the nine runs (2.6 to 5 SD)
  limits <- c(k_true - 2.6 * s0, k_true + 2.6 * s0)
  for (k in runs_k) {
    if (length(k) > 50) {
      limits <- c(limits, quantile(k, c(0.002, 0.998)))
    }
  }
  h <- min(max(abs(limits - k_true)), 5 * s0)
  rng <- k_true + c(-h, h)
  # y range: the same as the x range, extended when the mean of the run with the wide prior lies outside it, so that
  # 99% of its samples are shown (the y axis then has a larger range than the x axis)
  yr <- rng
  if (length(wide) > 50 && (mean(wide) < rng[1] || mean(wide) > rng[2])) {
    yr <- c(min(rng[1], quantile(wide, 0.005)), max(rng[2], quantile(wide, 0.995)))
  }
  xlim <- c(rng[1], rng[2] + column_space * s0)
  plot(NA, xlim = xlim, ylim = yr, xlab = "", ylab = "", las = 1, xaxs = "i", yaxs = "i", xaxt = "n")
  ticks <- axTicks(1)
  axis(1, at = ticks[ticks >= rng[1] & ticks <= rng[2]])
  if (k_now > yr[1]) {
    rect(xlim[1] - 100, yr[1] - 100, xlim[2] + 100, k_now, col = "grey80", border = NA)
  }
  means <- rep(NA, length(shifts))
  for (m in seq_along(shifts)) {
    k <- runs_k[[shifts[m]]]
    if (length(k) > 50) {
      x_mid <- k_true + as.numeric(shifts[m]) * s0
      density_column(k, x_mid, 0.25 * s0, yr, blues)
      points(x_mid, mean(k), pch = 21, bg = "white", col = "black", cex = 0.65, lwd = 0.6)
      means[m] <- mean(k)
    }
  }
  clip(rng[1], rng[2], yr[1], yr[2])
  abline(0, 1, lty = 3, col = "grey20")
  do.call("clip", as.list(par("usr")))
  abline(h = k_true, v = k_true, lty = 5, col = "#1E8449")
  abline(v = rng[2], col = "grey40", lwd = 0.8)
  # the run with the wide prior, in the column at the right
  xw <- rng[2] + column_space * s0 / 2
  if (length(wide) > 50) {
    density_column(wide, xw, 0.25 * s0, yr, greys)
    mw <- mean(wide)
    if (mw >= yr[1] && mw <= yr[2]) {
      points(xw, mw, pch = 23, bg = "white", col = "black", cex = 0.9, lwd = 0.8)
    } else {
      # mean outside the panel: an arrowhead at the edge and the value
      above <- mw > yr[2]
      y_mark <- yr[1] + 0.06 * diff(yr)
      if (above) {
        y_mark <- yr[2] - 0.16 * diff(yr)
      }
      rect(xw - 0.45 * column_space * s0, y_mark - 0.12 * diff(yr), xw + 0.45 * column_space * s0,
           y_mark + 0.12 * diff(yr), col = "white", border = NA)
      points(xw, y_mark + c(-0.05, 0.05)[1 + above] * diff(yr), pch = c(25, 24)[1 + above], bg = "black",
             col = "black", cex = 0.9)
      text(xw, y_mark + c(0.05, -0.05)[1 + above] * diff(yr), sprintf("%.1f", mw), cex = 1.1 * cex_t, font = 2)
    }
  }
  # "W": the run with the wide prior
  fit <- 0.85 * column_space * s0 / strwidth("W", cex = 1, font = 2)
  cex_w <- min(1.6 * cex_t, fit)
  y_top <- yr[2] - 0.03 * diff(yr)
  half <- 0.55 * strwidth("W", cex = cex_w, font = 2)
  rect(xw - half, y_top - 1.3 * strheight("W", cex = cex_w, font = 2), xw + half,
       y_top + 0.2 * strheight("W", cex = cex_w, font = 2), col = "white", border = NA)
  text(xw, y_top, "W", cex = cex_w, font = 2, adj = c(0.5, 1))
  # pull over the nine runs
  ok <- is.finite(means)
  pull <- NA
  if (sum(ok) > 2) {
    pull <- coef(lm(means[ok] ~ as.numeric(shifts[ok])))[2] / s0
  }
  text(rng[1] + 0.04 * diff(rng), yr[2] - 0.04 * diff(yr), sprintf("pull %.2f", pull), adj = c(0, 1),
       cex = 1.2 * cex_t, font = 2)
  box()
  mtext(label, side = 3, line = 0.25, cex = cex_t, font = 2)
}
start_figure(10, 2 * 3.1 + 1.1)
layout(rbind(matrix(1:6, nrow = 2, byrow = TRUE), rep(7, 3)), heights = c(3.1, 3.1, 1.1))
par(mar = c(2.8, 3.6, 1.8, 0.9), mgp = c(1.6, 0.45, 0), tcl = -0.25, cex.axis = 1.1, pty = "s")
for (p in seq_along(synthetic_panels)) {
  synthetic_panel(names(synthetic_panels)[p], paste0("(", letters[p], ")  ", synthetic_panels[[p]]), 0.75)
  mtext("prior mean of k", side = 1, line = 1.75, cex = 0.75)
  if (p %% 3 == 1) {
    mtext("posterior of k (arcsec/yr)", side = 2, line = 2.5, cex = 0.75)
  }
}
par(mar = c(0, 0, 0, 0), pty = "m")
plot.new()
legend("center", ncol = 2, bty = "n", cex = 1.05,
       pch = c(22, 22, 22, 22, 22, 21, 22, NA, NA, 22),
       pt.bg = c(rev(blues), "white", greys[4], NA, NA, "grey80"),
       pt.cex = c(1.6, 1.6, 1.6, 1.6, 1.6, 0.9, 1.6, NA, NA, 1.6),
       lty = c(NA, NA, NA, NA, NA, NA, NA, 5, 3, NA),
       col = c(rep("grey40", 5), "black", greys[5], "#1E8449", "grey20", "grey80"),
       legend = c("Density of one run: within 2x of its maximum", "10x less", "100x less", "1000x less",
                  "10^4x less", "Posterior mean of the run",
                  "W: run with a five-times wider prior (density in grey; diamond: mean)",
                  "True k of the record", "Posterior = prior mean (1:1 line)", "Below the present-day k"))
end_figure("Figure2")

# Figure 3: all 56 estimates ####
# Text sizes are chosen for the printed width of the page (about 17 cm): the 10-inch figure is reduced to about
# two thirds, so text of at least 9 points here (cex 0.75 of 12 points) prints at 6 points or more. layout() with more
# than two rows sets par("cex") to 0.66, which multiplies cex.axis, the badges and the legend, but not mtext().
start_figure(10, 1.55 * n_rows + 1.4)
layout(rbind(matrix(1:(n_columns * n_rows), nrow = n_rows, byrow = TRUE), rep(n_columns * n_rows + 1, n_columns)),
       heights = c(rep(1.55, n_rows), 1.4))
par(mar = c(1.9, 2.8, 2.2, 0.5), mgp = c(1.2, 0.35, 0), tcl = -0.2, cex.axis = 1.2, pty = "s")
for (i in seq_len(n_records)) {
  matrix_panel(i, paste0(LETTERS[(i - 1) %/% n_columns + 1], (i - 1) %% n_columns + 1))
}
for (j in seq_len(n_columns * n_rows - n_records)) {
  plot.new()
}
par(mar = c(0, 0, 0, 0), pty = "m")
plot.new()
matrix_legend(1.1)
mtext(paste("x: prior mean of k (arcsec/yr), nine TimeOptBMCMC runs at -2 to +2 SD (one column each); ",
            "y: posterior of k (arcsec/yr)"), side = 3, line = -0.9, cex = 0.75)
end_figure("Figure3")

# Figure S1: the runs of Figure 3 as violins ####
violin_panel <- function(i, label, cex_t = 0.68, cex_b = 1) {
  q <- table1[i, ]
  m0 <- q$farhat_mean
  s0 <- q$farhat_sd
  samples <- record_samples(q)
  q$probs_low <- 0.005
  q$probs_high <- 0.995
  rng <- panel_range(q, samples$runs)
  xlim <- rng + c(-1, 1) * column_space * s0
  plot(NA, xlim = xlim, ylim = rng, xlab = "", ylab = "", las = 1, xaxs = "i", yaxs = "i", xaxt = "n")
  # ticks only below the nine runs, not below the two extra columns
  ticks <- axTicks(1)
  axis(1, at = ticks[ticks >= rng[1] & ticks <= rng[2]])
  if (q$floor > rng[1]) {
    rect(xlim[1] - 100, rng[1] - 100, xlim[2] + 100, q$floor, col = "grey85", border = NA)
  }
  clip(rng[1], rng[2], rng[1], rng[2])
  abline(0, 1, lty = 3, col = "grey30")
  do.call("clip", as.list(par("usr")))
  abline(h = m0, v = m0, lty = 5, col = "#1E8449")
  half_width <- 0.22 * s0
  for (s in names(samples$runs)) {
    k <- samples$runs[[s]]
    if (length(k) < 50) {
      next
    }
    x <- m0 + as.numeric(s) * s0
    d <- density(k, n = 256, from = min(k), to = max(k))
    w <- half_width * d$y / max(d$y)
    polygon(c(x - w, rev(x + w)), c(d$x, rev(d$x)), col = "#5DADE2", border = "#1F618D", lwd = 0.3)
    segments(x, mean(k) - sd(k), x, mean(k) + sd(k), lwd = 0.7)
    points(x, mean(k), pch = 21, bg = "white", col = "black", cex = 0.65, lwd = 0.6)
  }
  extra_columns(q, rng, xlim, samples$wide, "violin", cex_b, samples$wide_all, short = TRUE)
  box()
  # title on two lines (code and record, then age), so that it can be set larger than the width of the panel allows
  mtext(paste0(label, "  ", panel_name_of(q$record)), side = 3, line = 1.05, cex = cex_t, font = 2)
  mtext(paste0(round(q$age_Ma), " Ma"), side = 3, line = 0.2, cex = cex_t)
  draw_badge(q$reading, cex_b, rng[1])
}
# text sizes as in Figure 3
start_figure(10, 1.55 * n_rows + 1.2)
layout(rbind(matrix(1:(n_columns * n_rows), nrow = n_rows, byrow = TRUE), rep(n_columns * n_rows + 1, n_columns)),
       heights = c(rep(1.55, n_rows), 1.2))
par(mar = c(1.9, 2.8, 2.2, 0.5), mgp = c(1.2, 0.35, 0), tcl = -0.2, cex.axis = 1.2, pty = "s")
for (i in seq_len(n_records)) {
  violin_panel(i, paste0(LETTERS[(i - 1) %/% n_columns + 1], (i - 1) %% n_columns + 1))
}
for (j in seq_len(n_columns * n_rows - n_records)) {
  plot.new()
}
par(mar = c(0, 0, 0, 0), pty = "m")
plot.new()
legend("center", ncol = 2, bty = "n", cex = 1.1, x.intersp = 0.8, text.width = c(0.33, 0.33),
       pch = c(22, 21, NA, NA, 22, 22, 25, 22),
       pt.bg = c("#5DADE2", "white", NA, NA, publ_fill, "#ABB2B9", "black", "grey85"),
       pt.cex = c(1.6, 0.9, NA, NA, 1.6, 1.6, 0.8, 1.6),
       lty = c(NA, 1, 3, 5, NA, NA, NA, NA),
       col = c("#1F618D", "black", "grey30", "#1E8449", publ_border, "#566573", "black", "grey85"),
       legend = c("Posterior of one run, at its prior mean (width: density)",
                  paste("Posterior mean", pm, "1 SD of that run"), "Posterior = prior mean (1:1 line)",
                  "Farhat et al. (2022) value at that age", paste("P: published k", pm, "1 SD (line: mean)"),
                  "W: run with a five-times wider prior (diamond: mean)",
                  "Arrowhead and value: its mean, outside the plausible range",
                  "Below the geological floor (samples dropped)"))
mtext(paste("x: prior mean of k (arcsec/yr), nine TimeOptBMCMC runs at -2 to +2 SD;  y: posterior of k (arcsec/yr);",
            "both centred on the Farhat et al. (2022) value"), side = 3, line = -0.9, cex = 0.75)
end_figure("Figure_S1")

# Figure S2: the curve of k against age from the estimates set by the data or by an observation ####
# Only the results of this study, 0-2600 Ma: the k of the runs of every estimate that enters the curve (no published
# values, no solutions at the model value), the two curves, and the Farhat et al. (2022) solution for comparison.
used <- table1[table1$reading %in% c("D strong", "D weak", "O"), ]
weak <- used$reading != "D strong"
used_pch <- method_pch[used$published_method]
for (i in which(weak)) {
  used_pch[i] <- c("16" = 1, "17" = 2, "15" = 0)[[as.character(used_pch[i])]]
}
colour_data <- "#239B56"
used_colour <- rep(colour_data, nrow(used))
used_colour[used$reading == "O"] <- "#E67E22"
oldest <- max(used$age_Ma)
start_figure(10, 6.6)
layout(matrix(c(1, 2), ncol = 1), heights = c(1, 0.28))
par(mar = c(3.8, 4.2, 3.2, 1), mgp = c(2.3, 0.7, 0))
plot(NA, xlim = c(0, 1), ylim = c(48, 125), log = "y", xaxs = "i", xaxt = "n", yaxt = "n", xlab = "Age (Ma)",
     ylab = "k (arcsec/yr, log scale)")
axis_time(FALSE)
time_background()
c4 <- curve_all[curve_all$age_Ma <= 2600, ]
polygon(tx(c(c4$age_Ma, rev(c4$age_Ma))), c(c4$q025, rev(c4$q975)), col = "#D3540030", border = NA)
lines(tx(c4$age_Ma[c4$age_Ma <= oldest]), c4$median[c4$age_Ma <= oldest], lwd = 1.6, col = "#D35400")
lines(tx(c4$age_Ma[c4$age_Ma >= oldest]), c4$median[c4$age_Ma >= oldest], lwd = 1.4, lty = 2, col = "#D35400")
cs <- curve_strong[curve_strong$age_Ma <= max(used$age_Ma[!weak]), ]
lines(tx(cs$age_Ma), cs$q025, lty = 3, lwd = 0.8, col = "#6C3483")
lines(tx(cs$age_Ma), cs$q975, lty = 3, lwd = 0.8, col = "#6C3483")
lines(tx(cs$age_Ma), cs$median, lwd = 1.3, lty = 5, col = "#6C3483")
abline(h = k_now, lty = 4, col = "grey40")
arrows(tx(used$age_Ma), used$main_k - used$main_sd, tx(used$age_Ma), used$main_k + used$main_sd, angle = 90,
       code = 3, length = 0.012, col = used_colour)
points(tx(used$age_Ma), used$main_k, pch = used_pch, col = used_colour, bg = "white", cex = 1)
box()
u <- par("usr")
gts_bar(10^u[4] * 1.005, 10^u[4] * 1.10)
par(mar = c(0, 0, 0, 0))
plot.new()
# one legend entry per kind of symbol in the panel: colour = reading, shape = method of the published estimate
# (circle: TimeOptB, triangle: TimeOptMCMC, square: TimeOptBMCMC), open = weak
legend("center", ncol = 2, bty = "n", cex = 0.72,
       pch = c(16, 17, 1, 2, 2, 0, NA, NA, NA, NA),
       col = c(colour_data, colour_data, colour_data, colour_data, "#E67E22", "#E67E22", "black", "#D35400",
               "#6C3483", "grey45"),
       lty = c(NA, NA, NA, NA, NA, NA, 1, 1, 5, 2), lwd = c(NA, NA, NA, NA, NA, NA, 1.4, 1.6, 1.3, 1),
       legend = c("Set by the data, strong; published with TimeOptB",
                  "Set by the data, strong; published with TimeOptMCMC",
                  "Set by the data, weak; published with TimeOptB", "Set by the data, weak; published with TimeOptMCMC",
                  "Set by an observation: Dales Gorge (published with TimeOptMCMC)",
                  "Set by an observation: Hakatai (published with TimeOptBMCMC)",
                  "Farhat et al. (2022), with envelope",
                  "This study: k(t) from these estimates (median, 95%; weak ones penalised)",
                  "Same, strong readings only (dotted: 95%)", "TimeOptB prior, 2 SD"))
end_figure("Figure_S2")
