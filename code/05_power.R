# 05_power.R
# Figure 1D. For each design, the effect size detectable at 80% power given its
# own sampling times, against the effect size actually present in the data.
# Effect size r is the cosinor amplitude divided by the standard deviation of the noise.
#
# The power of the cosinor F test (2 and n - 3 degrees of freedom) is computed
# exactly from the noncentral F distribution, using the time of every sample and
# averaging over all peak phases. The noncentrality parameter is
#   lambda = r^2 * u' S u,  u = (cos phi, sin phi),  S = Z'Z,
# where Z holds the cosine and sine of the sampling times with their means removed.
# This makes no assumption that the design is centred. CircaPower is run
# alongside as a cross-check: its noncentrality parameter assumes a centred
# design (Westermark 2025, Stat Med, doi:10.1002/sim.70044).
#
# Inputs : data/GSE132625_Matched_mismatched_count.txt
#          data/GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt
#          metadata/GSE145855_samples.csv
# Output : results/power_table.csv (read by 06_figure1.py), printed table
#
# remotes::install_github("circaPower/CircaPower")

library(CircaPower)

data_dir <- "../data"
map_file <- "../metadata/GSE145855_samples.csv"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)

exact_power <- function(t, r, period = 24, alpha = 0.05, nphase = 360) {
  n <- length(t)
  c1 <- cos(2 * pi * t / period); s1 <- sin(2 * pi * t / period)
  S  <- crossprod(cbind(c1 - mean(c1), s1 - mean(s1)))
  crit <- qf(1 - alpha, 2, n - 3)
  ph  <- (seq_len(nphase) - 1) / nphase * 2 * pi
  lam <- vapply(ph, function(p) { u <- c(cos(p), sin(p)); r^2 * drop(t(u) %*% S %*% u) }, 0)
  mean(pf(crit, 2, n - 3, ncp = lam, lower.tail = FALSE))
}
exact_r80 <- function(t, ...) uniroot(function(r) exact_power(t, r, ...) - 0.8, c(0.05, 6))$root

# median effect size present in the data: amplitude over residual standard
# deviation from a cosinor fit, median over ALL genes passing the expression
# filter (not only genes called rhythmic, which would be circular)
est_r <- function(expr, t, period = 24) {
  X   <- cbind(1, cos(2 * pi * t / period), sin(2 * pi * t / period))
  fit <- lm.fit(X, t(expr))
  amp <- sqrt(fit$coefficients[2, ]^2 + fit$coefficients[3, ]^2)
  sdr <- sqrt(colSums(fit$residuals^2) / (length(t) - 3))
  r   <- amp / sdr
  quantile(r[is.finite(r)], 0.5, na.rm = TRUE)
}

rows <- list()
report <- function(expr, t, label, period = 24) {
  cts <- sort(unique(round(t %% period, 2)))
  rq  <- unname(est_r(expr, t, period))
  cp_pw  <- CircaPower(n = length(t), r = rq,  cts = cts, period = period)$power
  cp_r80 <- CircaPower(n = length(t), power = 0.8, cts = cts, period = period)$r
  ex_pw  <- exact_power(t, rq, period)
  ex_r80 <- exact_r80(t, period = period)
  cat(sprintf("%-22s n=%3d  span=%4.1f h  r=%.2f | exact: power=%.2f r80=%.2f | CircaPower: power=%.2f r80=%.2f\n",
              label, length(t), diff(range(t)), rq, ex_pw, ex_r80, cp_pw, cp_r80))
  rows[[label]] <<- data.frame(design = label, n = length(t), span_h = diff(range(t)),
                               r_median = rq, power_exact = ex_pw, r80_exact = ex_r80,
                               power_circapower = cp_pw, r80_circapower = cp_r80)
}

# ---- Subudhi (counts) ----
d <- read.delim(file.path(data_dir, "GSE132625_Matched_mismatched_count.txt"),
                check.names = FALSE)
m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; cols <- colnames(m)
m <- m[rowMeans(m) >= 10, ]
lcpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
day <- as.numeric(sub("^.*_D(\\d)T.*$",              "\\1", cols))
hh  <- as.numeric(sub("^.*_D\\dT(\\d{2})\\d{2}_.*$", "\\1", cols))
mm  <- as.numeric(sub("^.*_D\\dT\\d{2}(\\d{2})_.*$", "\\1", cols))
h   <- (day - 1) * 24 + hh + mm / 60; h <- h - min(h)
g   <- sub("^(Matched|Mismatched)_.*$", "\\1", cols)
for (k in c("Matched", "Mismatched")) report(lcpm[, g == k], h[g == k], paste("Subudhi", k))

# ---- Rijo-Ferreira (RPKM) ----
r2  <- read.delim(file.path(data_dir, "GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt"),
                  check.names = FALSE)
map <- read.csv(map_file, stringsAsFactors = FALSE)
M   <- as.matrix(r2[, grep("_RPKM$", colnames(r2))]); rownames(M) <- r2$Geneid

sets <- list(
  "RF WT, DD"            = map$group == "WT"         & map$light == "DD" &
                           map$feed == "ad_libitum"  & map$pool  == "single",
  "RF arrhythmic, DD"    = map$group == "Arrhythmic" & map$light == "DD",
  "RF long-period, DD"   = map$group == "LongPeriod" & map$light == "DD",
  "RF night-fed"         = map$group == "WT" & map$light == "LD" & map$feed == "nighttime_fed",
  "RF spread-fed"        = map$group == "WT" & map$light == "LD" & map$feed == "spread-out_fed")

for (nm in names(sets)) {
  s  <- map[sets[[nm]], ]
  X  <- M[, s$column, drop = FALSE]
  kp <- rowMeans(X) >= 1
  report(log2(X[kp, ] + 1), s$time, nm)
}

out <- do.call(rbind, rows); rownames(out) <- NULL
write.csv(out, file.path(out_dir, "power_table.csv"), row.names = FALSE)
