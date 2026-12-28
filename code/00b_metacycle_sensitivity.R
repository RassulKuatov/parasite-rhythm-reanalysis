# 00b_metacycle_sensitivity.R
# How much does the first bar of Figure 1A depend on the detection settings?
#
# The first bar is the share of genes rhythmic in matched hosts that are not
# rhythmic in mismatched hosts, when "rhythmic" means that JTK_CYCLE and ARSER
# both call the gene rhythmic (adjusted p < 0.05 for JTK_CYCLE, p < 0.05 for
# ARSER). The original study fitted a fixed 24 h period to TMM-normalised voom
# values, after its own expression filter. Script 00 uses log2 CPM, a
# mean-count filter and a period window of 21 to 27 h. This script crosses the
# two choices, so that the dependence can be read off directly:
#
#   1  log2 CPM, mean count >= 10   | period window 21-27 h   (same as script 00)
#   2  log2 CPM, mean count >= 10   | fixed period 24 h
#   3  TMM + voom, authors' filter  | fixed period 24 h
#   4  TMM + voom, authors' filter  | period window 21-27 h
#
# Authors' filter: counts per million >= 1 in at least 30% of the libraries of
# at least one condition (the filter described in the original study).
# Setting 1 should reproduce script 00 exactly: 2820 / 1937 / 1376 genes.
#
# Input : data/GSE132625_Matched_mismatched_count.txt   (NCBI GEO, GSE132625)
# Output: results/metacycle_sensitivity.csv, one row per setting
# Time  : about 7 minutes per setting (ARSER is the slow step), about 30 in all.
#         To run only some settings, give their numbers on the command line
#         (Rscript 00b_metacycle_sensitivity.R 3 4); in Colab leave it empty.
#
# install.packages("MetaCycle")
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("edgeR", "limma"))

suppressMessages({ library(MetaCycle); library(edgeR); library(limma) })

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)
args <- commandArgs(TRUE)
only <- if (length(args)) as.integer(args) else 1:4

settings <- data.frame(
  id    = 1:4,
  label = c("log2 CPM, mean count >= 10 | window 21-27 h",
            "log2 CPM, mean count >= 10 | fixed 24 h",
            "TMM + voom, authors' filter | fixed 24 h",
            "TMM + voom, authors' filter | window 21-27 h"),
  norm  = c("lcpm", "lcpm", "tmm", "tmm"),
  minper = c(21, 24, 24, 21),
  maxper = c(27, 24, 24, 27),
  stringsAsFactors = FALSE)

d <- read.delim(file.path(data_dir, "GSE132625_Matched_mismatched_count.txt"), check.names = FALSE)
counts_all <- as.matrix(d[, -1]); rownames(counts_all) <- d[[1]]
cols <- colnames(counts_all)
grp  <- sub("^(Matched|Mismatched)_.*$", "\\1", cols)

# Normalised log-scale expression for one normalisation choice.
expression_matrix <- function(norm) {
  if (norm == "lcpm") {
    counts <- counts_all[rowMeans(counts_all) >= 10, ]
    return(log2(t(t(counts) / colSums(counts)) * 1e6 + 1))
  }
  cpm0 <- t(t(counts_all) / colSums(counts_all)) * 1e6
  keep <- rowSums(sapply(c("Matched", "Mismatched"),
                         function(g) rowMeans(cpm0[, grp == g] >= 1) >= 0.30)) >= 1
  y <- DGEList(counts_all[keep, ])
  y <- calcNormFactors(y)
  voom(y, model.matrix(~ 0 + grp), plot = FALSE)$E
}

quiet <- function(expr) { invisible(capture.output(r <- force(expr))); r }

# JTK_CYCLE on all samples; ARSER on replicate-averaged series (ARSER returns
# nothing when replicates are present). Nominal time comes from the rank of the
# sampling occasion, because the real times are not exact multiples of 3 h.
rhythmic_flags <- function(E, g, minper, maxper, tmp) {
  cc  <- cols[grp == g]
  day <- as.numeric(sub("^.*_D(\\d)T.*$",              "\\1", cc))
  hh  <- as.numeric(sub("^.*_D\\dT(\\d{2})\\d{2}_.*$", "\\1", cc))
  mm  <- as.numeric(sub("^.*_D\\dT\\d{2}(\\d{2})_.*$", "\\1", cc))
  h   <- (day - 1) * 24 + hh + mm / 60
  tp  <- (match(h, sort(unique(h))) - 1) * 3

  f1 <- file.path(tmp, paste0(g, "_jtk.csv"))
  write.csv(data.frame(ID = rownames(E), E[, cc, drop = FALSE], check.names = FALSE),
            f1, row.names = FALSE)
  mj <- quiet(meta2d(infile = f1, filestyle = "csv", outdir = tmp, timepoints = tp,
                     cycMethod = "JTK", minper = minper, maxper = maxper,
                     outIntegration = "noIntegration", outputFile = FALSE))

  ut  <- sort(unique(tp))
  avg <- sapply(ut, function(k) rowMeans(E[, cc[tp == k], drop = FALSE]))
  colnames(avg) <- paste0("T", ut)
  f2 <- file.path(tmp, paste0(g, "_ars.csv"))
  write.csv(data.frame(ID = rownames(avg), avg, check.names = FALSE), f2, row.names = FALSE)
  ma <- quiet(meta2d(infile = f2, filestyle = "csv", outdir = tmp, timepoints = ut,
                     cycMethod = "ARS", minper = minper, maxper = maxper,
                     outIntegration = "noIntegration", outputFile = FALSE))

  stopifnot(identical(mj$JTK$CycID, ma$ARS$CycID))
  jtk <- mj$JTK$ADJ.P < 0.05;  jtk[is.na(jtk)] <- FALSE
  ars <- ma$ARS$pvalue < 0.05; ars[is.na(ars)] <- FALSE
  jtk & ars
}

out <- NULL
for (i in only) {
  s <- settings[settings$id == i, ]
  cat("\nSetting", s$id, ":", s$label, "\n")
  E   <- expression_matrix(s$norm)
  tmp <- tempfile("mc_"); dir.create(tmp)
  fm  <- rhythmic_flags(E, "Matched",    s$minper, s$maxper, tmp)
  fx  <- rhythmic_flags(E, "Mismatched", s$minper, s$maxper, tmp)
  row <- data.frame(setting = s$id, label = s$label, genes_tested = nrow(E),
                    rhythmic_matched = sum(fm), rhythmic_mismatched = sum(fx),
                    rhythmic_in_both = sum(fm & fx), matched_only = sum(fm & !fx),
                    lost_percent = round(100 * sum(fm & !fx) / sum(fm), 1))
  print(row, row.names = FALSE)
  out <- rbind(out, row)
}

cat("\n")
print(out, row.names = FALSE)
write.csv(out, file.path(out_dir, if (length(args)) paste0("metacycle_sensitivity_", paste(only, collapse = ""), ".csv")
                                   else "metacycle_sensitivity.csv"), row.names = FALSE)
cat("\nSetting 1 should be 2820 / 1937 / 1376 (script 00).",
    "The original study reported 1765 of 3057 (57.7%).\n")
