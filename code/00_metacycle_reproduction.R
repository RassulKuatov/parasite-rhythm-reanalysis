# 00_metacycle_reproduction.R
# Rung 1 of Figure 1A: reproduce the detection rule used in the original study
# (a gene counts as rhythmic when JTK_CYCLE and ARSER both call it so), then
# compare the two gene lists.
#
# Input : data/GSE132625_Matched_mismatched_count.txt   (NCBI GEO, GSE132625)
# Output: printed counts; results/metacycle_rhythmic.csv
#
# install.packages("MetaCycle")

library(MetaCycle)

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)
counts_file <- file.path(data_dir, "GSE132625_Matched_mismatched_count.txt")

d <- read.delim(counts_file, check.names = FALSE)
counts <- as.matrix(d[, -1]); rownames(counts) <- d[[1]]
cols <- colnames(counts)
grp  <- sub("^(Matched|Mismatched)_.*$", "\\1", cols)

keep <- rowMeans(counts) >= 10
counts <- counts[keep, ]
cat("genes kept (mean count >= 10):", nrow(counts), "\n")

lcpm <- log2(t(t(counts) / colSums(counts)) * 1e6 + 1)
dir.create(file.path(out_dir, "mc_tmp"), showWarnings = FALSE)

flags <- list()
for (g in c("Matched", "Mismatched")) {
  cc  <- cols[grp == g]
  day <- as.numeric(sub("^.*_D(\\d)T.*$",              "\\1", cc))
  hh  <- as.numeric(sub("^.*_D\\dT(\\d{2})\\d{2}_.*$", "\\1", cc))
  mm  <- as.numeric(sub("^.*_D\\dT\\d{2}(\\d{2})_.*$", "\\1", cc))
  h   <- (day - 1) * 24 + hh + mm / 60

  # The real sampling times are not exact multiples of the nominal interval.
  # Rounding them collapses two distinct occasions into one, which makes
  # meta2d fail, so nominal time comes from the RANK of the sampling occasion.
  occ <- match(h, sort(unique(h)))
  tp  <- (occ - 1) * 3

  cat("\n==", g, ": samples", length(cc), "| occasions", length(unique(tp)), "\n")

  # JTK_CYCLE runs on all samples, replicates included.
  f1 <- file.path(out_dir, "mc_tmp", paste0(g, "_jtk.csv"))
  write.csv(data.frame(ID = rownames(lcpm), lcpm[, cc, drop = FALSE], check.names = FALSE),
            f1, row.names = FALSE)
  mj <- meta2d(infile = f1, filestyle = "csv", outdir = file.path(out_dir, "mc_tmp"),
               timepoints = tp, cycMethod = "JTK", minper = 21, maxper = 27,
               outIntegration = "noIntegration", outputFile = FALSE)

  # ARSER returns nothing when replicates are present, so it runs on
  # replicate-averaged series. This is why the two methods get different inputs.
  ut  <- sort(unique(tp))
  avg <- sapply(ut, function(k) rowMeans(lcpm[, cc[tp == k], drop = FALSE]))
  colnames(avg) <- paste0("T", ut)
  f2 <- file.path(out_dir, "mc_tmp", paste0(g, "_ars.csv"))
  write.csv(data.frame(ID = rownames(avg), avg, check.names = FALSE), f2, row.names = FALSE)
  ma <- meta2d(infile = f2, filestyle = "csv", outdir = file.path(out_dir, "mc_tmp"),
               timepoints = ut, cycMethod = "ARS", minper = 21, maxper = 27,
               outIntegration = "noIntegration", outputFile = FALSE)

  stopifnot(identical(mj$JTK$CycID, ma$ARS$CycID))
  jtk <- mj$JTK$ADJ.P < 0.05
  ars <- ma$ARS$pvalue < 0.05
  jtk[is.na(jtk)] <- FALSE; ars[is.na(ars)] <- FALSE
  cat("  JTK:", sum(jtk), "| ARSER:", sum(ars), "| both:", sum(jtk & ars), "\n")
  flags[[g]] <- jtk & ars
}

rm_ <- flags[["Matched"]]; rx_ <- flags[["Mismatched"]]
cat("\n-- Venn comparison of the two lists --\n")
cat("  rhythmic matched      :", sum(rm_), "\n")
cat("  rhythmic mismatched   :", sum(rx_), "\n")
cat("  rhythmic in both      :", sum(rm_ &  rx_), "\n")
cat("  matched only ('lost') :", sum(rm_ & !rx_), "\n")
cat("  as % of matched       :", sprintf("%.1f%%", 100 * sum(rm_ & !rx_) / sum(rm_)), "\n")

write.csv(data.frame(id = rownames(lcpm), rhythmic_matched = rm_, rhythmic_mismatched = rx_),
          file.path(out_dir, "metacycle_rhythmic.csv"), row.names = FALSE)
