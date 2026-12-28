# 04_thresholds.R
# How much of the result the thresholds carry. The comparison of script 01 is
# repeated across false discovery rates crossed with amplitude cutoffs.
#
# In compareRhythms a gene counts as rhythmic in a condition when its fitted
# amplitude exceeds the amplitude cutoff, so the "loss" category is empty when
# the cutoff is 0. That follows from the definition and is not a finding. The
# grid shows how the number of genes called lost depends on the cutoff.
#
# Input : data/GSE132625_Matched_mismatched_count.txt
# Output: results/threshold_sensitivity.csv

library(compareRhythms)

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)

d <- read.delim(file.path(data_dir, "GSE132625_Matched_mismatched_count.txt"),
                check.names = FALSE)
counts <- as.matrix(d[, -1]); rownames(counts) <- d[[1]]
cols <- colnames(counts)

day <- as.numeric(sub("^.*_D(\\d)T.*$",              "\\1", cols))
hh  <- as.numeric(sub("^.*_D\\dT(\\d{2})\\d{2}_.*$", "\\1", cols))
mm  <- as.numeric(sub("^.*_D\\dT\\d{2}(\\d{2})_.*$", "\\1", cols))
hours <- (day - 1) * 24 + hh + mm / 60

info <- data.frame(
  time  = hours - min(hours),
  group = factor(sub("^(Matched|Mismatched)_.*$", "\\1", cols),
                 levels = c("Matched", "Mismatched")))

keep <- rowMeans(counts) >= 10
cats <- c("same", "change", "loss", "gain")
out  <- NULL

for (fdr in c(0.01, 0.05, 0.10)) for (amp in c(0.0, 0.25, 0.5, 0.75, 1.0)) {
  res <- compareRhythms(counts[keep, ], exp_design = info, period = 24,
                        method = "voom",
                        rhythm_fdr = fdr, compare_fdr = fdr, amp_cutoff = amp,
                        just_classify = TRUE)
  tb  <- table(res$category)
  row <- setNames(rep(0L, 4), cats); row[names(tb)] <- as.integer(tb)
  out <- rbind(out, data.frame(rhythm_fdr = fdr, compare_fdr = fdr, amp_cutoff = amp,
                               same = row["same"], change = row["change"],
                               loss = row["loss"], gain = row["gain"],
                               total_rhythmic = sum(row),
                               loss_pct_of_matched = 100 * row["loss"] / (row["same"] + row["change"] + row["loss"]),
                               row.names = NULL))
  cat(sprintf("fdr %.2f  amp %.2f | same %4d  change %4d  loss %4d  gain %3d | loss %.1f%% of rhythmic in matched\n",
              fdr, amp, row["same"], row["change"], row["loss"], row["gain"],
              100 * row["loss"] / (row["same"] + row["change"] + row["loss"])))
}

write.csv(out, file.path(out_dir, "threshold_sensitivity.csv"), row.names = FALSE)
