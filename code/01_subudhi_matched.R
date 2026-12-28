# 01_subudhi_matched.R
# Rung 3 of Figure 1A: differential rhythmicity between parasites in matched
# and in 12 h mismatched hosts, with both conditions fitted in one model.
#
# Input : data/GSE132625_Matched_mismatched_count.txt   (NCBI GEO, GSE132625)
# Output: results/subudhi_matched_result.csv
#
# remotes::install_github("bharathananth/compareRhythms")

library(compareRhythms)

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)
out_file <- file.path(out_dir, "subudhi_matched_result.csv")

d <- read.delim(file.path(data_dir, "GSE132625_Matched_mismatched_count.txt"),
                check.names = FALSE)
counts <- as.matrix(d[, -1]); rownames(counts) <- d[[1]]
cols <- colnames(counts)

group <- factor(sub("^(Matched|Mismatched)_.*$", "\\1", cols),
                levels = c("Matched", "Mismatched"))
cat("samples per group:\n"); print(table(group))

# sampling time is encoded in the sample name as _D<day>T<hhmm>_
day <- as.numeric(sub("^.*_D(\\d)T.*$",              "\\1", cols))
hh  <- as.numeric(sub("^.*_D\\dT(\\d{2})\\d{2}_.*$", "\\1", cols))
mm  <- as.numeric(sub("^.*_D\\dT\\d{2}(\\d{2})_.*$", "\\1", cols))
hours <- (day - 1) * 24 + hh + mm / 60

info <- data.frame(time = hours - min(hours), group = group)

keep <- rowMeans(counts) >= 10
cat("genes kept:", sum(keep), "of", nrow(counts), "\n")

res <- compareRhythms(counts[keep, ], exp_design = info, period = 24,
                      method = "voom",
                      rhythm_fdr = 0.05, compare_fdr = 0.05, amp_cutoff = 0.5,
                      just_classify = FALSE)

print(table(res$category))
write.csv(res, out_file, row.names = FALSE)
cat("written:", out_file, "\n")

# phase and amplitude summary over genes rhythmic in both conditions.
# compareRhythms reports phase in RADIANS; convert and wrap to -12..+12 h.
both <- res$rhythmic_in_Matched & res$rhythmic_in_Mismatched
h1 <- res$Matched_phase[both]    / (2 * pi) * 24
h2 <- res$Mismatched_phase[both] / (2 * pi) * 24
dphi <- (h2 - h1 + 12) %% 24 - 12
cat(sprintf("\nrhythmic in both: %d\n", sum(both)))
cat(sprintf("median phase shift: %+.2f h | within +-3 h: %.1f%% | between -9 and -3 h: %.1f%%\n",
            median(dphi), 100 * mean(abs(dphi) < 3), 100 * mean(dphi > -9 & dphi < -3)))
cat(sprintf("median amplitude %.2f -> %.2f (ratio %.2f)\n",
            median(res$Matched_amp[both]), median(res$Mismatched_amp[both]),
            median(res$Mismatched_amp[both]) / median(res$Matched_amp[both])))
