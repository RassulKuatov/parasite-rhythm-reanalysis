# 02_subudhi_sr10ko.R
# A second contrast with identical sampling in both groups: wild-type parasites
# against the SR10 knockout, sampled at the same times. It serves as a reference
# for how much change the method reports when the design is balanced. It is not
# a no-change control: the original authors report that the knockout shortens
# the cycle by 2 to 3 h and weakens the rhythm of about a fifth of the genes,
# so some change is expected. The script therefore prints the median amplitude
# in each group next to the phase shift.
#
# Input : data/GSE132643_Pchabaudi_wild_sr10ko.counts.txt   (NCBI GEO, GSE132643)
# Output: results/subudhi_sr10ko_result.csv

library(compareRhythms)

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)
out_file <- file.path(out_dir, "subudhi_sr10ko_result.csv")

d <- read.delim(file.path(data_dir, "GSE132643_Pchabaudi_wild_sr10ko.counts.txt"),
                check.names = FALSE)
counts <- as.matrix(d[, -1]); rownames(counts) <- d[[1]]
cols <- colnames(counts)

group <- factor(sub("^(Pchwild|PchSR10KO)_.*$", "\\1", cols),
                levels = c("Pchwild", "PchSR10KO"))
cat("samples per group:\n"); print(table(group))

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

both <- res$rhythmic_in_Pchwild & res$rhythmic_in_PchSR10KO
h1 <- res$Pchwild_phase[both]   / (2 * pi) * 24
h2 <- res$PchSR10KO_phase[both] / (2 * pi) * 24
dphi <- (h2 - h1 + 12) %% 24 - 12
cat(sprintf("\nrhythmic in both: %d | median phase shift %+.2f h | within +-3 h: %.1f%%\n",
            sum(both), median(dphi), 100 * mean(abs(dphi) < 3)))
cat(sprintf("median amplitude %.2f -> %.2f (ratio %.2f)\n",
            median(res$Pchwild_amp[both]), median(res$PchSR10KO_amp[both]),
            median(res$PchSR10KO_amp[both]) / median(res$Pchwild_amp[both])))
