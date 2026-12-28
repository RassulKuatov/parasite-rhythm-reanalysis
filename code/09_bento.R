# 09_bento.R
# P. berghei time courses of Bento and colleagues (GSE284425): light-dark (LD)
# against constant darkness (DD). Two experiments were deposited as separate RPKM
# tables; they are combined, with the experiment entered as a batch term.
#
# Part 1  differential rhythmicity with compareRhythms (mod_sel)
# Part 2  the list comparison: cosinor test per condition, unadjusted p < 0.05,
#         and the same at a false discovery rate of 0.05
#
# Inputs : data/GSE284425_PB_1_RPKM.txt, data/GSE284425_PB_2_RPKM.txt  (NCBI GEO, GSE284425)
# Output : results/bento_result.csv  (class of each classified gene)

library(compareRhythms)

data_dir <- "../data"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)
a <- read.delim(file.path(data_dir, "GSE284425_PB_1_RPKM.txt"), check.names = FALSE)
b <- read.delim(file.path(data_dir, "GSE284425_PB_2_RPKM.txt"), check.names = FALSE)
stopifnot(identical(a$Geneid, b$Geneid))

ca <- grep("_RPKM$", colnames(a), value = TRUE)
cb <- grep("_RPKM$", colnames(b), value = TRUE)
raw <- cbind(as.matrix(a[, ca]), as.matrix(b[, cb])); rownames(raw) <- a$Geneid
cols <- colnames(raw)

info <- data.frame(
  time  = as.numeric(sub("^(\\d+)(DD|LD).*$", "\\1", cols)),
  group = factor(sub("^(\\d+)(DD|LD).*$", "\\2", cols), levels = c("LD", "DD")),
  batch = factor(c(rep("exp1", length(ca)), rep("exp2", length(cb)))))
cat("samples:", ncol(raw), "| per experiment:", length(ca), "and", length(cb),
    "| LD", sum(info$group == "LD"), "DD", sum(info$group == "DD"), "\n")

keep <- rowMeans(raw) >= 1
mat  <- log2(raw[keep, ] + 1)
cat("genes:", nrow(raw), "-> kept (mean RPKM >= 1):", sum(keep), "\n")

# ---- Part 1: direct test ------------------------------------------------------
res <- compareRhythms(mat, exp_design = info, period = 24, method = "mod_sel",
                      amp_cutoff = 0.5, just_classify = FALSE)
tb <- table(res$category)
cat("\nclassified:", nrow(res), "| unclassified (best model weight < 0.6):",
    sum(keep) - nrow(res), "\n")
print(tb)
rh <- sum(tb[c("same", "change", "loss", "gain")])
cat(sprintf("rhythmic in at least one condition: %d | unchanged: %d (%.0f%%)\n",
            rh, tb["same"], 100 * tb["same"] / rh))
write.csv(res, file.path(out_dir, "bento_result.csv"), row.names = FALSE)

# ---- Part 2: list comparison --------------------------------------------------
cosinor_p <- function(y, t, bt) {
  X0 <- model.matrix(~ bt)
  X1 <- cbind(X0, cos(2 * pi * t / 24), sin(2 * pi * t / 24))
  f0 <- lm.fit(X0, t(y)); f1 <- lm.fit(X1, t(y))
  rss0 <- colSums(f0$residuals^2); rss1 <- colSums(f1$residuals^2)
  df2 <- length(t) - ncol(X1)
  p <- pf(((rss0 - rss1) / 2) / (rss1 / df2), 2, df2, lower.tail = FALSE)
  p[rss0 == 0] <- 1          # a gene that does not vary at all in this condition is not rhythmic
  p
}
p  <- sapply(c("LD", "DD"), function(g) {
  m <- info$group == g; cosinor_p(mat[, m], info$time[m], info$batch[m]) })
for (lab in c("unadjusted p < 0.05", "FDR < 0.05")) {
  call <- if (lab == "FDR < 0.05") apply(p, 2, p.adjust, method = "BH") < 0.05 else p < 0.05
  L <- call[, "LD"]; D <- call[, "DD"]
  cat(sprintf("\n%s: rhythmic in LD %d, in DD %d, in both %d | called different: %d of %d (%.0f%%)\n",
              lab, sum(L), sum(D), sum(L & D), sum(xor(L, D)), sum(L | D),
              100 * sum(xor(L, D)) / max(1, sum(L | D))))
}
