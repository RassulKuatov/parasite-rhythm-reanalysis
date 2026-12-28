# 03_rijoferreira.R
# Three host manipulations from one experiment, plus the resampling control
# that produces Figure 1B.
#
# Inputs : data/GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt  (NCBI GEO, GSE145855)
#          metadata/GSE145855_samples.csv  (sample table parsed from the series matrix)
# Outputs: results/rf_arrhythmic.csv, rf_longperiod.csv, rf_feeding.csv, rf_resampling.csv
#
# Only RPKM values are public for this series, so the model-selection method is
# used rather than the voom method of scripts 01 and 02.

library(compareRhythms)

data_dir <- "../data"
map_file <- "../metadata/GSE145855_samples.csv"
out_dir  <- "../results"
dir.create(out_dir, showWarnings = FALSE)

r  <- read.delim(file.path(data_dir, "GSE145855_PChabaudi_Ferreira_RPKM_All_203Samples.txt"),
                 check.names = FALSE)
mp <- read.csv(map_file, stringsAsFactors = FALSE)

sc  <- grep("_RPKM$", colnames(r), value = TRUE)   # 5 annotation columns are not samples
raw <- as.matrix(r[, sc]); rownames(raw) <- r$Geneid
mat <- log2(raw + 1)
cat("genes:", nrow(mat), " samples:", ncol(mat), "\n")

pick <- function(e) mp$column[with(mp, eval(parse(text = e)))]
wt     <- pick('group=="WT"         & light=="DD" & feed=="ad_libitum" & pool=="single"')
arr    <- pick('group=="Arrhythmic" & light=="DD"')
lp     <- pick('group=="LongPeriod" & light=="DD"')
night  <- pick('group=="WT" & light=="LD" & feed=="nighttime_fed"')
spread <- pick('group=="WT" & light=="LD" & feed=="spread-out_fed"')

run_pair <- function(c1, c2, n1, n2, outfile = NULL, quiet = FALSE) {
  c1 <- c1[c1 %in% colnames(mat)]; c2 <- c2[c2 %in% colnames(mat)]
  # the expression filter is applied to the samples of THIS contrast only,
  # so the number of genes tested differs between contrasts
  keep <- rowMeans(raw[, c(c1, c2), drop = FALSE]) >= 1
  info <- data.frame(
    time  = c(mp$time[match(c1, mp$column)], mp$time[match(c2, mp$column)]),
    group = factor(c(rep(n1, length(c1)), rep(n2, length(c2))), levels = c(n1, n2)))
  res <- compareRhythms(mat[keep, c(c1, c2)], exp_design = info, period = 24,
                        method = "mod_sel", amp_cutoff = 0.5, just_classify = FALSE)
  tb <- table(res$category)
  if (!quiet) {
    cat("\n==", n1, "vs", n2, ":", length(c1), "vs", length(c2),
        "samples | genes in", sum(keep), "| classified", nrow(res), "\n")
    print(tb)
  }
  if (!is.null(outfile)) write.csv(res, outfile, row.names = FALSE)
  tb
}

invisible(run_pair(wt,    arr,    "WT",    "Arrhythmic", file.path(out_dir, "rf_arrhythmic.csv")))
invisible(run_pair(wt,    lp,     "WT",    "LongPeriod", file.path(out_dir, "rf_longperiod.csv")))
invisible(run_pair(night, spread, "Night", "Spread",     file.path(out_dir, "rf_feeding.csv")))

# ---- resampling control ------------------------------------------------
# The wild-type group has 57 samples over 72 h, the arrhythmic group 20 over 44 h.
# Draw the wild-type group down to the same size and span and repeat, ten times.
# The seed is fixed so every draw in the paper can be reproduced exactly.
arr_t <- mp$time[match(arr[arr %in% colnames(mat)], mp$column)]
elig  <- wt[wt %in% colnames(mat)]
elig  <- elig[mp$time[match(elig, mp$column)] <= max(arr_t)]
cat("\nwild-type samples inside the arrhythmic span:", length(elig),
    "| drawing", length(arr_t), "each time\n")

cats <- c("same", "change", "loss", "gain", "arrhy"); M <- NULL
for (s in 1:10) {
  set.seed(s)
  tb  <- run_pair(sample(elig, length(arr_t)), arr, "WT", "Arrhythmic", quiet = TRUE)
  row <- setNames(rep(0L, 5), cats); row[names(tb)] <- as.integer(tb)
  M   <- rbind(M, row)
  cat(sprintf("seed %2d | same %4d  change %4d  loss %4d  gain %3d  arrhy %4d\n",
              s, row["same"], row["change"], row["loss"], row["gain"], row["arrhy"]))
}
M <- as.data.frame(M); M$seed <- 1:10
write.csv(M[, c("seed", cats)], file.path(out_dir, "rf_resampling.csv"), row.names = FALSE)

rh <- as.matrix(M[, c("same", "change", "loss", "gain")])
pc <- rh / rowSums(rh) * 100
cat("\n-- as % of genes rhythmic in at least one group --\n")
for (k in c("same", "change", "loss"))
  cat(sprintf("%-7s median %.1f%%   range %.1f-%.1f%%\n",
              k, median(pc[, k]), min(pc[, k]), max(pc[, k])))
