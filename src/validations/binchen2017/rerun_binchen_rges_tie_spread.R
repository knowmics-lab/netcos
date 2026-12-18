# Measures the run-to-run spread of Bin Chen 2017's own per-instance RGES.
#
# RGES_computation_cmpd_all.R ranks each drug signature with
# rank(-1 * z, ties.method = "random") and sets no seed, while the published
# landmark z-score matrix is rounded to four decimals and clipped at +-10, so
# roughly 30 of its 978 values per signature are tied. His per-instance scores
# therefore change from run to run. This script re-runs his own cmap_score_new
# on his own inputs under two RNG states and reports, for a random subsample of
# signatures, how often each run reproduces the published all_lincs_score.csv
# and how often the two runs agree with each other. That rate is the ceiling any
# reimplementation can reach.
#
# Inputs : <bundle>/raw/lincs/lincs_signatures_cmpd_landmark.RData,
#          <bundle>/<cancer>/<cancer>_sig.csv, <bundle>/<cancer>/all_lincs_score.csv,
#          and cmap_score_new from the authors' core_functions.R.
# Outputs: none. Everything is printed; no input is written to.
#
# Usage  : Rscript validations/binchen2017/rerun_binchen_rges_tie_spread.R
#
# Paths are literal because this sources third-party R and cannot import
# conf.py; `bundle` mirrors conf.BC_DISEASE_DATA and `src` the fetched sources.

bundle <- "/home/signorini/data/BinChen2017/data/data"
src <- "/home/signorini/binchen_review/sources/chen2017_code/RGES_paper_code_2017"
# cmap_score_new occupies the first 77 lines of core_functions.R; the rest of
# that file needs a database connection we do not have.
source(textConnection(paste(readLines(file.path(src, "core_functions.R"))[1:77],
                            collapse = "\n")))
load(file.path(bundle, "raw", "lincs", "lincs_signatures_cmpd_landmark.RData"))
gene.list <- rownames(lincs_signatures)

N_SAMPLE <- 5000
SEEDS <- c(101, 202)

for (cancer in c("LIHC", "BRCA", "COAD")) {
  sig <- read.csv(file.path(bundle, cancer, paste0(cancer, "_sig.csv")))
  dzs <- subset(sig, !is.na(landmark))
  dz_genes_up   <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange > 0]))
  dz_genes_down <- data.frame(GeneID = as.character(dzs$GeneID[dzs$log2FoldChange < 0]))
  ref <- read.csv(file.path(bundle, cancer, "all_lincs_score.csv"),
                  colClasses = c(id = "character"))
  set.seed(11)
  idx <- sample(nrow(ref), N_SAMPLE)
  ids <- ref$id[idx]
  published <- ref$cmap_score[idx]

  runs <- list()
  for (seed in SEEDS) {
    set.seed(seed)
    runs[[as.character(seed)]] <- sapply(ids, function(sid) {
      ces <- data.frame(gene.list,
                        rank(-1 * lincs_signatures[, sid], ties.method = "random"))
      colnames(ces) <- c("ids", "rank")
      cmap_score_new(dz_genes_up, dz_genes_down, ces)
    })
  }
  a <- runs[[1]]; b <- runs[[2]]
  cat(sprintf(
    paste0("%s  n=%d | run A vs published: exact=%d (%.2f%%) max|d|=%.3e",
           " | run B vs published: exact=%d (%.2f%%) max|d|=%.3e",
           " | run A vs run B: exact=%d (%.2f%%) max|d|=%.3e\n"),
    cancer, N_SAMPLE,
    sum(abs(a - published) < 1e-12), 100 * mean(abs(a - published) < 1e-12),
    max(abs(a - published)),
    sum(abs(b - published) < 1e-12), 100 * mean(abs(b - published) < 1e-12),
    max(abs(b - published)),
    sum(abs(a - b) < 1e-12), 100 * mean(abs(a - b) < 1e-12), max(abs(a - b))))
}
