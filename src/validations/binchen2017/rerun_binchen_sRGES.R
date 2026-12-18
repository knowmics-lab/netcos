# Re-executes the driver of Bin Chen 2017's sRGES_all_cmpds.R verbatim and
# compares its output with the per-drug sRGES file of the authors' data bundle.
#
# External check on the Python port in src/sRGES.py: the R here sources Chen's
# own getsRGES, merge, tapply and plyr::ddply, so an agreement establishes that
# the Python reproduction is not an artefact of the port. It also prints the
# diff vector in the order R itself assigns, which is what the integer indexing
# of getsRGES selects from.
#
# Inputs : <bundle>/<cancer>/all_lincs_score.csv, lincs_cancer_sRGES.csv,
#          cell_line_<cancer>_tacle.csv and <bundle>/raw/cell_line_lincs_ccle.csv
#          for the cancers in the loop below.
# Outputs: none. Everything is printed; the data bundle is never written to.
#
# Usage  : Rscript validations/binchen2017/rerun_binchen_sRGES.R
#
# Paths are literal because this is a transcription of third-party R and
# cannot import conf.py; `bundle` below mirrors conf.BC_DISEASE_DATA.

library("plyr")
bundle <- "/home/signorini/data/BinChen2017/data/data"
cat("LC_COLLATE =", Sys.getlocale("LC_COLLATE"), "\n")

getsRGES <- function(RGES, cor, pert_dose, pert_time, diff, max_cor){
  sRGES <- RGES
  pert_time <- ifelse(pert_time < 24, "short", "long")
  pert_dose <- ifelse(pert_dose < 10, "low", "high")
  if (pert_time == "short" & pert_dose == "low"){ sRGES <- sRGES + diff[4] }
  if (pert_dose ==  "low" & pert_time == "long"){ sRGES <- sRGES + diff[2] }
  if (pert_dose ==  "high" & pert_time == "short"){ sRGES <- sRGES + diff[1] }
  return(sRGES * cor/max_cor)
}

for (cancer in c("LIHC","BRCA","COAD")) {
  lincs_drug_prediction <- read.csv(file.path(bundle, cancer, "all_lincs_score.csv"))
  s <- subset(lincs_drug_prediction, pert_dose > 0 & pert_time %in% c(6, 24))
  p <- merge(s, s, by=c("pert_iname", "cell_id"))
  p <- subset(p, id.x != id.y & pert_time.x == 24 & pert_dose.x == 10)
  p$cmap_diff <- p$cmap_score.x - p$cmap_score.y
  p$dose_bin  <- ifelse(p$pert_dose.y < 10, "low", "high")
  diff <- tapply(p$cmap_diff, paste(p$dose_bin, p$pert_time.y), mean)
  cat("\n==", cancer, "== diff vector as R orders it:\n"); print(diff)

  ccle_lincs <- read.csv(file.path(bundle, "raw", "cell_line_lincs_ccle.csv"))
  clc <- read.csv(file.path(bundle, cancer, paste0("cell_line_", cancer, "_tacle.csv")))
  clc <- merge(clc, ccle_lincs, by.x="Cell.line.primary.name", by.y="ccle_cell_line_name")
  pred <- merge(lincs_drug_prediction, clc, by.x="cell_id", by.y="lincs_cell_id")
  pred$RGES <- sapply(1:nrow(pred), function(i)
      getsRGES(pred$cmap_score[i], pred$cor[i], pred$pert_dose[i], pred$pert_time[i],
               diff, max(pred$cor)))
  cmpd_freq <- table(pred$pert_iname)
  pred <- subset(pred, pert_iname %in% names(cmpd_freq[cmpd_freq>0]))
  pm <- ddply(pred, .(pert_iname), summarise, mean=mean(RGES), n=length(RGES),
              median=median(RGES), sd=sd(RGES))
  pm$sRGES <- pm$mean

  ref <- read.csv(file.path(bundle, cancer, "lincs_cancer_sRGES.csv"))
  m <- merge(pm, ref, by="pert_iname", suffixes=c(".rerun", ".bundle"))
  cat(sprintf("nrow(pred)=%d drugs=%d joined=%d max|d|=%.3e n_mismatch=%d\n",
      nrow(pred), nrow(pm), nrow(m),
      max(abs(m$sRGES.rerun - m$sRGES.bundle)),
      sum(m$n.rerun != m$n.bundle)))
}
