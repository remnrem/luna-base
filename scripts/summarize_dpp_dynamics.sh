#!/usr/bin/env bash
# Summarize SIGDYN DPP output.  Factors passed to destrat are space-separated.
# Usage: summarize_dpp_dynamics.sh DPP.db [SIGDYN_SIGNAL|.] [OUTPUT_DIR]
set -euo pipefail
if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "Usage: $0 DPP_DB [SIGDYN_SIGNAL|.] [OUTPUT_DIR]" >&2; exit 2
fi
DB=$1; SIGNAL=${2:-.}; OUT=${3:-${DB%.db}.dpp-dynamics}
DESTRAT=${DESTRAT:-destrat}; RSCRIPT=${RSCRIPT:-Rscript}
[[ -f "$DB" ]] || { echo "ERROR: database not found: $DB" >&2; exit 1; }
command -v "$DESTRAT" >/dev/null || { echo "ERROR: destrat not found" >&2; exit 1; }
command -v "$RSCRIPT" >/dev/null || { echo "ERROR: Rscript not found" >&2; exit 1; }
mkdir -p "$OUT"
extract() {
  local file=$1; shift
  echo "Extracting SIGDYN -r $* -> $OUT/$file"
  if ! "$DESTRAT" "$DB" +SIGDYN -r "$@" > "$OUT/$file"; then
    : > "$OUT/$file"; echo "  (stratum unavailable)"
  fi
}
extract ch.tsv CH
extract stage.tsv CH SS
extract stage_region.tsv CH SS REGION
extract cycle.tsv CH C
extract stage_cycle.tsv CH SS C
extract profile.tsv CH VAR QD Q -v OS SS

"$RSCRIPT" --vanilla - "$DB" "$OUT" "$SIGNAL" <<'RSCRIPT'
a <- commandArgs(trailingOnly=TRUE); db <- a[1]; out <- a[2]; signal <- a[3]
readtab <- function(n) {
  p <- file.path(out,n)
  if (!file.exists(p) || file.info(p)$size == 0) return(data.frame())
  tryCatch(read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,comment.char="",
                      na.strings=c("","NA",".")), error=function(e) data.frame())
}
keep <- function(x) {
  if (!nrow(x) || !"CH" %in% names(x) || signal %in% c("",".")) return(x)
  x[as.character(x$CH)==signal,,drop=FALSE]
}
num <- function(x,n) if (n %in% names(x)) suppressWarnings(as.numeric(as.character(x[[n]]))) else rep(NA_real_,nrow(x))
writeif <- function(x,n) if (nrow(x)) write.table(x,file.path(out,n),sep="\t",quote=FALSE,row.names=FALSE,na="")
stat <- function(z) {
  z <- z[is.finite(z)]
  if (!length(z)) return(c(n=0,mean=NA,sd=NA,min=NA,max=NA,range=NA))
  c(n=length(z),mean=mean(z),sd=if(length(z)>1) sd(z) else 0,min=min(z),max=max(z),range=diff(range(z)))
}
ch <- keep(readtab("ch.tsv")); stage <- keep(readtab("stage.tsv")); cycle <- keep(readtab("cycle.tsv"))
stage_cycle <- keep(readtab("stage_cycle.tsv")); profile <- keep(readtab("profile.tsv"))
if (nrow(ch) && all(c("ID","MEAN") %in% names(ch))) {
  nights <- data.frame(ID=as.character(ch$ID),NIGHT_MEAN=num(ch,"MEAN"),stringsAsFactors=FALSE)
} else {
  nights <- data.frame(ID=character(),NIGHT_MEAN=numeric())
}

levels_long <- function(x,f) {
  if (!nrow(x) || !all(c("ID",f,"MEAN") %in% names(x))) return(data.frame())
  z <- data.frame(ID=as.character(x$ID),LEVEL=as.character(x[[f]]),VALUE=num(x,"MEAN"))
  z <- z[is.finite(z$VALUE),]; merge(z,nights,by="ID",all.x=TRUE)
}
subject_summary <- function(z) {
  if (!nrow(z)) return(data.frame())
  z$DEV_FROM_NIGHT_MEAN <- z$VALUE-z$NIGHT_MEAN
  do.call(rbind,lapply(split(z,z$ID),function(d) { s <- stat(d$VALUE)
    data.frame(ID=d$ID[1],N_LEVELS=s["n"],MEAN=s["mean"],SD=s["sd"],MIN=s["min"],MAX=s["max"],RANGE=s["range"],MEAN_ABS_DEV=mean(abs(d$DEV_FROM_NIGHT_MEAN),na.rm=TRUE)) }))
}
stage_long <- levels_long(stage,"SS"); cycle_long <- levels_long(cycle,"C")
stage_long$ADJUSTED <- stage_long$VALUE-stage_long$NIGHT_MEAN
cycle_long$ADJUSTED <- cycle_long$VALUE-cycle_long$NIGHT_MEAN
stage_sub <- subject_summary(stage_long); cycle_sub <- subject_summary(cycle_long)
writeif(stage_sub,"stage_subject_summary.tsv"); writeif(cycle_sub,"cycle_subject_summary.tsv")
writeif(stage_long,"stage_level_deviations.tsv"); writeif(cycle_long,"cycle_level_deviations.tsv")
writeif(stage_cycle,"stage_cycle.tsv")
adjusted_summary <- function(z) {
  if (!nrow(z)) return(data.frame())
  do.call(rbind,lapply(split(z,z$LEVEL),function(d) data.frame(
    LEVEL=d$LEVEL[1],N_SUBJECTS=length(unique(d$ID)),N_ROWS=nrow(d),
    MEAN_ADJUSTED=mean(d$ADJUSTED,na.rm=TRUE),MEDIAN_ADJUSTED=median(d$ADJUSTED,na.rm=TRUE),
    SD_ADJUSTED=sd(d$ADJUSTED,na.rm=TRUE),
    Q025=quantile(d$ADJUSTED,.025,na.rm=TRUE),Q975=quantile(d$ADJUSTED,.975,na.rm=TRUE))))
}
writeif(adjusted_summary(stage_long),"stage_adjusted_summary.tsv")
writeif(adjusted_summary(cycle_long),"cycle_adjusted_summary.tsv")
if (nrow(stage_cycle) && all(c("ID","SS","C","MEAN") %in% names(stage_cycle))) {
  stage_cycle_adjusted <- merge(stage_cycle[,c("ID","SS","C","MEAN")], nights, by="ID", all.x=TRUE)
  stage_cycle_adjusted$ADJUSTED <- num(stage_cycle_adjusted,"MEAN")-stage_cycle_adjusted$NIGHT_MEAN
  sc_summary <- do.call(rbind,lapply(split(stage_cycle_adjusted,
                                             list(stage_cycle_adjusted$SS,stage_cycle_adjusted$C)),
                                      function(d) data.frame(
    SS=d$SS[1],C=d$C[1],N_SUBJECTS=length(unique(d$ID)),N_ROWS=nrow(d),
    MEAN_ADJUSTED=mean(d$ADJUSTED,na.rm=TRUE),MEDIAN_ADJUSTED=median(d$ADJUSTED,na.rm=TRUE),
    SD_ADJUSTED=sd(d$ADJUSTED,na.rm=TRUE))))
  rownames(sc_summary) <- NULL
  writeif(sc_summary,"stage_cycle_adjusted_summary.tsv")
}

profile_sub <- data.frame()
if (nrow(profile) && all(c("ID","Q") %in% names(profile))) {
  # The profile table also contains W_C1, W_C2, ... strata.  Elapsed-night
  # summaries must use the total-night profile only, otherwise cycle-specific
  # profiles are incorrectly mixed into the time trajectory.
  if ("QD" %in% names(profile)) profile <- profile[as.character(profile$QD)=="TOT",,drop=FALSE]
  profile$ID <- as.character(profile$ID); profile$Q_NUM <- num(profile,"Q")
  profile$OS_VALUE <- num(profile,"OS"); profile$SS_VALUE <- num(profile,"SS")
  profile <- profile[is.finite(profile$Q_NUM),,drop=FALSE]
  os_means <- tapply(profile$OS_VALUE,profile$ID,mean,na.rm=TRUE)
  ss_means <- tapply(profile$SS_VALUE,profile$ID,mean,na.rm=TRUE)
  profile$OS_ADJUSTED <- profile$OS_VALUE-as.numeric(os_means[profile$ID])
  profile$SS_ADJUSTED <- profile$SS_VALUE-as.numeric(ss_means[profile$ID])
  writeif(profile,"elapsed_profile.tsv")
  q_adjusted <- do.call(rbind,lapply(split(profile,profile$Q_NUM),function(d) data.frame(
    Q=as.numeric(d$Q_NUM[1]),N_SUBJECTS=length(unique(d$ID)),
    MEAN_OS_ADJUSTED=mean(d$OS_ADJUSTED,na.rm=TRUE),MEDIAN_OS_ADJUSTED=median(d$OS_ADJUSTED,na.rm=TRUE),
    SD_OS_ADJUSTED=sd(d$OS_ADJUSTED,na.rm=TRUE),MEAN_SS_ADJUSTED=mean(d$SS_ADJUSTED,na.rm=TRUE),
    MEDIAN_SS_ADJUSTED=median(d$SS_ADJUSTED,na.rm=TRUE),SD_SS_ADJUSTED=sd(d$SS_ADJUSTED,na.rm=TRUE))))
  writeif(q_adjusted,"elapsed_profile_adjusted_summary.tsv")
  slope <- function(d,v) if (sum(is.finite(d[[v]]))>=3) unname(coef(lm(d[[v]]~d$Q_NUM))[2]) else NA_real_
  profile_sub <- do.call(rbind,lapply(split(profile,profile$ID),function(d) data.frame(
    ID=d$ID[1],N_Q=nrow(d),OS_MEAN=mean(d$OS_VALUE,na.rm=TRUE),OS_SD=sd(d$OS_VALUE,na.rm=TRUE),
    OS_RANGE=diff(range(d$OS_VALUE,na.rm=TRUE)),OS_SLOPE=slope(d,"OS_VALUE"),
    SS_MEAN=mean(d$SS_VALUE,na.rm=TRUE),SS_SD=sd(d$SS_VALUE,na.rm=TRUE),
    SS_RANGE=diff(range(d$SS_VALUE,na.rm=TRUE)),SS_SLOPE=slope(d,"SS_VALUE"))))
  writeif(profile_sub,"elapsed_profile_subject_summary.tsv")
}
qq <- function(x) if(length(x)) unname(quantile(x,.5,na.rm=TRUE)) else NA_real_
report <- data.frame(metric=character(),value=character(),stringsAsFactors=FALSE)
add <- function(n,v) report <<- rbind(report,data.frame(metric=n,value=as.character(v)))
add("database",db); add("signal",ifelse(signal==".","ALL",signal)); add("whole_night_subjects",nrow(nights))
if (nrow(stage_sub)) { add("stage_subjects",nrow(stage_sub)); add("stage_median_within_subject_sd",qq(stage_sub$SD)); add("stage_median_within_subject_range",qq(stage_sub$RANGE)); add("stage_median_abs_deviation_from_night_mean",qq(stage_sub$MEAN_ABS_DEV)); add("stage_deviation_between_subject_sd",sd(stage_long$VALUE-stage_long$NIGHT_MEAN,na.rm=TRUE)) }
if (nrow(cycle_sub)) { add("cycle_subjects",nrow(cycle_sub)); add("cycle_median_within_subject_sd",qq(cycle_sub$SD)); add("cycle_median_within_subject_range",qq(cycle_sub$RANGE)); add("cycle_median_abs_deviation_from_night_mean",qq(cycle_sub$MEAN_ABS_DEV)); add("cycle_deviation_between_subject_sd",sd(cycle_long$VALUE-cycle_long$NIGHT_MEAN,na.rm=TRUE)) }
if (nrow(profile_sub)) { add("elapsed_profile_subjects",nrow(profile_sub)); add("elapsed_OS_median_sd",qq(profile_sub$OS_SD)); add("elapsed_OS_median_range",qq(profile_sub$OS_RANGE)); add("elapsed_SS_median_sd",qq(profile_sub$SS_SD)); add("elapsed_SS_median_range",qq(profile_sub$SS_RANGE)) }
write.table(report,file.path(out,"summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c("DPP dynamic summary",paste("Database:",db),paste("Signal:",ifelse(signal==".","all SIGDYN signals",signal)),"",
  "CH MEAN is the simple whole-night subject-level average. Deviation files subtract that mean, quantifying within-night dynamics.",
  "Small within-subject SD/range supports using the night mean; large reproducible stage/cycle deviations or Q-profile slopes support modeling dynamics.",
  "Q is SIGDYN's within-night quantile/position, not necessarily clock minutes or total sleep time.",
  "Use outer-OOF predictions for performance claims; all-subject deployment predictions are not unbiased test estimates."),file.path(out,"summary.txt"))
cat("Wrote DPP dynamics summaries to",normalizePath(out),"\n")
RSCRIPT
echo "Done. Read $OUT/summary.txt and $OUT/summary.tsv first."
