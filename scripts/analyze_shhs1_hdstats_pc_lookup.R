#!/usr/bin/env Rscript

# SHHS1 lookup table for deployed HDSTATS-PC scores versus QC,
# microarchitecture, and clinical/covariate measures.
#
# Usage:
#   Rscript scripts/analyze_shhs1_hdstats_pc_lookup.R <final-dir> <output-dir> [pc-table]
#
# The default PC table is <final-dir>/tmp/shhs1.spt.  It is a wide destrat
# table with ID and SCORE.PC_* columns.  Every association is:
#
#     HDPC ~ VAR + age + male
#
# ISO alignment records are retained only when both peaks are NEG, avoiding
# duplicate POS/NEG versions of the same band-pair metric.

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript analyze_shhs1_hdstats_pc_lookup.R <final-dir> <output-dir> [pc-table]")
}
project_dir <- normalizePath(args[1])
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir)
shhs_dir <- if (dir.exists(file.path(project_dir, "shhs"))) file.path(project_dir, "shhs") else project_dir
pc_file <- if (length(args) == 3L) normalizePath(args[3]) else normalizePath(file.path(project_dir, "tmp", "shhs1.spt"))

need_file <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  normalizePath(path)
}
covar_file <- need_file(file.path(shhs_dir, "shhs1.tsv"))
microarch_dir <- normalizePath(file.path(shhs_dir, "microarch"))
if (!dir.exists(microarch_dir)) stop("Missing microarchitecture directory: ", microarch_dir)
pc_file <- need_file(pc_file)

as_numeric <- function(x) {
  if (is.logical(x)) return(as.numeric(x))
  value <- trimws(as.character(x))
  value[tolower(value) %in% c("true", "t")] <- "1"
  value[tolower(value) %in% c("false", "f")] <- "0"
  suppressWarnings(as.numeric(value))
}

# Convert a long table to one numeric column per metric and emit a manifest.
make_wide <- function(x, domain, strata, values) {
  if (!"ID" %in% names(x)) stop(domain, " has no ID column")
  strata <- as.character(strata)
  if (anyDuplicated(data.frame(ID = x$ID, strata = strata))) stop("Duplicate ID/stratum rows in ", domain)
  ids <- sort(unique(as.character(x$ID)))
  out <- data.frame(ID = ids, check.names = FALSE)
  manifest <- list()
  k <- 0L
  for (value in values) {
    for (s in sort(unique(strata))) {
      metric <- paste(domain, s, value, sep = "__")
      take <- strata == s
      column <- rep(NA_real_, length(ids))
      column[match(as.character(x$ID[take]), ids)] <- as_numeric(x[[value]][take])
      out[[metric]] <- column
      k <- k + 1L
      manifest[[k]] <- data.frame(VAR = metric, DOMAIN = domain, STRATUM = s,
                                  SOURCE_VALUE = value, stringsAsFactors = FALSE)
    }
  }
  list(data = out, manifest = do.call(rbind, manifest))
}

numeric_columns <- function(x, exclude = character()) {
  keep <- setdiff(names(x), exclude)
  keep[vapply(x[keep], function(z) any(is.finite(as_numeric(z))), logical(1))]
}

read_microarch <- function(name) read.delim(need_file(file.path(microarch_dir, name)), check.names = FALSE)

# QC: retain raw and filtered processing summaries separately for each channel.
qc_raw <- read_microarch("shhs1-qc-raw.tsv")
qc_filt <- read_microarch("shhs1-qc-filt.tsv")
qc_raw_wide <- make_wide(qc_raw, "QC_RAW", qc_raw$CH,
                         numeric_columns(qc_raw, c("ID", "CH")))
qc_filt_wide <- make_wide(qc_filt, "QC_FILT", qc_filt$CH,
                          numeric_columns(qc_filt, c("ID", "CH")))

# NREM spectral power, spindle, and slow-oscillation metrics.
pwr <- read_microarch("shhs1.pwr")
pwr_wide <- make_wide(pwr, "NREM_POWER", paste(pwr$CH, pwr$B, sep = "_"),
                      intersect(c("PSD", "RELPSD"), names(pwr)))
spin <- read_microarch("shhs1.spin")
spin_wide <- make_wide(spin, "SPINDLE", paste0(spin$CH, "_F", spin$F),
                       intersect(c("AMP", "CHIRP", "DENS", "DUR", "FRQ"), names(spin)))
slow <- read_microarch("shhs1.slow")
slow_wide <- make_wide(slow, "SLOW_OSC", slow$CH,
                       numeric_columns(slow, c("ID", "CH")))

# ISO spectral summaries do not have a POS/NEG duplicate, so retain all bands.
iso <- read_microarch("shhs1.iso")
iso_wide <- make_wide(iso, "ISO", iso$CH,
                      intersect(c("WMTM_PK_AMPL", "WMTM_PK_FREQ", "WREL_PK_AMPL", "WREL_PK_FREQ"), names(iso)))

# ISO alignment has POS and NEG peak variants.  Keep NEG--NEG records only.
olap <- read_microarch("shhs1.olap")
neg <- grepl("ISO_NEG_PEAK", olap$OTHER, fixed = TRUE) & grepl("ISO_NEG_PEAK", olap$SEED, fixed = TRUE)
olap <- olap[neg, , drop = FALSE]
if (!nrow(olap)) stop("No NEG--NEG ISO alignment records found")
band <- function(x) sub(".*_C4_(B[0-9]+)_.*", "\\1", x)
olap_wide <- make_wide(olap, "ISO_ALIGNMENT_NEG",
                       paste0("OTHER_", band(olap$OTHER), "__SEED_", band(olap$SEED)),
                       intersect(c("D1_Z", "D2_SEC", "D2_Z"), names(olap)))

wide_tables <- list(qc_raw_wide$data, qc_filt_wide$data, pwr_wide$data, spin_wide$data,
                    slow_wide$data, iso_wide$data, olap_wide$data)
manifest <- do.call(rbind, lapply(list(qc_raw_wide, qc_filt_wide, pwr_wide, spin_wide,
                                       slow_wide, iso_wide, olap_wide), `[[`, "manifest"))

# Clinical/covariate values are all SHHS1 fields other than ID and the two
# mandatory adjustment covariates.  This includes clinical, medication,
# lifestyle, and conventional sleep-architecture measures.
covars <- read.delim(covar_file, check.names = FALSE)
if (!all(c("ID", "age", "male") %in% names(covars))) stop("shhs1.tsv must contain ID, age, and male")
if (anyDuplicated(covars$ID)) stop("shhs1.tsv has duplicate IDs")
clinical_vars <- numeric_columns(covars, c("ID", "age", "male"))
clinical <- data.frame(ID = as.character(covars$ID), check.names = FALSE)
for (v in clinical_vars) clinical[[paste("CLINICAL", v, sep = "__")]] <- as_numeric(covars[[v]])
clinical_manifest <- data.frame(VAR = names(clinical)[-1], DOMAIN = "CLINICAL", STRATUM = "SHHS1",
                                SOURCE_VALUE = clinical_vars, stringsAsFactors = FALSE)
manifest <- rbind(manifest, clinical_manifest)

# Read destrat's wide score table and standardize names to PC_*.
pcs <- read.delim(pc_file, check.names = FALSE)
if (!"ID" %in% names(pcs)) stop("PC table must contain ID")
pc_names <- grep("^SCORE\\.PC_", names(pcs), value = TRUE)
if (length(pc_names) != 41L) stop("Expected the deployed 41-PC score table; found ", length(pc_names), " SCORE.PC_* columns")
pc_wide <- pcs[c("ID", pc_names)]
pc_wide$ID <- as.character(pc_wide$ID)
names(pc_wide)[-1] <- sub("^SCORE\\.", "", names(pc_wide)[-1])
pc_names <- names(pc_wide)[-1]

# Attach measures by ID without requiring any one person to have every metric.
analysis <- merge(pc_wide, covars[c("ID", "age", "male")], by = "ID", all = FALSE)
for (tab in c(wide_tables, list(clinical))) {
  take <- match(analysis$ID, as.character(tab$ID))
  analysis <- cbind(analysis, tab[take, setdiff(names(tab), "ID"), drop = FALSE])
}
measure_names <- manifest$VAR
if (anyDuplicated(measure_names) || !all(measure_names %in% names(analysis))) stop("Invalid measure manifest")

# Blockwise partial regression. BETA is the raw slope in
# HDPC ~ VAR + age + male. All columns in a block share the same missingness,
# so QR residualization of age/male is performed once per PC/block.
measure_matrix <- as.matrix(data.frame(lapply(analysis[measure_names], as_numeric), check.names = FALSE))
colnames(measure_matrix) <- measure_names
age_all <- as_numeric(analysis$age)
male_all <- as_numeric(analysis$male)
valid_adjustment <- is.finite(age_all) & is.finite(male_all)
missing_signature <- vapply(seq_len(ncol(measure_matrix)), function(j) {
  paste(which(!is.finite(measure_matrix[, j])), collapse = ",")
}, character(1))
measure_blocks <- split(seq_len(ncol(measure_matrix)), missing_signature)
domain_for <- setNames(manifest$DOMAIN, manifest$VAR)

association_block <- function(pc, columns) {
  y_all <- as_numeric(analysis[[pc]])
  keep <- valid_adjustment & is.finite(y_all) & is.finite(measure_matrix[, columns[1]])
  y <- y_all[keep]
  x <- measure_matrix[keep, columns, drop = FALSE]
  measures <- colnames(x)
  n <- length(y)
  out <- data.frame(HDPC = pc, VAR = measures, DOMAIN = unname(domain_for[measures]), N = n,
                    BETA = NA_real_, STD_BETA = NA_real_, SE = NA_real_, T = NA_real_,
                    P = NA_real_, SLOGP = NA_real_, stringsAsFactors = FALSE)
  if (n < 20L || sd(y) == 0) return(out)
  design <- cbind(1, age_all[keep], male_all[keep])
  decomposition <- qr(design)
  if (decomposition$rank < ncol(design)) return(out)
  q <- qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]
  yr <- drop(y - q %*% crossprod(q, y))
  xr <- x - q %*% crossprod(q, x)
  xss <- colSums(xr^2)
  xsd <- apply(x, 2, sd)
  ysd <- sd(y)
  valid <- is.finite(xss) & xss > 0 & is.finite(xsd) & xsd > 0
  if (!any(valid)) return(out)
  beta <- colSums(xr * yr) / xss
  df <- n - decomposition$rank - 1L
  if (df <= 0L) return(out)
  yss <- sum(yr^2)
  rss <- pmax(yss - beta^2 * xss, 0)
  se <- sqrt((rss / df) / xss)
  t <- beta / se
  log_p <- log(2) + pt(abs(t), df, lower.tail = FALSE, log.p = TRUE)
  p <- exp(log_p) # may underflow to zero; retained for conventional FDR output
  p[!is.finite(p)] <- 0
  out$BETA[valid] <- beta[valid]
  out$STD_BETA[valid] <- beta[valid] * xsd[valid] / ysd
  out$SE[valid] <- se[valid]
  out$T[valid] <- t[valid]
  out$P[valid] <- p[valid]
  out$SLOGP[valid] <- sign(beta[valid]) * -log_p[valid] / log(10)
  out
}

results <- vector("list", length(pc_names) * length(measure_blocks))
k <- 0L
for (pc in pc_names) {
  message("Analyzing ", pc)
  for (columns in measure_blocks) {
    k <- k + 1L
    results[[k]] <- association_block(pc, columns)
  }
}
results <- do.call(rbind, results)
results <- merge(results, manifest, by = c("VAR", "DOMAIN"), all.x = TRUE, sort = FALSE)
results$FDR_ALL <- p.adjust(results$P, method = "BH")
results$FDR_DOMAIN <- ave(results$P, results$DOMAIN, FUN = function(x) p.adjust(x, method = "BH"))
results <- results[order(results$HDPC, results$P, -abs(results$STD_BETA), results$VAR), ]

write.table(results, file.path(output_dir, "shhs1_hdstats_pc_lookup.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(manifest, file.path(output_dir, "shhs1_hdstats_pc_lookup_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
valid_results <- results[is.finite(results$P), ]
# Clinical and conventional sleep-architecture variables are positive controls:
# retain them in the full lookup, but do not let them dominate external-marker
# discovery ranking.
ranked_results <- valid_results[valid_results$DOMAIN != "CLINICAL", ]
top <- do.call(rbind, lapply(split(ranked_results, ranked_results$HDPC), function(x) head(x[order(x$P, -abs(x$STD_BETA)), ], 15L)))
write.table(top, file.path(output_dir, "shhs1_hdstats_pc_lookup_top15_per_pc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Curated spreadsheet export used for direct interpretation of the deployed
# PCs.  Names are concise and stable; SOURCE_VAR preserves the full source
# name from the input tables.  The ordering is intentional and is retained
# within every PC.
selected_sources <- c(
  qc_poor = "CLINICAL__qc_poor", discomfort = "CLINICAL__discomfort",
  tst = "CLINICAL__TST", rem_lat = "CLINICAL__REM_LAT", sfi1 = "CLINICAL__SFI1",
  sme = "CLINICAL__SME", ahi = "CLINICAL__ahi", ai = "CLINICAL__ai",
  bmi = "CLINICAL__bmi", htn = "CLINICAL__htn", ess = "CLINICAL__ess",
  ins_early = "CLINICAL__ins_early", ins_late = "CLINICAL__ins_late",
  ins_mid = "CLINICAL__ins_mid", benzo = "CLINICAL__benzo", tca = "CLINICAL__tca",
  ntca = "CLINICAL__ntca", srdiff = "CLINICAL__srdiff", srdepth = "CLINICAL__srdepth",
  srlength = "CLINICAL__srlength", srqual = "CLINICAL__srqual", srrest = "CLINICAL__srrest",
  iso_b1_wmtm_amp = "ISO__l_C4_B1__WMTM_PK_AMPL",
  iso_b2_wmtm_amp = "ISO__l_C4_B2__WMTM_PK_AMPL",
  iso_b3_wmtm_amp = "ISO__l_C4_B3__WMTM_PK_AMPL",
  iso_b4_wmtm_amp = "ISO__l_C4_B4__WMTM_PK_AMPL",
  iso_b5_wmtm_amp = "ISO__l_C4_B5__WMTM_PK_AMPL",
  iso_b6_wmtm_amp = "ISO__l_C4_B6__WMTM_PK_AMPL",
  iso_b7_wmtm_amp = "ISO__l_C4_B7__WMTM_PK_AMPL",
  iso_b1_wrel_amp = "ISO__l_C4_B1__WREL_PK_AMPL",
  iso_b2_wrel_amp = "ISO__l_C4_B2__WREL_PK_AMPL",
  iso_b3_wrel_amp = "ISO__l_C4_B3__WREL_PK_AMPL",
  iso_b4_wrel_amp = "ISO__l_C4_B4__WREL_PK_AMPL",
  iso_b5_wrel_amp = "ISO__l_C4_B5__WREL_PK_AMPL",
  iso_b6_wrel_amp = "ISO__l_C4_B6__WREL_PK_AMPL",
  iso_b7_wrel_amp = "ISO__l_C4_B7__WREL_PK_AMPL",
  iso_b1_wmtm_freq = "ISO__l_C4_B1__WMTM_PK_FREQ",
  iso_b2_wmtm_freq = "ISO__l_C4_B2__WMTM_PK_FREQ",
  iso_b3_wmtm_freq = "ISO__l_C4_B3__WMTM_PK_FREQ",
  iso_b4_wmtm_freq = "ISO__l_C4_B4__WMTM_PK_FREQ",
  iso_b5_wmtm_freq = "ISO__l_C4_B5__WMTM_PK_FREQ",
  iso_b6_wmtm_freq = "ISO__l_C4_B6__WMTM_PK_FREQ",
  iso_b7_wmtm_freq = "ISO__l_C4_B7__WMTM_PK_FREQ",
  iso_d1_b6_b2 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B2__D1_Z",
  iso_d1_b6_b5 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B5__D1_Z",
  iso_d1_b6_b7 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B7__D1_Z",
  iso_d2_b6_b1 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B1__D2_Z",
  iso_d2_b6_b2 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B2__D2_Z",
  iso_d2_b6_b7 = "ISO_ALIGNMENT_NEG__OTHER_B6__SEED_B7__D2_Z",
  psd_slow = "NREM_POWER__C4_SLOW__PSD", psd_delta = "NREM_POWER__C4_DELTA__PSD",
  psd_theta = "NREM_POWER__C4_THETA__PSD", psd_alpha = "NREM_POWER__C4_ALPHA__PSD",
  psd_slow_sigma = "NREM_POWER__C4_SLOW_SIGMA__PSD", psd_sigma = "NREM_POWER__C4_SIGMA__PSD",
  psd_fast_sigma = "NREM_POWER__C4_FAST_SIGMA__PSD", psd_beta = "NREM_POWER__C4_BETA__PSD",
  psd_gamma = "NREM_POWER__C4_GAMMA__PSD", psd_total = "NREM_POWER__C4_TOTAL__PSD",
  relpsd_slow = "NREM_POWER__C4_SLOW__RELPSD", relpsd_delta = "NREM_POWER__C4_DELTA__RELPSD",
  relpsd_theta = "NREM_POWER__C4_THETA__RELPSD", relpsd_alpha = "NREM_POWER__C4_ALPHA__RELPSD",
  relpsd_slow_sigma = "NREM_POWER__C4_SLOW_SIGMA__RELPSD", relpsd_sigma = "NREM_POWER__C4_SIGMA__RELPSD",
  relpsd_fast_sigma = "NREM_POWER__C4_FAST_SIGMA__RELPSD", relpsd_beta = "NREM_POWER__C4_BETA__RELPSD",
  relpsd_gamma = "NREM_POWER__C4_GAMMA__RELPSD",
  qc_c4_prop_flag = "QC_RAW__C4__PROP_FLAG",
  so_p2p = "SLOW_OSC__C4__SO_AMP_P2P", so_dur = "SLOW_OSC__C4__SO_DUR",
  so_rate = "SLOW_OSC__C4__SO_RATE", so_slope = "SLOW_OSC__C4__SO_SLOPE",
  sp_f11_dens = "SPINDLE__C4_F11__DENS", sp_f15_dens = "SPINDLE__C4_F15__DENS",
  sp_f11_amp = "SPINDLE__C4_F11__AMP", sp_f15_amp = "SPINDLE__C4_F15__AMP",
  sp_f11_chirp = "SPINDLE__C4_F11__CHIRP", sp_f15_chirp = "SPINDLE__C4_F15__CHIRP",
  sp_f11_dur = "SPINDLE__C4_F11__DUR", sp_f15_dur = "SPINDLE__C4_F15__DUR",
  sp_f11_freq = "SPINDLE__C4_F11__FRQ", sp_f15_freq = "SPINDLE__C4_F15__FRQ"
)
if (!all(selected_sources %in% results$VAR)) {
  stop("Selected export references unavailable variables: ",
       paste(setdiff(selected_sources, results$VAR), collapse = ", "))
}

base_covariate_rows <- function(pc) {
  d <- data.frame(y = as_numeric(analysis[[pc]]), age = age_all, male = male_all)
  d <- d[complete.cases(d), , drop = FALSE]
  fit <- lm(y ~ age + male, data = d)
  cf <- summary(fit)$coefficients[c("age", "male"), , drop = FALSE]
  log_p <- log(2) + pt(abs(cf[, "t value"]), fit$df.residual, lower.tail = FALSE, log.p = TRUE)
  data.frame(HDPC = pc, VAR = c("age", "male"), SOURCE_VAR = "BASE_MODEL",
             DOMAIN = "BASE", N = nrow(d), BETA = cf[, "Estimate"],
             STD_BETA = cf[, "Estimate"] * c(sd(d$age), sd(d$male)) / sd(d$y),
             SE = cf[, "Std. Error"], T = cf[, "t value"], P = exp(log_p),
             SLOGP = sign(cf[, "Estimate"]) * -log_p / log(10), stringsAsFactors = FALSE)
}
base_rows <- do.call(rbind, lapply(pc_names, base_covariate_rows))
selected_map <- data.frame(SOURCE_VAR = unname(selected_sources),
                           CURATED_VAR = names(selected_sources), stringsAsFactors = FALSE)
selected_rows <- merge(results[, c("HDPC", "VAR", "DOMAIN", "N", "BETA", "STD_BETA", "SE", "T", "P", "SLOGP")],
                       selected_map, by.x = "VAR", by.y = "SOURCE_VAR", sort = FALSE)
selected_rows$SOURCE_VAR <- selected_rows$VAR
selected_rows$VAR <- selected_rows$CURATED_VAR
selected_rows <- selected_rows[, names(base_rows)]
curated <- rbind(base_rows, selected_rows)
curated$VAR_ORDER <- match(curated$VAR, c("age", "male", names(selected_sources)))
curated$PC_ORDER <- match(curated$HDPC, pc_names)
curated <- curated[order(curated$PC_ORDER, curated$VAR_ORDER), ]
curated$FDR <- p.adjust(curated$P, method = "BH")
# Raw age correlation is not used in the association model.  It is retained
# for display-only sign harmonization in heatmaps, if desired.
raw_age_sources <- c(age = "age", male = "male", selected_sources)
raw_age_r <- vapply(raw_age_sources, function(source) {
  x <- as_numeric(analysis[[source]])
  keep <- is.finite(x) & is.finite(age_all)
  if (sum(keep) < 3L || sd(x[keep]) == 0) return(NA_real_)
  cor(x[keep], age_all[keep])
}, numeric(1))
raw_tst <- as_numeric(analysis[["CLINICAL__TST"]])
raw_tst_r <- vapply(raw_age_sources, function(source) {
  x <- as_numeric(analysis[[source]])
  keep <- is.finite(x) & is.finite(raw_tst)
  if (sum(keep) < 3L || sd(x[keep]) == 0) return(NA_real_)
  cor(x[keep], raw_tst[keep])
}, numeric(1))
curated$RAW_AGE_R <- unname(raw_age_r[curated$VAR])
curated$RAW_AGE_SIGN <- ifelse(is.finite(curated$RAW_AGE_R) & curated$RAW_AGE_R < 0, -1L, 1L)
curated$RAW_TST_R <- unname(raw_tst_r[curated$VAR])
curated$RAW_TST_SIGN <- ifelse(is.finite(curated$RAW_TST_R) & curated$RAW_TST_R < 0, -1L, 1L)
curated <- curated[, c("HDPC", "VAR", "SOURCE_VAR", "DOMAIN", "N", "BETA", "STD_BETA", "SE", "T", "P", "SLOGP", "FDR", "RAW_AGE_R", "RAW_AGE_SIGN", "RAW_TST_R", "RAW_TST_SIGN")]
write.table(curated, file.path(output_dir, "shhs1_hdstats_pc_curated_lookup.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# The curated VAR x HDPC spreadsheet: age and male first (from the BASE
# PC ~ age + male model), then the rest of the curated outcomes in the same
# order as shhs1_hdstats_pc_curated_lookup.tsv, columns in panel/PC order.
curated_var_order <- c("age", "male", names(selected_sources))
curated_slogp <- matrix(NA_real_, nrow = length(curated_var_order), ncol = length(pc_names),
                        dimnames = list(curated_var_order, pc_names))
curated_slogp[cbind(match(curated$VAR, curated_var_order),
                    match(curated$HDPC, pc_names))] <- curated$SLOGP
write.table(data.frame(VAR = curated_var_order, curated_slogp, check.names = FALSE),
            file.path(output_dir, "shhs1_hdstats_pc_curated_slogp_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# A compact spreadsheet-oriented view: one external variable per row and one
# HDSTATS-PC per column.  Preserve the signed association direction in SLOGP.
matrix_vars <- sort(unique(results$VAR))
slogp_matrix <- matrix(NA_real_, nrow = length(matrix_vars), ncol = length(pc_names),
                       dimnames = list(matrix_vars, pc_names))
slogp_matrix[cbind(match(results$VAR, matrix_vars),
                   match(results$HDPC, pc_names))] <- results$SLOGP
write.table(data.frame(VAR = matrix_vars, slogp_matrix, check.names = FALSE),
            file.path(output_dir, "shhs1_hdstats_pc_slogp_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

report <- c(
  "# SHHS1 HDSTATS-PC lookup",
  "",
  sprintf("PC table: `%s`", pc_file),
  sprintf("Participants with PC + age + male: %d", nrow(analysis)),
  sprintf("HDSTATS PCs: %d", length(pc_names)),
  sprintf("Measures: %d", nrow(manifest)),
  "Model for every row: `HDPC ~ VAR + age + male`.",
  "`BETA` is the raw VAR slope; `STD_BETA` standardizes both HDPC and VAR; `SLOGP = sign(BETA) * -log10(P)`.",
  "`shhs1_hdstats_pc_slogp_matrix.tsv` is the VAR x HDPC spreadsheet matrix of SLOGP values (all measures, alphabetical).",
  "`shhs1_hdstats_pc_curated_slogp_matrix.tsv` is the same, restricted to the curated VAR set, age/male first, in curated/panel order.",
  "ISO alignment includes NEG--NEG peak pairs only; POS-containing pairs are excluded.",
  "`FDR_ALL` is BH correction across the full lookup; `FDR_DOMAIN` is BH correction within source domain.",
  "The per-PC top-15 file excludes CLINICAL positive controls; the full lookup retains them."
)
writeLines(report, file.path(output_dir, "README.md"))
message("Wrote ", nrow(results), " associations to ", output_dir)
