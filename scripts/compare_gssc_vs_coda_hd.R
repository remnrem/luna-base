#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
options(width = 250)

id_file <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/mesa7.notin5.lst"
demo_file <- "/Users/smp37/dropbox/projects/mesa/restaging-exam7/files/me7psg_demo_20250317.csv"

gssc_o1 <- "/Users/smp37/my-dropbox/mesa/o.1"
gssc_o2 <- "/Users/smp37/my-dropbox/mesa/o.2"
gssc_conf <- "/Users/smp37/my-dropbox/mesa/o.conf"

hd_o1 <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.1"
hd_o2 <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.2"
hd_conf <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.conf"
hd_etype1 <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.etype1"
hd_etype2 <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.etype2"
hd_oe <- "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.e"

read_ids <- function(path) {
  x <- read.table(path, header = FALSE, sep = "\t", quote = "", comment.char = "", fill = TRUE)
  unique(as.character(x[[1]]))
}

read_tsv <- function(path) {
  read.table(path, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE)
}

read_csv <- function(path) {
  read.csv(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
}

ensure_columns <- function(df, cols) {
  for (nm in cols) {
    if (!nm %in% names(df)) df[[nm]] <- NA_real_
  }
  df
}

normalize_coda <- function(df) {
  if ("CODA" %in% names(df)) {
    df$CODA <- as.character(df$CODA)
  } else if ("MDL" %in% names(df)) {
    df$CODA <- ifelse(as.character(df$MDL) == "E", "0", "1")
  } else {
    df$CODA <- "1"
  }
  df
}

pick_post_coda <- function(df) {
  df <- normalize_coda(df)
  target <- if ("1" %in% unique(df$CODA)) "1" else unique(df$CODA)[1]
  df <- df[df$CODA == target, , drop = FALSE]
  df$MDL <- "CODA"
  df
}

paired_summary <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]

  out <- list(
    n = length(x),
    mean_a = if (length(x)) mean(x) else NA_real_,
    mean_b = if (length(y)) mean(y) else NA_real_,
    mean_diff = if (length(x)) mean(y - x) else NA_real_,
    t = NA_real_,
    df = NA_real_,
    p = NA_real_,
    ci_lo = NA_real_,
    ci_hi = NA_real_
  )

  if (length(x) >= 2L) {
    d <- y - x
    if (all(abs(d - d[1]) < .Machine$double.eps^0.5)) {
      out$mean_diff <- d[1]
      return(out)
    }
    tt <- t.test(y, x, paired = TRUE)
    out$t <- unname(tt$statistic)
    out$df <- unname(tt$parameter)
    out$p <- unname(tt$p.value)
    out$ci_lo <- unname(tt$conf.int[1])
    out$ci_hi <- unname(tt$conf.int[2])
  }

  out
}

dir_label <- function(x) {
  if (is.na(x)) return(NA_character_)
  if (x > 0) return("up")
  if (x < 0) return("down")
  "same"
}

print_block <- function(title, rows) {
  fmt <- rows
  num_cols <- vapply(fmt, is.numeric, logical(1))
  for (nm in names(fmt)[num_cols]) {
    if (nm %in% c("n", "df")) {
      fmt[[nm]] <- ifelse(is.na(fmt[[nm]]), NA, sprintf("%.0f", fmt[[nm]]))
    } else if (nm == "p") {
      fmt[[nm]] <- ifelse(is.na(fmt[[nm]]), NA, formatC(fmt[[nm]], format = "e", digits = 3))
    } else {
      fmt[[nm]] <- ifelse(is.na(fmt[[nm]]), NA, sprintf("%.4f", fmt[[nm]]))
    }
  }
  cat("\n", title, "\n", sep = "")
  cat(strrep("-", nchar(title)), "\n", sep = "")
  print(fmt, row.names = FALSE, right = FALSE, quote = FALSE)
}

mean_summary_block <- function(df, group_cols, value_cols) {
  keys <- unique(df[group_cols])
  keys <- keys[do.call(order, keys), , drop = FALSE]
  out_rows <- vector("list", nrow(keys))

  for (i in seq_len(nrow(keys))) {
    idx <- rep(TRUE, nrow(df))
    for (nm in group_cols) idx <- idx & df[[nm]] == keys[[nm]][i]
    g <- df[idx, , drop = FALSE]

    row <- as.list(keys[i, , drop = FALSE])
    row$n_id <- length(unique(g$ID))
    for (nm in value_cols) {
      row[[paste0("mean_", nm)]] <- mean(g[[nm]], na.rm = TRUE)
      row[[paste0("sd_", nm)]] <- stats::sd(g[[nm]], na.rm = TRUE)
    }
    out_rows[[i]] <- as.data.frame(row, check.names = FALSE, stringsAsFactors = FALSE)
  }

  do.call(rbind, out_rows)
}

summarize_metric_block <- function(df, key_cols, metric_cols) {
  do.call(
    rbind,
    lapply(metric_cols, function(v) {
      groups <- if (length(key_cols)) split(df, interaction(df[key_cols], drop = TRUE, lex.order = TRUE)) else list(all = df)
      do.call(
        rbind,
        lapply(groups, function(g) {
          s <- paired_summary(g[[paste0(v, ".gssc")]], g[[paste0(v, ".hd")]])
          row <- as.list(g[1, key_cols, drop = FALSE])
          row$metric <- v
          row$n <- s$n
          row$mean_gssc <- s$mean_a
          row$mean_hd <- s$mean_b
          row$mean_hd_minus_gssc <- s$mean_diff
          row$dir <- dir_label(s$mean_diff)
          row$t <- s$t
          row$df <- s$df
          row$p <- s$p
          row$ci_lo <- s$ci_lo
          row$ci_hi <- s$ci_hi
          as.data.frame(row, check.names = FALSE, stringsAsFactors = FALSE)
        })
      )
    })
  )
}

pair_summary_o1 <- function(df, metrics) {
  do.call(
    rbind,
    lapply(metrics, function(v) {
      s <- paired_summary(df[[paste0(v, ".left")]], df[[paste0(v, ".right")]])
      data.frame(
        metric = v,
        n = s$n,
        mean_left = s$mean_a,
        mean_right = s$mean_b,
        mean_right_minus_left = s$mean_diff,
        dir = dir_label(s$mean_diff),
        t = s$t,
        df = s$df,
        p = s$p,
        ci_lo = s$ci_lo,
        ci_hi = s$ci_hi,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    })
  )
}

pair_summary_o2 <- function(df, metrics) {
  do.call(
    rbind,
    lapply(metrics, function(v) {
      do.call(
        rbind,
        lapply(sort(unique(df$SS)), function(ss) {
          idx <- df$SS == ss
          s <- paired_summary(df[idx, paste0(v, ".left")], df[idx, paste0(v, ".right")])
          data.frame(
            metric = v,
            SS = ss,
            n = s$n,
            mean_left = s$mean_a,
            mean_right = s$mean_b,
            mean_right_minus_left = s$mean_diff,
            dir = dir_label(s$mean_diff),
            t = s$t,
            df = s$df,
            p = s$p,
            ci_lo = s$ci_lo,
            ci_hi = s$ci_hi,
            check.names = FALSE,
            stringsAsFactors = FALSE
          )
        })
      )
    })
  )
}

ids_base <- read_ids(id_file)
demo <- read_csv(demo_file)
demo_ids <- unique(as.character(demo$ID[demo$psgqs_study_classification == 1]))
ids <- intersect(ids_base, demo_ids)

metrics_o1 <- c("K", "K3")
metrics_o2 <- c("F1", "RECALL", "PREC", "PR1")
metrics_conf <- c("N", "P_COND_OBS", "P_COND_PRED")

d1_gssc <- ensure_columns(read_tsv(gssc_o1), c("ID", metrics_o1))
d2_gssc_all <- ensure_columns(read_tsv(gssc_o2), c("ID", "SS", metrics_o2, "OBS", "ORIG"))
dc_a <- ensure_columns(read_tsv(gssc_conf), c("ID", "OBS", "PRED", metrics_conf))

d1_hd_all <- ensure_columns(normalize_coda(read_tsv(hd_o1)), c("ID", "CODA", metrics_o1))
d2_hd_all <- ensure_columns(normalize_coda(read_tsv(hd_o2)), c("ID", "CODA", "SS", metrics_o2))
dc_b <- ensure_columns(pick_post_coda(read_tsv(hd_conf)), c("ID", "OBS", "PRED", metrics_conf))
de1 <- ensure_columns(pick_post_coda(read_tsv(hd_etype1)), c("ID", "MDL", "ETYPE", "ACC", "N"))
de2 <- ensure_columns(pick_post_coda(read_tsv(hd_etype2)), c("ID", "MDL", "ETYPE", "SS", "ACC", "N"))
doe <- ensure_columns(pick_post_coda(read_tsv(hd_oe)), c("ID", "E", "PRIOR"))

d1_gssc <- d1_gssc[d1_gssc$ID %in% ids, , drop = FALSE]
d2_gssc_all <- d2_gssc_all[d2_gssc_all$ID %in% ids, , drop = FALSE]
dc_a <- dc_a[dc_a$ID %in% ids, , drop = FALSE]
d1_hd_all <- d1_hd_all[d1_hd_all$ID %in% ids, , drop = FALSE]
d2_hd_all <- d2_hd_all[d2_hd_all$ID %in% ids, , drop = FALSE]
dc_b <- dc_b[dc_b$ID %in% ids, , drop = FALSE]
de1 <- de1[de1$ID %in% ids, , drop = FALSE]
de2 <- de2[de2$ID %in% ids, , drop = FALSE]
doe <- doe[doe$ID %in% ids, , drop = FALSE]

d2_gssc <- d2_gssc_all[d2_gssc_all$SS != "?", c("ID", "SS", metrics_o2), drop = FALSE]
d2_gssc_pr1_all <- ensure_columns(d2_gssc_all[, c("ID", "SS", "PR1"), drop = FALSE], c("ID", "SS", "PR1"))

d1_pre <- d1_hd_all[d1_hd_all$CODA == "0", c("ID", metrics_o1), drop = FALSE]
d1_post <- d1_hd_all[d1_hd_all$CODA == "1", c("ID", metrics_o1), drop = FALSE]
d2_pre <- d2_hd_all[d2_hd_all$CODA == "0" & d2_hd_all$SS != "?", c("ID", "SS", metrics_o2), drop = FALSE]
d2_post <- d2_hd_all[d2_hd_all$CODA == "1" & d2_hd_all$SS != "?", c("ID", "SS", metrics_o2), drop = FALSE]
d2_post_pr1_all <- d2_hd_all[d2_hd_all$CODA == "1", c("ID", "SS", "PR1"), drop = FALSE]

matched_ids <- Reduce(intersect, list(unique(d1_gssc$ID), unique(d1_pre$ID), unique(d1_post$ID)))

sleep_stage_rows <- d2_gssc_all[d2_gssc_all$ID %in% matched_ids & d2_gssc_all$SS %in% c("W", "R", "N1", "N2", "N3"), c("ID", "SS", "OBS", "ORIG"), drop = FALSE]
sleep_stage_rows$OBS_MIN <- ifelse(is.finite(sleep_stage_rows$OBS), sleep_stage_rows$OBS, sleep_stage_rows$ORIG)

sleep_wide <- reshape(sleep_stage_rows[c("ID", "SS", "OBS_MIN")], idvar = "ID", timevar = "SS", direction = "wide")
for (ss in c("W", "R", "N1", "N2", "N3")) {
  nm <- paste0("OBS_MIN.", ss)
  if (!nm %in% names(sleep_wide)) sleep_wide[[nm]] <- NA_real_
}
sleep_wide$W <- sleep_wide$OBS_MIN.W
sleep_wide$R <- sleep_wide$OBS_MIN.R
sleep_wide$N1 <- sleep_wide$OBS_MIN.N1
sleep_wide$N2 <- sleep_wide$OBS_MIN.N2
sleep_wide$N3 <- sleep_wide$OBS_MIN.N3
sleep_wide$TST <- rowSums(sleep_wide[c("R", "N1", "N2", "N3")], na.rm = TRUE)
sleep_wide$SCORED_TOTAL <- rowSums(sleep_wide[c("W", "R", "N1", "N2", "N3")], na.rm = TRUE)

oe_prior <- doe[doe$ID %in% matched_ids & doe$PRIOR %in% c("W", "R", "N1", "N2", "N3"), c("ID", "E", "PRIOR"), drop = FALSE]
oe_prior <- oe_prior[order(oe_prior$ID, oe_prior$E), , drop = FALSE]
transition_df <- do.call(
  rbind,
  lapply(split(oe_prior, oe_prior$ID), function(g) {
    labs <- as.character(g$PRIOR)
    runs <- if (length(labs)) labs[c(TRUE, labs[-1] != labs[-length(labs)])] else character(0)
    data.frame(ID = g$ID[1], N_TRANS = max(length(runs) - 1L, 0L), stringsAsFactors = FALSE)
  })
)
if (is.null(transition_df) || !nrow(transition_df)) transition_df <- data.frame(ID = matched_ids, N_TRANS = NA_real_, stringsAsFactors = FALSE)

sleep_rule_df <- merge(sleep_wide, transition_df, by = "ID", all.x = TRUE)
sleep_rule_df$MAX_SLEEP_STAGE_MIN <- apply(sleep_rule_df[c("R", "N1", "N2", "N3")], 1, function(x) max(x, na.rm = TRUE))
sleep_rule_df$MAX_SLEEP_STAGE_PROP <- ifelse(sleep_rule_df$TST > 0, sleep_rule_df$MAX_SLEEP_STAGE_MIN / sleep_rule_df$TST, NA_real_)
sleep_rule_df$FAIL_TST_LT_120 <- sleep_rule_df$TST < 120
sleep_rule_df$FAIL_N2_LT_30 <- sleep_rule_df$N2 < 30
sleep_rule_df$FAIL_R_LT_10 <- sleep_rule_df$R < 10
sleep_rule_df$FAIL_STAGE_GT_90PCT_TST <- sleep_rule_df$MAX_SLEEP_STAGE_PROP > 0.90
sleep_rule_df$FAIL_TRANS_LT_10 <- sleep_rule_df$N_TRANS < 10
sleep_rule_df$FAIL_ANY <- with(sleep_rule_df, FAIL_TST_LT_120 | FAIL_N2_LT_30 | FAIL_R_LT_10 | FAIL_STAGE_GT_90PCT_TST | FAIL_TRANS_LT_10)

k_pre_post <- merge(d1_pre[c("ID", "K", "K3")], d1_post[c("ID", "K", "K3")], by = "ID", suffixes = c("0", "1"), all = FALSE)
sleep_rule_df <- merge(sleep_rule_df, k_pre_post, by = "ID", all.x = TRUE)

sleep_rule_fail <- sleep_rule_df[sleep_rule_df$FAIL_ANY, c("ID", "K0", "K30", "K1", "K31", "TST", "R", "N1", "N2", "N3", "MAX_SLEEP_STAGE_PROP", "N_TRANS", "FAIL_TST_LT_120", "FAIL_N2_LT_30", "FAIL_R_LT_10", "FAIL_STAGE_GT_90PCT_TST", "FAIL_TRANS_LT_10")]
sleep_rule_fail <- sleep_rule_fail[order(sleep_rule_fail$TST, sleep_rule_fail$ID), , drop = FALSE]
names(sleep_rule_fail)[names(sleep_rule_fail) == "K0"] <- "K_PRE"
names(sleep_rule_fail)[names(sleep_rule_fail) == "K30"] <- "K3_PRE"
names(sleep_rule_fail)[names(sleep_rule_fail) == "K1"] <- "K_POST"
names(sleep_rule_fail)[names(sleep_rule_fail) == "K31"] <- "K3_POST"

pass_ids <- setdiff(matched_ids, sleep_rule_fail$ID)

d1_gssc <- d1_gssc[d1_gssc$ID %in% pass_ids, , drop = FALSE]
d1_pre <- d1_pre[d1_pre$ID %in% pass_ids, , drop = FALSE]
d1_post <- d1_post[d1_post$ID %in% pass_ids, , drop = FALSE]
d2_gssc <- d2_gssc[d2_gssc$ID %in% pass_ids, , drop = FALSE]
d2_gssc_pr1_all <- d2_gssc_pr1_all[d2_gssc_pr1_all$ID %in% pass_ids, , drop = FALSE]
d2_pre <- d2_pre[d2_pre$ID %in% pass_ids, , drop = FALSE]
d2_post <- d2_post[d2_post$ID %in% pass_ids, , drop = FALSE]
d2_post_pr1_all <- d2_post_pr1_all[d2_post_pr1_all$ID %in% pass_ids, , drop = FALSE]
dc_a <- dc_a[dc_a$ID %in% pass_ids, , drop = FALSE]
dc_b <- dc_b[dc_b$ID %in% pass_ids, , drop = FALSE]
de1 <- de1[de1$ID %in% pass_ids, , drop = FALSE]
de2 <- de2[de2$ID %in% pass_ids, , drop = FALSE]

m1_pre_gssc <- merge(d1_gssc[c("ID", metrics_o1)], d1_pre[c("ID", metrics_o1)], by = "ID", suffixes = c(".left", ".right"), all = FALSE)
m1_post_gssc <- merge(d1_gssc[c("ID", metrics_o1)], d1_post[c("ID", metrics_o1)], by = "ID", suffixes = c(".left", ".right"), all = FALSE)
m1_pre_post <- merge(d1_pre[c("ID", metrics_o1)], d1_post[c("ID", metrics_o1)], by = "ID", suffixes = c(".left", ".right"), all = FALSE)

res1_pre_gssc <- pair_summary_o1(m1_pre_gssc, metrics_o1)
names(res1_pre_gssc)[3:5] <- c("mean_gssc", "mean_pre", "mean_pre_minus_gssc")
res1_post_gssc <- pair_summary_o1(m1_post_gssc, metrics_o1)
names(res1_post_gssc)[3:5] <- c("mean_gssc", "mean_post", "mean_post_minus_gssc")
res1_pre_post <- pair_summary_o1(m1_pre_post, metrics_o1)
names(res1_pre_post)[3:5] <- c("mean_pre", "mean_post", "mean_post_minus_pre")

m2_pre_gssc <- merge(d2_gssc[c("ID", "SS", metrics_o2)], d2_pre[c("ID", "SS", metrics_o2)], by = c("ID", "SS"), suffixes = c(".left", ".right"), all = FALSE)
m2_post_gssc <- merge(d2_gssc[c("ID", "SS", metrics_o2)], d2_post[c("ID", "SS", metrics_o2)], by = c("ID", "SS"), suffixes = c(".left", ".right"), all = FALSE)
m2_pre_post <- merge(d2_pre[c("ID", "SS", metrics_o2)], d2_post[c("ID", "SS", metrics_o2)], by = c("ID", "SS"), suffixes = c(".left", ".right"), all = FALSE)

res2_pre_gssc <- pair_summary_o2(m2_pre_gssc, metrics_o2)
names(res2_pre_gssc)[4:6] <- c("mean_gssc", "mean_pre", "mean_pre_minus_gssc")
res2_post_gssc <- pair_summary_o2(m2_post_gssc, metrics_o2)
names(res2_post_gssc)[4:6] <- c("mean_gssc", "mean_post", "mean_post_minus_gssc")
res2_pre_post <- pair_summary_o2(m2_pre_post, metrics_o2)
names(res2_pre_post)[4:6] <- c("mean_pre", "mean_post", "mean_post_minus_pre")

m2_pr1 <- merge(d2_gssc_pr1_all[c("ID", "SS", "PR1")], d2_post_pr1_all[c("ID", "SS", "PR1")], by = c("ID", "SS"), suffixes = c(".left", ".right"), all = FALSE)
res2_pr1_all <- do.call(
  rbind,
  lapply(sort(unique(m2_pr1$SS)), function(ss) {
    idx <- m2_pr1$SS == ss
    s <- paired_summary(m2_pr1[idx, "PR1.left"], m2_pr1[idx, "PR1.right"])
    data.frame(
      metric = "PR1",
      SS = ss,
      n = s$n,
      mean_gssc = s$mean_a,
      mean_post = s$mean_b,
      mean_post_minus_gssc = s$mean_diff,
      dir = dir_label(s$mean_diff),
      t = s$t,
      df = s$df,
      p = s$p,
      ci_lo = s$ci_lo,
      ci_hi = s$ci_hi,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
)

mc <- merge(dc_a[c("ID", "OBS", "PRED", metrics_conf)], dc_b[c("ID", "OBS", "PRED", metrics_conf)], by = c("ID", "OBS", "PRED"), suffixes = c(".gssc", ".hd"), all = FALSE)
res_conf <- summarize_metric_block(mc, c("OBS", "PRED"), metrics_conf)
metric_order <- c("N", "P_COND_OBS", "P_COND_PRED")
res_conf$metric <- factor(res_conf$metric, levels = metric_order)
res_conf$OBS <- factor(res_conf$OBS, levels = c("W", "R", "N1", "N2", "N3", "?"))
res_conf$PRED <- factor(res_conf$PRED, levels = c("W", "R", "N1", "N2", "N3", "?"))
res_conf <- res_conf[order(res_conf$metric, res_conf$OBS, res_conf$PRED), ]
res_conf$metric <- as.character(res_conf$metric)
res_conf$OBS <- as.character(res_conf$OBS)
res_conf$PRED <- as.character(res_conf$PRED)

res_etype1 <- mean_summary_block(de1, c("MDL", "ETYPE"), c("ACC", "N"))
res_etype1$ETYPE <- factor(res_etype1$ETYPE, levels = c("AAA", "AAX", "XAA", "XAX", "TRN"))
res_etype1 <- res_etype1[order(res_etype1$MDL, res_etype1$ETYPE), ]
res_etype1$ETYPE <- as.character(res_etype1$ETYPE)

res_etype2 <- mean_summary_block(de2, c("MDL", "ETYPE", "SS"), c("ACC", "N"))
res_etype2$ETYPE <- factor(res_etype2$ETYPE, levels = c("OAO", "AAA", "AAX", "XAA", "XAX", "TRN"))
res_etype2$SS <- factor(res_etype2$SS, levels = c("W", "R", "N1", "N2", "N3", "?"))
res_etype2 <- res_etype2[order(res_etype2$MDL, res_etype2$ETYPE, res_etype2$SS), ]
res_etype2$ETYPE <- as.character(res_etype2$ETYPE)
res_etype2$SS <- as.character(res_etype2$SS)

res_low_sleep <- sleep_wide[sleep_wide$ID %in% pass_ids, c("ID", "TST", "W", "R", "N1", "N2", "N3", "SCORED_TOTAL"), drop = FALSE]
res_low_sleep <- head(res_low_sleep[order(res_low_sleep$TST, res_low_sleep$SCORED_TOTAL, res_low_sleep$ID), , drop = FALSE], 10L)

cat("ID list:", id_file, "\n")
cat("Classification file:", demo_file, "\n")
cat("IDs from mesa7.notin5.lst:", length(ids_base), "\n")
cat("IDs with psgqs_study_classification == 1:", length(demo_ids), "\n")
cat("Selected IDs after intersection:", length(ids), "\n")
cat("Matched IDs before sleep-rule filter:", length(matched_ids), "\n")
cat("Sleep-rule failures:", nrow(sleep_rule_fail), "of", length(matched_ids), "\n")
cat("Matched IDs after sleep-rule filter:", nrow(m1_post_gssc), "\n")
cat("Matched o.1 IDs:", nrow(m1_post_gssc), "\n")
cat("Matched o.2 ID/SS rows:", nrow(m2_post_gssc), "\n")
cat("Matched o.conf ID/OBS/PRED rows:", nrow(mc), "\n")
cat("Matched o.etype1 rows:", nrow(de1), "\n")
cat("Matched o.etype2 rows:", nrow(de2), "\n")

print_block("o.1: K / K3, Pre-CODA vs GSSC", res1_pre_gssc)
print_block("o.1: K / K3, Post-CODA vs GSSC", res1_post_gssc)
print_block("o.1: K / K3, Pre-CODA vs Post-CODA", res1_pre_post)
print_block("o.2: SS-Conditional F1 / RECALL / PREC / PR1, Pre-CODA vs GSSC", res2_pre_gssc)
print_block("o.2: SS-Conditional F1 / RECALL / PREC / PR1, Post-CODA vs GSSC", res2_post_gssc)
print_block("o.2: SS-Conditional F1 / RECALL / PREC / PR1, Pre-CODA vs Post-CODA", res2_pre_post)
print_block("o.2: PR1 Including ?, Post-CODA vs GSSC", res2_pr1_all)
print_block("o.conf: Confusion Matrix Cells", res_conf)
print_block("o.etype1: POPS/CODA ETYPE Summary", res_etype1)
print_block("o.etype2: POPS/CODA ETYPE x SS Summary", res_etype2)
print_block("Low-Sleep Subjects After All Current Filters", res_low_sleep)
print_block("Sleep-Rule Failures After All Current Filters", sleep_rule_fail)
