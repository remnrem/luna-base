#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 250)

args <- commandArgs(trailingOnly = TRUE)

oe_file <- if (length(args) >= 1L) args[1] else "/Users/smp37/dropbox/doc/luna/apps/12-coda-hd/o.e"
gssc_dir <- if (length(args) >= 2L) args[2] else "/Users/smp37/my-dropbox/mesa/gssc"
out_dir <- if (length(args) >= 3L) args[3] else "/Users/smp37/my-dropbox/mesa/gssc2"

message("Reading exclusion table: ", oe_file)
oe <- read.delim(oe_file, sep = "\t", header = TRUE, quote = "", na.strings = "NA")

# A row is usable only if it is explicitly present in o.e and the posterior
# outputs were emitted. Missing rows or rows with NA posterior/confidence values
# are treated as excluded.
oe$included <- !is.na(oe$CONF) &
  !is.na(oe$PP_N1) &
  !is.na(oe$PP_N2) &
  !is.na(oe$PP_N3) &
  !is.na(oe$PP_R) &
  !is.na(oe$PP_W)

usable_epochs <- split(oe$E[oe$included], oe$ID[oe$included])

eannot_files <- list.files(gssc_dir, pattern = "\\.csv\\.eannot$", full.names = TRUE)
if (!length(eannot_files)) {
  stop("No .csv.eannot files found in ", gssc_dir)
}

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

total_rows <- 0L
total_masked <- 0L
total_kept <- 0L

for (eannot_file in eannot_files) {
  file_id <- sub("\\.csv\\.eannot$", "", basename(eannot_file))
  include_set <- usable_epochs[[file_id]]
  include_lookup <- if (length(include_set)) as.character(include_set) else character(0)

  lines <- readLines(eannot_file, warn = FALSE)
  out_lines <- lines

  if (length(lines)) {
    for (i in seq_along(lines)) {
      epoch1 <- i
      keep_epoch <- as.character(epoch1) %in% include_lookup

      total_rows <- total_rows + 1L
      if (keep_epoch) {
        total_kept <- total_kept + 1L
      } else {
        out_lines[i] <- "?"
        total_masked <- total_masked + 1L
      }
    }
  }

  writeLines(out_lines, file.path(out_dir, basename(eannot_file)))
}

message("Processed ", length(eannot_files), " .csv.eannot files")
message("Kept epochs   : ", total_kept)
message("Masked epochs : ", total_masked)
message("Total epochs  : ", total_rows)
message("Output dir    : ", out_dir)
