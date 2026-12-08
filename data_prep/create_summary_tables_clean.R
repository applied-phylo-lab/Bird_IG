#!/usr/bin/env Rscript
# Build the index tables that drive the rest of the pipeline, from Daniel's
# ig_contig_list.csv (one row per haplotype x locus x contig).
#
# Writes:
#   summary_features.csv     every locus, every contig  -- the workflow's index
#   IGH_filtered_table.tsv   IGH only, NumV > min_numv  -- inversion analyses
#   filtered_table.tsv       every locus, tab separated
#
# Usage:
#   Rscript data_prep/create_summary_tables_clean.R \
#       [-i INPUT_DIR] [--input CSV] [--min-numv N]
#
# Defaults keep the previous hardcoded behaviour, so the file can still be
# sourced interactively in RStudio with no arguments.

suppressPackageStartupMessages(library(data.table))

# ---- argument parsing (base R, so no extra package is needed) --------------
INPUT_DIR <- "/local/storage/kav67/clean_birds"
INPUT_CSV <- NULL
MIN_NUMV  <- 2
# De-mirrored V gene counts, added as NumV_demirrored beside NumV.
#
# NumV never changes: workflow/rules/align.smk builds the locus FASTA path out of
# it ({locus}_{contig}_{numv}Vs.fasta, named by the upstream extraction), so
# rewriting it in place makes every stage-2 job lose its input and the workflow
# dies on a missing file. See docs/demirrored_reproduction.md.
DEMIRRORED <- NULL   # path to strand_mirroring_all.tsv, or "" for the default
# ig_contig_list.csv also carries TRA/TRB/TRD/TRG, which are leftover annotation
# from the shared upstream pipeline and out of scope here (see CLAUDE.md).
LOCI      <- c("IGH", "IGL")
# Haplotypes deliberately kept out of the cross-species analysis, with reasons.
EXCLUDE   <- NULL

# Parsed at top level on purpose: wrapping this in local() and using <<- for the
# counter assigns to the global i, never the loop's own, and spins forever.
.args <- commandArgs(trailingOnly = TRUE)
.i <- 1L
while (.i <= length(.args)) {
  .key <- .args[.i]
  if (.key %in% c("-h", "--help")) {
    cat("Usage: create_summary_tables_clean.R [-i INPUT_DIR]",
        "[--input CSV] [--min-numv N] [--loci IGH,IGL]",
        "[--exclude config/excluded_haplotypes.csv]",
        "[--demirrored [strand_mirroring_all.tsv]]\n")
    quit(status = 0)
  }
  if (.key == "--demirrored" &&
      (.i == length(.args) || startsWith(.args[.i + 1L], "-"))) {
    DEMIRRORED <- ""          # flag with no value: use the default path
    .i <- .i + 1L
    next
  }
  if (.i == length(.args)) stop("Missing value for argument: ", .key)
  .val <- .args[.i + 1L]
  if (.key %in% c("-i", "--input_dir")) {
    INPUT_DIR <- .val
  } else if (.key == "--input") {
    INPUT_CSV <- .val
  } else if (.key == "--min-numv") {
    MIN_NUMV <- as.integer(.val)
  } else if (.key == "--loci") {
    LOCI <- strsplit(.val, ",", fixed = TRUE)[[1]]
  } else if (.key == "--exclude") {
    EXCLUDE <- .val
  } else if (.key == "--demirrored") {
    DEMIRRORED <- .val
  } else {
    stop("Unknown argument: ", .key)
  }
  .i <- .i + 2L
}
rm(.args, .i, .key, .val)

dir <- sub("/+$", "", INPUT_DIR)
input_csv      <- if (is.null(INPUT_CSV)) file.path(dir, "ig_contig_list.csv") else INPUT_CSV
output_all     <- file.path(dir, "summary_features.csv")
output_igh     <- file.path(dir, "IGH_filtered_table.tsv")
output_all_tsv <- file.path(dir, "filtered_table.tsv")

if (!file.exists(input_csv)) stop("Contig list not found: ", input_csv)

dt <- fread(input_csv)

# Source looks like "#Order/Species/Haplotype"
dt[, Source := sub("^#", "", Source)]
dt[, c("Order", "Species", "Haplotype") := tstrsplit(Source, "/", fixed = TRUE)]
dt[, NumV := `Number of Genes (before filtering)`]

formatted <- dt[Locus %in% LOCI, .(Order, Species, Haplotype, Locus, Contig, NumV)]

# ---- de-mirrored V gene counts --------------------------------------------
# NumV above is the raw call count: the IGH V caller writes nearly every gene
# twice, once per strand, so it is roughly double the real count and unevenly so
# (kept fraction 0.07-0.80 per haplotype). NumV_demirrored is the collapsed count
# from repeat_alignment/scan_strand_mirroring.py, joined per contig.
#
# Added as a second column rather than replacing NumV -- see the note at the top.
# Rows with no de-mirroring record get NA, not 0, so a missing scan can never be
# mistaken for a locus with no genes.
if (!is.null(DEMIRRORED)) {
  dm_path <- if (nzchar(DEMIRRORED)) DEMIRRORED else
    file.path(dir, "strand_mirroring_all.tsv")
  if (!file.exists(dm_path)) {
    stop("De-mirrored scan not found: ", dm_path,
         "\nBuild it with:\n  python repeat_alignment/scan_strand_mirroring.py",
         " -i ", dir, " --all-sources --write-genes -o ",
         file.path(dir, "strand_mirroring_all"))
  }
  dm <- fread(dm_path)
  dm <- dm[, .(NumV_demirrored = sum(n_decided, na.rm = TRUE)),
           by = .(Order = order, Species = species, Haplotype = haplotype,
                  Locus = locus, Contig = contig)]
  before <- nrow(formatted)
  formatted <- merge(formatted, dm,
                     by = c("Order", "Species", "Haplotype", "Locus", "Contig"),
                     all.x = TRUE, sort = FALSE)
  stopifnot(nrow(formatted) == before)
  n_na <- sum(is.na(formatted$NumV_demirrored))
  cat(sprintf("De-mirrored counts from %s\n", dm_path))
  cat(sprintf("  matched %d of %d rows (%d left NA)\n",
              before - n_na, before, n_na))
  cat(sprintf("  NumV total %d -> NumV_demirrored total %d (%.1f%% kept)\n",
              sum(formatted$NumV, na.rm = TRUE),
              sum(formatted$NumV_demirrored, na.rm = TRUE),
              100 * sum(formatted$NumV_demirrored, na.rm = TRUE) /
                sum(formatted$NumV, na.rm = TRUE)))
}

# Drop deliberately excluded haplotypes (see config/excluded_haplotypes.csv).
# Reported individually so a silent drop can never go unnoticed.
if (!is.null(EXCLUDE)) {
  if (!file.exists(EXCLUDE)) stop("Exclusion list not found: ", EXCLUDE)
  ex <- fread(EXCLUDE)
  missing_cols <- setdiff(c("Order", "Species", "Haplotype"), names(ex))
  if (length(missing_cols)) {
    stop("Exclusion list is missing column(s): ", paste(missing_cols, collapse = ", "))
  }
  before <- nrow(formatted)
  keys   <- formatted[, paste(Order, Species, Haplotype, sep = "/")]
  ex_keys <- ex[, paste(Order, Species, Haplotype, sep = "/")]
  unmatched <- setdiff(ex_keys, unique(keys))
  formatted <- formatted[!keys %in% ex_keys]
  cat(sprintf("Excluded %d rows for %d haplotypes (%s):\n",
              before - nrow(formatted), length(intersect(ex_keys, unique(keys))), EXCLUDE))
  for (i in seq_len(nrow(ex))) {
    k <- ex_keys[i]
    if (k %in% unmatched) next
    cat(sprintf("  - %s\n      %s\n", k,
                if ("Reason" %in% names(ex)) ex$Reason[i] else "(no reason given)"))
  }
  # An entry that matches nothing usually means the upstream name changed again.
  for (k in unmatched) cat(sprintf("  ! not found in the contig list: %s\n", k))
}
# Deliberately still NumV, not NumV_demirrored: this table is the workflow index,
# and the stage-2 locus FASTA paths are keyed on the raw count. Filtering on the
# de-mirrored count here would silently drop contigs the alignments already exist
# for. The de-mirrored filter belongs in build_vgp_tables.R, which feeds phylolm.
formatted_igh <- formatted[Locus == "IGH"][NumV > MIN_NUMV]

# fwrite for all three -- the previous version called readr::write_tsv without
# attaching readr, so it only worked if the session happened to have it loaded.
fwrite(formatted, output_all)
fwrite(formatted_igh, output_igh, sep = "\t")
fwrite(formatted, output_all_tsv, sep = "\t")

cat(sprintf("Kept loci: %s\n", paste(LOCI, collapse = ", ")))
cat("Done. Wrote:\n")
cat(sprintf(" - %s (%d rows)\n", output_all, nrow(formatted)))
cat(sprintf(" - %s (%d rows, IGH with NumV > %d)\n",
            output_igh, nrow(formatted_igh), MIN_NUMV))
cat(sprintf(" - %s (%d rows)\n", output_all_tsv, nrow(formatted)))
