# Shared dataset switch for the manuscript figures.
#
# The species tree and the VGP table exist in two versions (see README.md):
#
#   v1  the tree the manuscript was written against -- 122 tips, frozen,
#       not regenerable (pruned two months before its table was built)
#   v2  rebuilt by data_prep/build_vgp_tables.R -- 137 tips, strict superset
#
# Figures that touch the tree source this file and read TREE_FILE / VGP_TABLE
# instead of hardcoding a path, so switching versions is a one-line edit here
# and figures land in the matching figures/ subdirectory.
#
# Usage in a figure script:
#     source(file.path(dirname(dirname(sys.frame(1)$ofile)), "_dataset.R"))
# or, when sourcing interactively in RStudio, simply:
#     source("plots/_dataset.R")

# ---- switch this line ----
DATASET <- "v2"          # "v1" (manuscript) or "v2" (updated)
# --------------------------

if (!DATASET %in% c("v1", "v2")) stop("DATASET must be 'v1' or 'v2', got: ", DATASET)

INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"

.suffix    <- if (DATASET == "v2") "_v2" else ""

# ---- de-mirrored V gene calls --------------------------------------------
# The IGH V caller writes nearly every gene twice, once per strand. The
# de-mirrored call set collapses each pair to the real call and corrects the
# strand of lone calls stored reverse-complemented; see
# docs/demirrored_reproduction.md and repeat_alignment/README.md.
#
# DEMIRRORED is the single switch for every figure that reads gene calls or V
# gene counts. FALSE restores the submitted behaviour exactly.
DEMIRRORED <- TRUE

# The manuscript gene list and its de-mirrored twin. Drop-in interchangeable:
# same columns, the de-mirrored one adds StrandSource.
#
# The "igl_h3_n7" lineage is what every manuscript figure reads -- the suffix
# records the IGL RSS calling thresholds, and IGL RSS detection differs 2.3-fold
# from gene_list.csv, so the two must never be mixed inside one figure. Each
# lineage has its own de-mirrored twin, built by scan_strand_mirroring.py from
# that same list, so DEMIRRORED changes one thing and one thing only.
#
#   gene_list-igl_h3_n7.csv  ->  strand_mirroring_h3n7_genes.csv
#   gene_list.csv            ->  strand_mirroring_all_genes.csv
GENE_LIST_FILE <- file.path(INPUT_DIR, if (DEMIRRORED) {
  "strand_mirroring_h3n7_genes.csv"
} else {
  "gene_list-igl_h3_n7.csv"
})

# Which V gene count column to use out of summary_features.csv / the VGP tables.
# NumV is the raw (mirror-inflated) call count and is also baked into the locus
# FASTA filenames, so it is never overwritten -- NumV_demirrored sits beside it.
# Written by data_prep/create_summary_tables_clean.R --demirrored.
NUMV_COL <- if (DEMIRRORED) "NumV_demirrored" else "NumV"

# The de-mirrored VGP table and tree are built separately, because dropping the
# mirrored duplicates pushes two species (Melopsittacus undulatus, Lathamus
# discolor) below the NumV > 2 cut: 125 species instead of 127. Built with
#   build_vgp_tables.R --suffix _v2_demirrored --numv-col NumV_demirrored
# TABLE_SUFFIX is the suffix every derived table of this dataset carries, so a
# script needing one not named here can build its own path from it.
TABLE_SUFFIX <- paste0(.suffix, if (DEMIRRORED) "_demirrored" else "")
TREE_FILE  <- file.path(INPUT_DIR, sprintf("vgp_birds%s.nwk", TABLE_SUFFIX))
VGP_TABLE  <- file.path(INPUT_DIR, sprintf("IGH_VGP_table%s.tsv", TABLE_SUFFIX))
IGH_TABLE  <- file.path(INPUT_DIR, sprintf("IGH_table%s.tsv", TABLE_SUFFIX))

# Figures are exported by hand for the manuscript (better control over font sizes
# and framing than ggsave gives). The ggsave calls in the figure scripts exist so
# the pipeline reproduces every panel unattended; treat their output as a check,
# not as the final artwork.
# Figures normally land in figures/{DATASET}. Set BIRD_IG_FIG_SUBDIR to send a
# whole run somewhere else without editing every script -- e.g. the December
# revision set, which is the same v2 dataset re-rendered on the de-mirrored V
# gene calls:
#     BIRD_IG_FIG_SUBDIR=manuscript_december Rscript plots/manuscript/figure_1c.R
FIG_SUBDIR <- Sys.getenv("BIRD_IG_FIG_SUBDIR", unset = DATASET)
FIG_DIR <- file.path(REPO_DIR, "figures", FIG_SUBDIR)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

fig_path <- function(name) file.path(FIG_DIR, name)

# svglite handles UTF-8 (beta, lambda in the phylolm annotations); the default
# svg device silently drops them with a "conversion failure in mbcsToSbcs" warning.
# Standard canvas for the non-tree manuscript figures: 1472 x 472 px at 96 dpi,
# which is the size the hand-exported versions in figures/ already use
# (1103 x 354 pt = 1472 x 472 px). Tree figures are tall and set their own.
FIG_WIDTH_PX  <- 1472
FIG_HEIGHT_PX <- 472
FIG_DPI       <- 96

# SVGs go through the cairo device, which is what RStudio's "Export -> SVG" uses.
# It draws text as glyph outlines, so the font is baked into the file and cannot
# fall back to something else on another machine.
#
# svglite keeps text as text, which sounds nicer, but it writes a single
# font-family with no fallback (`font-family: "Liberation Sans"`). Any viewer
# without that exact font silently drops to its default serif -- which is why the
# figures were coming out looking like Times New Roman.
#
# The trade-off is that text is no longer selectable or editable in the SVG. The
# hand-exported figures in figures/ already have that property, so this matches
# them rather than changing them.
save_fig <- function(name, plot,
                     width = FIG_WIDTH_PX, height = FIG_HEIGHT_PX,
                     units = "px", dpi = FIG_DPI) {
  path <- fig_path(name)

  # "in" is a reserved word in R, so it has to be quoted as a switch label.
  to_inches <- function(x) switch(units,
    px = x / dpi, "in" = x, cm = x / 2.54, mm = x / 25.4,
    stop("unsupported units: ", units))
  w_in <- to_inches(width)
  h_in <- to_inches(height)

  if (grepl("\\.svg$", name) && isTRUE(capabilities("cairo"))) {
    grDevices::svg(path, width = w_in, height = h_in)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot)
  } else {
    ggplot2::ggsave(path, plot, width = w_in, height = h_in, units = "in", dpi = dpi)
  }
  message(sprintf("[figure] wrote %s (%gx%g %s)", path, width, height, units))
  invisible(path)
}

# ---- per-species MinDir --------------------------------------------------
# Fraction of V genes on the majority strand, per species and locus, aggregated
# exactly the way plots/manuscript/mindir_tree.R aggregates it: per contig, then
# gene-count-weighted to the haplotype, then unweighted across haplotypes of the
# same species. A contig carrying one gene scores 1.0 by construction, which is
# why the haplotype step is weighted rather than a plain mean.
#
# Lives here because two figures need the same numbers: the MinDir butterfly and
# Figure 1B, which compares birds against mammals and reptiles. Computing it
# twice is how the two would quietly disagree.
#
# Returns LatinName (lowercase, underscores -- the key all_species_stats uses),
# IGH_MinDir, IGL_MinDir, and the gene counts each came from.
species_mindir <- function(gene_list_file = GENE_LIST_FILE,
                           vgp_table = VGP_TABLE) {
  stopifnot(file.exists(gene_list_file), file.exists(vgp_table))
  gl <- data.table::fread(gene_list_file)
  gl[, c("GrpOrder", "Species", "Haplotype") :=
       data.table::tstrsplit(Source, "/", fixed = TRUE)]
  gl <- gl[Locus %in% c("IGH", "IGL")]

  frac <- function(x) { tbl <- table(x); max(tbl) / sum(tbl) }

  per_contig <- gl[, .(MinDir = frac(Strand), nGenes = .N),
                   by = .(Species, Haplotype, Locus, Contig)]
  per_hap <- per_contig[, .(MinDir = stats::weighted.mean(MinDir, nGenes),
                            nGenes = sum(nGenes)),
                        by = .(Species, Haplotype, Locus)]
  per_sp <- per_hap[, .(MinDir = mean(MinDir), nGenes = sum(nGenes)),
                    by = .(Species, Locus)]

  wide <- data.table::dcast(per_sp, Species ~ Locus,
                            value.var = c("MinDir", "nGenes"))
  # Common name -> scientific name. The VGP table is the only place the two are
  # tied together; a species absent from it has no tree tip either, so dropping
  # it here loses nothing a figure could have plotted.
  vgp <- data.table::fread(vgp_table)
  map <- unique(vgp[, .(Species, LatinName)])
  out <- merge(wide, map, by = "Species")
  out[, LatinName := tolower(gsub(" ", "_", LatinName))]

  for (nm in c("MinDir_IGH", "MinDir_IGL", "nGenes_IGH", "nGenes_IGL")) {
    if (!nm %in% names(out)) out[[nm]] <- NA_real_
  }
  data.table::setnames(out,
    c("MinDir_IGH", "MinDir_IGL", "nGenes_IGH", "nGenes_IGL"),
    c("IGH_MinDir", "IGL_MinDir", "IGH_nGenes", "IGL_nGenes"))
  out[, .(LatinName, Species, IGH_MinDir, IGL_MinDir, IGH_nGenes, IGL_nGenes)]
}

message(sprintf("[dataset] %s  tree=%s  table=%s  figures -> %s",
                DATASET, basename(TREE_FILE), basename(VGP_TABLE), FIG_DIR))
message(sprintf("[dataset] demirrored=%s  genes=%s  numv=%s",
                DEMIRRORED, basename(GENE_LIST_FILE), NUMV_COL))

for (f in c(TREE_FILE, VGP_TABLE)) {
  if (!file.exists(f)) stop("Missing dataset file: ", f,
                            "\nBuild it with data_prep/build_vgp_tables.R")
}
