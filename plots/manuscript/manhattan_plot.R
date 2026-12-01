# Manhattan plot -- inversion density in sliding windows across a whole genome,
# placing the IG loci against a genome-wide background.
#
# Four datasets: the exploratory plots near the top use the zebra finch;
# the house finch (bHaeMex1.pri) is the panel as first submitted; the house
# sparrow (bPasDom1_pri) is the replacement, in which IGH sits on an assigned
# chromosome (36) instead of an unplaced contig; the common goldeneye
# (bBucCla1_pri, chromosome 33) is a second, independent panel in another order.
# Reviewers asked for a species where the locus is placed, and no house finch
# haplotype has IGH assigned -- all 34 of them carry it on an unplaced contig
# (see {INPUT_DIR}/ig_chromosome_assignment.tsv).
#
# In all three species with a measured background, the IGH window is the single
# most inversion-dense window in its genome at matched window size:
#   house finch     w=108,520  rank 1 of 10,489  n=860
#   house sparrow   w=357,659  rank 1 of  3,647  n=2,796
#   common goldeneye w=83,825  rank 1 of 13,645  n=489
#
# Window size is not cosmetic. sliding_window2.py counts only inversions with
# BOTH ends inside a window, so counts rise faster than linearly with window
# size and a locus must be compared against windows of its own size. The house
# finch used 108,520 bp = the end coordinate of its locus, which makes window 1
# of its contig exactly the locus; the house sparrow uses 357,659 bp = its IGH
# locus length. The two panels' y-axes are therefore NOT comparable to each
# other.
#
# Inputs come from manhattan_plot_inversion_coverage/self_align_inversions.py then
# sliding_window2.py; neither is part of the Snakemake workflow yet.
#
# Figures are exported by hand for the manuscript -- the save_fig calls are for
# unattended reproduction, not final artwork.

library(ggplot2)
library(dplyr)
library(readr)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# === INPUT ===
# Two earlier reads were stacked here and immediately overwritten; the first
# pointed at inversion_window_summary.tsv, which no longer exists, so the script
# died on line 6 before reaching anything.
ZEBRAFINCH_WINDOWS <- "/local/storage/kav67/zebrafinch/window_summary_deduplicated.tsv"
HOUSEFINCH_WINDOWS <- file.path(
  INPUT_DIR, "Songbirds/House_Finch/bHaeMex1.pri/self_align_contigs",
  "window_summary_deduplicated.tsv")
HOUSESPARROW_WINDOWS <- file.path(
  INPUT_DIR, "Songbirds/House_Sparrow/bPasDom1_pri/self_align_contigs",
  "window_summary_deduplicated.tsv")
GOLDENEYE_WINDOWS <- file.path(
  INPUT_DIR, "Waterfowl/Common_Goldeneye/bBucCla1_pri/self_align_contigs",
  "window_summary_deduplicated.tsv")
# Homopolymer richness in 10 kb bins, keyed by RefSeq accession (NC_*) rather
# than the GenBank accessions (OZ*) the window summaries use -- the assembly
# report carries both, so the join goes through it.
GOLDENEYE_HP     <- "/local/storage/kav67/goldeneye/bBucCla1.pri.hp10kb.bed"
GE_WINDOW        <- 83825   # the window size the goldeneye summary was built at

if (!file.exists(ZEBRAFINCH_WINDOWS)) {
  stop("Zebra finch windows not found: ", ZEBRAFINCH_WINDOWS)
}
inversions <- read_tsv(ZEBRAFINCH_WINDOWS, show_col_types = FALSE)

#california_scrub_jay
# optional: order contigs by size or name
inversions <- inversions %>%
  group_by(chr) %>%
  mutate(chr_len = max(window_end)) %>%
  ungroup() %>%
  arrange(chr, window_start)

# === BUILD CONTIG OFFSETS (for Manhattan-style continuous x-axis) ===
offsets <- inversions %>%
  group_by(chr) %>%
  summarise(chr_len = max(window_end)) %>%
  mutate(chr_start = lag(cumsum(chr_len), default = 0)) %>%
  select(chr, chr_start)

inversions <- inversions %>%
  left_join(offsets, by = "chr") %>%
  mutate(global_center = center + chr_start)

# === PLOT SETTINGS ===
highlight_chr<-"JAPYKC010000061.1"
highlight_chr<-"CM109827.1"

inversions <- inversions %>%
  mutate(color = ifelse(chr == highlight_chr, "IGH", "other"))

# === MANHATTAN PLOT ===
ggplot(inversions, aes(x = global_center, y = num_inversions, color = color)) +
  geom_point(aes(size = color)) +
  scale_size_manual(values = c("IGH" =1, "other" = 1)) +
  scale_color_manual(values = c("IGH" = "red", "other" = "black")) +
  labs(
    x = "Genomic position",
    y = "Inversion count per window"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_text(size = 14),
    axis.text.y = element_text(size = 10)
  )


ggplot(inversions, aes(x = global_center, y = covered_fraction, color = color)) +
  geom_point(aes(size = color)) +
  scale_size_manual(values = c("IGH" =1, "other" = 1)) +
  scale_color_manual(values = c("IGH" = "red", "other" = "black")) +
  labs(
    x = "Genomic position",
    y = "Inversion covered fraction"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_text(size = 14),
    axis.text.y = element_text(size = 10)
  )


# =====================================================================
# VERSION WITH ALTERNATING CHROMOSOME COLORS AND CHROMOSOME LABELS
# =====================================================================
# The contig names in the window summaries are GenBank accessions, so the
# accession -> chromosome mapping is taken from the NCBI assembly report
# (files under assembly_reports/, downloaded from the NCBI FTP site):
#   zebra finch bTaeGut7.mat  GCA_048771995.1  (CM1097xx.1 accessions)
#   house finch bHaeMex1.pri  GCF_027477595.1  (CM0502xx.1 / JAPYKC0100000xx.1)

report_dir <- "/home/kav67/Bird_IG/manhattan_plot_inversion_coverage/assembly_reports"

# --- read an NCBI assembly report and return accession -> chromosome ---
read_assembly_report <- function(path) {
  read_tsv(
    path,
    comment = "#",
    col_names = c("seq_name", "seq_role", "assigned_molecule",
                  "molecule_type", "genbank_accn", "relationship",
                  "refseq_accn", "assembly_unit", "seq_length", "ucsc_name"),
    col_types = cols(.default = col_character(), seq_length = col_double())
  ) %>%
    mutate(across(where(is.character), ~ gsub("\r", "", .x))) %>%
    # unlocalized scaffolds are drawn with the chromosome they belong to;
    # unplaced scaffolds have no chromosome and go into a trailing block
    mutate(chrom = ifelse(seq_role == "unplaced-scaffold",
                          "Unplaced", assigned_molecule)) %>%
    select(genbank_accn, refseq_accn, chrom, seq_length)
}

# --- sort key: chromosomes run 1, 1A, 2, 3, 4, 4A, ..., Z, W, MT, Unplaced ---
chrom_sort_key <- function(chrom) {
  lead_num <- suppressWarnings(as.numeric(sub("^([0-9]+).*$", "\\1", chrom)))
  special  <- match(chrom, c("Z", "W", "MT", "Unplaced"))
  tibble(
    key    = ifelse(!is.na(lead_num), lead_num, 1000 + special),
    suffix = sub("^[0-9]+", "", chrom)
  )
}

# --- attach chromosome names and Manhattan x-coordinates ---
add_chrom_coords <- function(df, report, unplaced_gap_frac = 0.012) {
  # accessions in the data may be GenBank or RefSeq
  map <- bind_rows(
    report %>% transmute(accn = genbank_accn, chrom, seq_length),
    report %>% transmute(accn = refseq_accn,  chrom, seq_length)
  ) %>% filter(!is.na(accn), accn != "na")

  df <- df %>% left_join(map, by = c("chr" = "accn"))
  missing <- unique(df$chr[is.na(df$chrom)])
  if (length(missing) > 0) {
    warning("no chromosome assignment for: ", paste(missing, collapse = ", "))
    df <- df %>% mutate(chrom = ifelse(is.na(chrom), "Unplaced", chrom))
  }

  # lay the sequences end to end: chromosomes in order, contigs within a
  # chromosome (the assembled molecule, then its unlocalized scaffolds)
  # ordered largest first
  seq_layout <- df %>%
    group_by(chr, chrom) %>%
    summarise(seq_length = max(seq_length[1], max(window_end), na.rm = TRUE),
              .groups = "drop") %>%
    bind_cols(chrom_sort_key(.$chrom)) %>%
    arrange(key, suffix, desc(seq_length)) %>%
    mutate(seq_start = lag(cumsum(seq_length), default = 0))

  # the unplaced scaffolds only add up to a sliver, too narrow for its axis
  # label; push the block right so the label clears the last chromosome
  gap <- unplaced_gap_frac * max(seq_layout$seq_start + seq_layout$seq_length)
  seq_layout <- seq_layout %>%
    mutate(seq_start = seq_start + ifelse(chrom == "Unplaced", gap, 0))

  chrom_layout <- seq_layout %>%
    group_by(chrom) %>%
    summarise(chrom_start = min(seq_start),
              chrom_end   = max(seq_start + seq_length),
              key = key[1], suffix = suffix[1], .groups = "drop") %>%
    arrange(key, suffix) %>%
    mutate(chrom_center = (chrom_start + chrom_end) / 2,
           band = row_number() %% 2)

  list(
    data = df %>%
      left_join(seq_layout %>% select(chr, seq_start), by = "chr") %>%
      left_join(chrom_layout %>% select(chrom, band), by = "chrom") %>%
      mutate(global_center = center + seq_start),
    chrom_layout = chrom_layout
  )
}

# --- x-axis ticks: label wide chromosomes individually, and collapse runs of
#     consecutive microchromosomes into a single range label ("23-39") ---
build_x_ticks <- function(cl, min_label_frac) {
  genome_len <- max(cl$chrom_end)
  cl <- cl %>%
    # only numbered chromosomes get merged; Z, W, MT and Unplaced keep their own
    mutate(small = (chrom_end - chrom_start) / genome_len < min_label_frac &
                     key < 1000)

  runs <- rle(cl$small)
  cl$run <- rep(seq_along(runs$lengths), runs$lengths)

  bind_rows(
    cl %>%
      filter(!small) %>%
      transmute(pos = chrom_center, label = chrom),
    cl %>%
      filter(small) %>%
      group_by(run) %>%
      summarise(pos = (min(chrom_start) + max(chrom_end)) / 2,
                label = if (n() == 1) first(chrom)
                        else paste0(first(chrom), "-", last(chrom)),
                .groups = "drop") %>%
      select(pos, label)
  ) %>%
    arrange(pos)
}

# --- the plot itself ---
# min_label_frac: chromosomes narrower than this fraction of the genome are
# merged into a range label. Raise it to merge more, set it to 0 to label
# every chromosome separately.
# highlight_chrom: name one chromosome (as the report labels it, e.g. "33") to
#   draw it in black while the alternating bands lighten, so it reads as emphasis
#   without introducing a hue. Default NULL leaves the existing panels untouched.
# colour_by: a column of `df` to colour points by on a continuous scale instead
#   of the alternating bands (used for the homopolymer panel).
manhattan_alt <- function(df, report, yvar, ylab, min_label_frac = 0.019,
                          highlight_chrom = NULL, colour_by = NULL) {
  lay <- add_chrom_coords(df, report)
  d   <- lay$data
  ticks <- build_x_ticks(lay$chrom_layout, min_label_frac)

  # "Unplaced" is a wide label sitting over a very narrow block. Tick labels
  # are centred on the tick, so pad it on the left: the visible text is pushed
  # into the right margin instead of colliding with the last chromosome.
  ticks <- ticks %>%
    mutate(label = ifelse(label == "Unplaced",
                          paste0(strrep(" ", 2 * nchar(label)), label), label))

  # band colours; a highlighted chromosome goes black and the rest step back
  band_pal <- c("0" = "grey25", "1" = "grey65")
  if (!is.null(highlight_chrom)) {
    band_pal <- c("0" = "grey55", "1" = "grey78", "hl" = "black")
    d <- d %>% mutate(band = ifelse(chrom == highlight_chrom, "hl",
                                    as.character(band)))
  }

  p <- if (is.null(colour_by)) {
    ggplot(d, aes(x = global_center, y = .data[[yvar]],
                  color = factor(band))) +
      geom_point(size = 0.9) +
      scale_color_manual(values = band_pal)
  } else {
    # Sequential, perceptually uniform, monotonic in lightness so it survives
    # greyscale printing; trimmed at both ends to keep the pale extreme visible
    # on white. Points are drawn low-to-high so the rich windows sit on top.
    #
    # The scale is clamped to the 1st-99th percentile. Homopolymer fraction has
    # a long right tail (5-95% spans 0.283-0.309 but the max is 0.461), so on a
    # raw scale a handful of outliers eat the whole ramp and every ordinary
    # window comes out the same colour. Values outside the limits are squished
    # to the end colours rather than dropped.
    lims <- stats::quantile(d[[colour_by]], c(0.01, 0.99), na.rm = TRUE)
    ggplot(d %>% arrange(.data[[colour_by]]),
           aes(x = global_center, y = .data[[yvar]],
               color = .data[[colour_by]])) +
      geom_point(size = 0.9) +
      scale_color_viridis_c(option = "mako", direction = -1,
                            begin = 0.1, end = 0.95,
                            limits = unname(lims), oob = scales::squish,
                            name = "Homopolymer\nfraction")
  }

  p +
    scale_x_continuous(breaks = ticks$pos, labels = ticks$label,
                       expand = expansion(mult = 0.01)) +
    labs(x = "Chromosome", y = ylab) +
    theme_classic() +
    theme(
      legend.position = if (is.null(colour_by)) "none" else "right",
      panel.background = element_blank(),
      plot.background = element_blank(),
      axis.text = element_text(size = 10),
      axis.ticks.x = element_blank(),
      axis.title = element_text(size = 14),
      # room for the "Unplaced" label, which overhangs its narrow block
      plot.margin = margin(5.5, 45, 5.5, 5.5)
    )
}

# === HOUSE FINCH (bHaeMex1.pri, GCF_027477595.1) ===
hf <- read_tsv(HOUSEFINCH_WINDOWS, show_col_types = FALSE)
hf_report <- read_assembly_report(
  file.path(report_dir, "GCF_027477595.1_bHaeMex1.pri_assembly_report.txt"))

p_counts <- manhattan_alt(hf, hf_report, "num_inversions",
                          "Inversion count per window")
p_counts

p_frac <- manhattan_alt(hf, hf_report, "covered_fraction",
                        "Inversion covered fraction")
p_frac

# --- where does IGL sit on this axis? -------------------------------------
# IGL is at CM050242.1:5522938-5545644, i.e. chromosome 19. Its x position is
# the locus midpoint plus that sequence's offset in the end-to-end layout.
igl_x <- local({
  lay <- add_chrom_coords(hf, hf_report)
  off <- lay$data %>% filter(chr == "CM050242.1") %>% slice(1) %>% pull(seq_start)
  (5522938 + 5545644) / 2 + off
})   # 921,528,336 of an axis spanning 0-1,155,016,870

p_counts_igl <- p_counts +
  annotate("segment", x = igl_x, xend = igl_x, y = -Inf, yend = Inf,
           colour = "red", linewidth = 0.4, linetype = "dashed") +
  annotate("text", x = igl_x, y = Inf, label = "IGL", colour = "red",
           vjust = 1.4, hjust = -0.2, size = 4)
p_counts_igl

save_fig("manhattan_inversions_bHaeMex1.svg",       p_counts)
save_fig("manhattan_covered_fraction_bHaeMex1.svg", p_frac)
save_fig("manhattan_inversions_bHaeMex1_IGL.svg",   p_counts_igl)

# === HOUSE SPARROW (bPasDom1_pri, GCA_036417665.1) ===
# Windows built with: sliding_window2.py --bed .../all_inversions.bed -w 357659
#
# Locus coordinates come from
#   {INPUT_DIR}/Songbirds/House_Sparrow/bPasDom1_pri/refined_ig_loci/summary.csv
# and NOT from the *_IGH.bed / *_IGL.bed files in the haplotype directory --
# those are indexed within the extracted locus sequence (they start at 10,000,
# the upstream flank), not along the chromosome. Using them puts the marker
# about 320 kb too far left.
#   IGH  CM071462.1 (chr 36)    323,155-680,814     357,659 bp  655 V genes
#   IGL  CM071442.1 (chr 17)  5,386,439-5,427,042    40,603 bp   22 V genes
# Chromosome 36 is only 746,635 bp, so IGH spans just under half of it.
hs <- read_tsv(HOUSESPARROW_WINDOWS, show_col_types = FALSE)
hs_report <- read_assembly_report(
  file.path(report_dir, "GCA_036417665.1_bPasDom1.hap1_assembly_report.txt"))

# Chromosome 36 is narrow enough that the default min_label_frac (0.019) folds
# it into the merged "12-37" tick label. Pass a smaller value (or 0) if the
# panel needs chr 36 named, at the cost of a crowded axis.
p_counts_hs <- manhattan_alt(hs, hs_report, "num_inversions",
                             "Inversion count per window")
p_counts_hs

p_frac_hs <- manhattan_alt(hs, hs_report, "covered_fraction",
                           "Inversion covered fraction")
p_frac_hs

# --- mark both loci on the axis ---
# x position = locus midpoint plus that sequence's offset in the end-to-end layout
locus_x <- function(df, report, contig, start, end) {
  lay <- add_chrom_coords(df, report)
  off <- lay$data %>% filter(chr == contig) %>% slice(1) %>% pull(seq_start)
  (start + end) / 2 + off
}
igh_x_hs <- locus_x(hs, hs_report, "CM071462.1",  323155,  680814)
igl_x_hs <- locus_x(hs, hs_report, "CM071442.1", 5386439, 5427042)

# The points already carry the only colour in the panel (the alternating
# chromosome bands), so the locus markers are black and are told apart by their
# labels, not by hue -- the figure has to survive greyscale printing.
mark_locus <- function(p, x, label) {
  p +
    annotate("segment", x = x, xend = x, y = -Inf, yend = Inf,
             colour = "black", linewidth = 0.4, linetype = "dashed") +
    annotate("text", x = x, y = Inf, label = label, colour = "black",
             vjust = 1.4, hjust = -0.2, size = 4)
}

p_counts_hs_marked <- p_counts_hs %>%
  mark_locus(igh_x_hs, "IGH") %>%
  mark_locus(igl_x_hs, "IGL")
p_counts_hs_marked

save_fig("manhattan_inversions_bPasDom1.svg",        p_counts_hs)
save_fig("manhattan_covered_fraction_bPasDom1.svg",  p_frac_hs)
save_fig("manhattan_inversions_bPasDom1_marked.svg", p_counts_hs_marked)

# === COMMON GOLDENEYE (bBucCla1_pri, GCA_964059595.1) ===
# A second panel in a different order (Anseriformes), to show the house sparrow
# result is not a songbird peculiarity. Windows built with:
#   sliding_window2.py --bed .../all_inversions.bed -w 83825
# 83,825 bp is this species' own IGH locus length -- see the note at the top of
# the script on why each panel uses its own.
#
# Coordinates from refined_ig_loci/summary.csv (NOT the *_IGH.bed files):
#   IGH  OZ060866.1 (chr 33)  1,820,007-1,903,832   83,825 bp  141 V genes
#   IGL  OZ060852.1 (chr 19)  9,878,920-9,965,545   86,625 bp   62 V genes
# Chromosome 33 is 1,979,950 bp, so IGH sits in its last 4% and straddles two
# tiles: 55 inversions in 1,760,325-1,844,150 and 489 in 1,844,150-1,927,975.
ge <- read_tsv(GOLDENEYE_WINDOWS, show_col_types = FALSE)
ge_report <- read_assembly_report(
  file.path(report_dir, "GCA_964059595.1_bBucCla1.1_assembly_report.txt"))

p_counts_ge <- manhattan_alt(ge, ge_report, "num_inversions",
                             "Inversion count per window",
                             highlight_chrom = "33")
p_counts_ge

p_frac_ge <- manhattan_alt(ge, ge_report, "covered_fraction",
                           "Inversion covered fraction",
                           highlight_chrom = "33")
p_frac_ge

igh_x_ge <- locus_x(ge, ge_report, "OZ060866.1", 1820007, 1903832)
igl_x_ge <- locus_x(ge, ge_report, "OZ060852.1", 9878920, 9965545)

p_counts_ge_marked <- p_counts_ge %>%
  mark_locus(igh_x_ge, "IGH") %>%
  mark_locus(igl_x_ge, "IGL")
p_counts_ge_marked

save_fig("manhattan_inversions_bBucCla1.svg",        p_counts_ge)
save_fig("manhattan_covered_fraction_bBucCla1.svg",  p_frac_ge)
save_fig("manhattan_inversions_bBucCla1_marked.svg", p_counts_ge_marked)

# Where IGH lands, at 83,825 bp windows: its window holds 489 inversions --
# rank 1 of 13,645 windows genome-wide against a median of 0, covered_fraction
# 0.539. The next highest anywhere else is 391. Grid-free, sliding the same
# window in L/4 steps: 1,464 inversions fall fully inside the locus, rank 3 of
# 54,163 (the two above it are windows straddling the locus edge, which pick up
# inversions with one arm just outside it).

# --- homopolymer richness ------------------------------------------------
# bBucCla1.pri.hp10kb.bed gives the homopolymer fraction of every 10 kb bin.
# Bins are keyed by RefSeq accession, the windows by GenBank, so the join runs
# through the assembly report. Each 83,825 bp window takes the mean of the
# ~8.4 bins whose midpoint falls inside it.
hp_raw <- read_tsv(GOLDENEYE_HP, show_col_types = FALSE)
names(hp_raw)[1] <- "refseq_accn"          # the file's header is "#chrom"

hp_win <- hp_raw %>%
  left_join(ge_report %>% select(genbank_accn, refseq_accn), by = "refseq_accn") %>%
  filter(!is.na(genbank_accn)) %>%
  mutate(mid = (start + end) %/% 2,
         window_start = (mid %/% GE_WINDOW) * GE_WINDOW) %>%
  group_by(chr = genbank_accn, window_start) %>%
  summarise(hp_mean = mean(hp), hp_max = max(hp),
            n_bins = n(), n_frac = mean(n_frac), .groups = "drop")

ge_hp <- ge %>% left_join(hp_win, by = c("chr", "window_start"))
stopifnot(sum(is.na(ge_hp$hp_mean)) == 0)   # all 13,645 windows carry a value

# --- plot 1: the same manhattan, coloured by homopolymer richness ---
p_counts_ge_hp <- manhattan_alt(ge_hp, ge_report, "num_inversions",
                                "Inversion count per window",
                                colour_by = "hp_mean")
p_counts_ge_hp_marked <- p_counts_ge_hp %>%
  mark_locus(igh_x_ge, "IGH") %>%
  mark_locus(igl_x_ge, "IGL")
p_counts_ge_hp_marked

# --- plot 2: inversion count against homopolymer richness, per window ---
# Counts are heavily zero-inflated (12,144 of 13,645 windows hold none), so the
# y-axis is log1p and the points are drawn faintly; the line is a loess through
# all of them. The IGH window is labelled rather than coloured.
igh_point <- ge_hp %>% filter(chr == "OZ060866.1", window_start == 1844150)

# A loess through these points is not trustworthy: the homopolymer axis is very
# unevenly populated (5-95% of windows fall in 0.283-0.309, the max is 0.461),
# so the curve chases a handful of windows at each end and draws a U-shape that
# the data do not support. Equal-count deciles instead -- 1,364-1,365 windows
# each -- with the mean inversion count and its standard error.
hp_deciles <- ge_hp %>%
  mutate(decile = dplyr::ntile(hp_mean, 10)) %>%
  group_by(decile) %>%
  summarise(hp = median(hp_mean),
            inv = mean(num_inversions),
            se  = sd(num_inversions) / sqrt(n()),
            n   = n(), .groups = "drop")

p_hp_scatter <- ggplot(ge_hp, aes(x = hp_mean, y = num_inversions)) +
  geom_point(size = 0.7, alpha = 0.15, colour = "grey30") +
  geom_errorbar(data = hp_deciles,
                aes(x = hp, y = inv, ymin = pmax(inv - 1.96 * se, 0),
                    ymax = inv + 1.96 * se),
                width = 0, colour = "black", linewidth = 0.5) +
  geom_line(data = hp_deciles, aes(x = hp, y = inv),
            colour = "black", linewidth = 0.6) +
  geom_point(data = hp_deciles, aes(x = hp, y = inv),
             colour = "black", size = 1.6) +
  geom_point(data = igh_point, size = 2, shape = 21,
             fill = "white", colour = "black", stroke = 0.8) +
  annotate("text", x = igh_point$hp_mean, y = igh_point$num_inversions,
           label = "IGH", hjust = -0.35, vjust = 0.4, size = 4) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 5, 20, 100, 500)) +
  labs(x = "Homopolymer fraction per window",
       y = "Inversion count per window") +
  theme_classic() +
  theme(
    panel.background = element_blank(),
    plot.background  = element_blank(),
    axis.text  = element_text(size = 10),
    axis.title = element_text(size = 14)
  )
p_hp_scatter

save_fig("manhattan_inversions_bBucCla1_hp.svg", p_counts_ge_hp_marked)
save_fig("hp_vs_inversions_bBucCla1.svg",        p_hp_scatter)

# There is no genome-wide relationship between the two: Spearman rho = 0.015
# (p = 0.08), Pearson r = 0.034 (p = 7e-05, significant only because n = 13,645);
# mean homopolymer fraction is flat across inversion-count bins (0.292-0.310).
# The IGH window is mildly homopolymer-rich -- 0.308, the 94th percentile -- but
# that is a weak signal next to its being rank 1 of 13,645 on inversion count,
# so homopolymer richness does not explain the peak. Note the windows are not
# independent (neighbouring windows share sequence context), so the p-values are
# anticonservative; the effect size is the thing to read here, and it is ~0.
#
# The signal is at the chromosome level instead. Mean homopolymer fraction per
# chromosome, for chromosomes with >= 10 windows:
#   33: 0.372   30: 0.336   34: 0.328   31: 0.322   28: 0.305   ... median 0.293
# The five richest are all microchromosomes, and chromosome 33 -- the one
# carrying IGH -- is the richest in the genome. So homopolymer richness tracks
# microchromosome status rather than inversion density, and IGH being on a
# homopolymer-rich chromosome follows from which chromosome it is on.

# Where IGH lands on this background, at 357,659 bp windows:
#   its window holds 2,796 inversions -- rank 1 of 3,647 windows genome-wide,
#   covered_fraction 0.877 (99.8th percentile). Grid-free check, sliding the
#   same window in L/4 steps across the genome: 5,317 inversions fall fully
#   inside the locus, again rank 1 of 14,153 windows against a median of 1.
#   The IGL locus contains none at all.
# On a matched-window background IGH is therefore the genome maximum, not a
# typical window. Whatever the legend claims has to match that.

# === ZEBRA FINCH (bTaeGut7.mat, the data loaded at the top of the script) ===
# zf_report <- read_assembly_report(
#   file.path(report_dir, "GCA_048771995.1_bTaeGut7.mat_assembly_report.txt"))
# manhattan_alt(inversions, zf_report, "num_inversions",
#               "Inversion count per window")

