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
GOLDENEYE_BED    <- file.path(
  INPUT_DIR, "Waterfowl/Common_Goldeneye/bBucCla1_pri/self_align_contigs",
  "all_inversions.bed")
GE_WINDOW        <- 83825   # the IGH locus length, the goldeneye window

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
#   force it to the dark band, so it is never the grey one. Default NULL leaves
#   the normal alternation alone.
# colour_by: a column of `df` to colour points by on a continuous scale instead
#   of the alternating bands (used for the homopolymer panel).
manhattan_alt <- function(df, report, yvar, ylab, min_label_frac = 0.019,
                          highlight_chrom = NULL, colour_by = NULL,
                          point_size = 0.9) {
  lay <- add_chrom_coords(df, report)
  d   <- lay$data
  ticks <- build_x_ticks(lay$chrom_layout, min_label_frac)

  # "Unplaced" is a wide label sitting over a very narrow block. Tick labels
  # are centred on the tick, so pad it on the left: the visible text is pushed
  # into the right margin instead of colliding with the last chromosome.
  ticks <- ticks %>%
    mutate(label = ifelse(label == "Unplaced",
                          paste0(strrep(" ", 2 * nchar(label)), label), label))

  # Alternating black and grey. A highlighted chromosome is forced to black
  # wherever its band would otherwise have come out grey, so it never lands in
  # the lighter of the two; the other chromosomes keep the normal alternation.
  band_pal <- c("0" = "black", "1" = "grey65", "hl" = "black")
  if (!is.null(highlight_chrom)) {
    d <- d %>% mutate(band = ifelse(chrom == highlight_chrom, "hl",
                                    as.character(band)))
  }

  p <- if (is.null(colour_by)) {
    ggplot(d, aes(x = global_center, y = .data[[yvar]],
                  color = factor(band))) +
      geom_point(size = point_size) +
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
      geom_point(size = point_size) +
      scale_color_viridis_c(option = "mako", direction = -1,
                            begin = 0.1, end = 0.95,
                            limits = unname(lims), oob = scales::squish,
                            name = "Homopolymer\nfraction",
                            # raster = FALSE or cairo writes the bar as an
                            # embedded bitmap through <image>/<mask>, which is
                            # the one genuinely non-vector thing in these SVGs
                            # and shows as a checkerboard in some viewers
                            guide = guide_colourbar(raster = FALSE))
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

# Write a locus name beside its own point instead of ruling a line across the
# panel. Picks the window overlapping the locus with the highest value, so the
# label lands on the peak rather than on the locus midpoint.
label_locus_point <- function(p, df, report, contig, start, end, yvar, label,
                              hjust = -0.35, vjust = 0.35) {
  lay <- add_chrom_coords(df, report)
  pt <- lay$data %>%
    filter(chr == contig, window_end > start, window_start < end) %>%
    slice_max(.data[[yvar]], n = 1, with_ties = FALSE)
  p + annotate("text", x = pt$global_center, y = pt[[yvar]],
               label = label, hjust = hjust, vjust = vjust, size = 4)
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
# result is not a songbird peculiarity.
#
# Windows are 83,825 bp, the IGH locus length, so the locus is judged against
# windows of its own size (see the note at the top of the script). Build with:
#   sliding_window2.py --bed .../all_inversions.bed -w 83825 --out .../window_summary_deduplicated.tsv
# goldeneye_panels() takes the window size as an argument, so another size can
# be added with a second call and a filename suffix. A flat 10 kb was tried and
# dropped: the locus then spans nine windows, and since only inversions with
# both ends inside a window count, every inversion with arms more than 10 kb
# apart disappears -- IGH fell from rank 1 to rank 6 purely from that.
#
# Coordinates from refined_ig_loci/summary.csv (NOT the *_IGH.bed files, which
# are indexed within the extracted locus sequence, starting at its 10 kb flank):
#   IGH  OZ060866.1 (chr 33)  1,820,007-1,903,832   83,825 bp  141 V genes
#   IGL  OZ060852.1 (chr 19)  9,878,920-9,965,545   86,625 bp   62 V genes
# Chromosome 33 is 1,979,950 bp, so IGH sits in its last 4%.
GE_IGH_CTG <- "OZ060866.1"; GE_IGH_START <- 1820007; GE_IGH_END <- 1903832
GE_IGL_CTG <- "OZ060852.1"; GE_IGL_START <- 9878920; GE_IGL_END <- 9965545

ge_report <- read_assembly_report(
  file.path(report_dir, "GCA_964059595.1_bBucCla1.1_assembly_report.txt"))

# --- homopolymer richness -------------------------------------------------
# bBucCla1.pri.hp10kb.bed gives the homopolymer fraction of every 10 kb bin.
# Bins are keyed by RefSeq accession, the windows by GenBank, so the join runs
# through the assembly report; all 538 sequences map 1:1.
hp_raw <- read_tsv(GOLDENEYE_HP, show_col_types = FALSE)
names(hp_raw)[1] <- "refseq_accn"          # the file's header is "#chrom"
hp_bins <- hp_raw %>%
  left_join(ge_report %>% select(genbank_accn, refseq_accn), by = "refseq_accn") %>%
  filter(!is.na(genbank_accn)) %>%
  transmute(chr = genbank_accn, mid = (start + end) %/% 2, hp, n_frac)

# --- chromosome classes ---------------------------------------------------
# The usual avian split: 1-10 macrochromosomes, 11-39 microchromosomes, the sex
# chromosome apart (Z is macro-sized but is not autosomal, so lumping it with
# the macros would confound size with sex). MT and unplaced scaffolds are
# dropped -- unplaced sequence has no chromosome to be classified by.
# Goldeneye sizes bear the split out: chr 10 is 33.1 Mb, chr 11 is 27.1 Mb,
# and by chr 20 they are under 14 Mb.
chrom_class <- function(chrom) {
  n <- suppressWarnings(as.numeric(chrom))
  case_when(
    chrom %in% c("Z", "W")  ~ "Sex (Z)",
    !is.na(n) & n <= 10     ~ "Macro (1-10)",
    !is.na(n) & n >= 11     ~ "Micro (11-39)",
    TRUE                    ~ NA_character_
  )
}
CLASS_LEVELS <- c("Macro (1-10)", "Micro (11-39)", "Sex (Z)")

# --- everything, at one window size ---------------------------------------
goldeneye_panels <- function(win_file, win_size, suffix) {
  ge <- read_tsv(win_file, show_col_types = FALSE)

  # each window takes the mean of the 10 kb bins whose midpoint falls in it;
  # at win_size == 10000 that is exactly one bin, so no averaging happens
  hp_win <- hp_bins %>%
    mutate(window_start = (mid %/% win_size) * win_size) %>%
    group_by(chr, window_start) %>%
    summarise(hp_mean = mean(hp), hp_max = max(hp),
              n_bins = n(), n_frac = mean(n_frac), .groups = "drop")

  ge_hp <- ge %>% left_join(hp_win, by = c("chr", "window_start"))
  n_missing <- sum(is.na(ge_hp$hp_mean))
  message(sprintf("[goldeneye w=%d] %d windows, %d without homopolymer data",
                  win_size, nrow(ge_hp), n_missing))

  # chromosome labels for the class plots. The column is deliberately NOT
  # called `chrom`: add_chrom_coords() creates a column of that name from the
  # report, and a duplicate turns it into chrom.x/chrom.y and breaks the layout.
  ge_hp <- ge_hp %>%
    left_join(ge_report %>% select(chr = genbank_accn, chrom_lbl = chrom),
              by = "chr") %>%
    mutate(class = factor(chrom_class(chrom_lbl), levels = CLASS_LEVELS))

  igh_x <- locus_x(ge_hp, ge_report, GE_IGH_CTG, GE_IGH_START, GE_IGH_END)
  igl_x <- locus_x(ge_hp, ge_report, GE_IGL_CTG, GE_IGL_START, GE_IGL_END)

  p_counts <- manhattan_alt(ge_hp, ge_report, "num_inversions",
                            "Inversion count per window",
                            highlight_chrom = "33")
  p_frac   <- manhattan_alt(ge_hp, ge_report, "covered_fraction",
                            "Inversion covered fraction",
                            highlight_chrom = "33")
  p_marked <- p_counts %>% mark_locus(igh_x, "IGH") %>% mark_locus(igl_x, "IGL")

  # No vertical rules here -- the colour already carries information, and a
  # black line across it competes. IGH is named beside its own point; IGL is
  # left unlabelled, since its window sits in the dense band of zero-inversion
  # windows along the axis where a label only adds clutter.
  p_hp <- manhattan_alt(ge_hp, ge_report, "num_inversions",
                        "Inversion count per window",
                        colour_by = "hp_mean", point_size = 1.4) %>%
    label_locus_point(ge_hp, ge_report, GE_IGH_CTG, GE_IGH_START, GE_IGH_END,
                      "num_inversions", "IGH")

  # every window overlapping the IGH locus; the richest one carries the label
  igh_win <- ge_hp %>%
    filter(chr == GE_IGH_CTG, window_end > GE_IGH_START, window_start < GE_IGH_END)
  igh_top <- igh_win %>% slice_max(num_inversions, n = 1)

  # Just the windows. A loess was tried and dropped (it chased the sparse ends
  # of the homopolymer axis into a U-shape the data do not support), and so was
  # a decile summary drawn over the top. The points carry the result on their
  # own: there is no trend to draw.
  p_scatter <- ggplot(ge_hp %>% filter(!is.na(hp_mean)),
                      aes(x = hp_mean, y = num_inversions)) +
    geom_point(size = 0.7, alpha = 0.15, colour = "grey30") +
    # only the peak window is circled, the same one the manhattan panel labels;
    # the locus spans two windows here and the other is left as an ordinary
    # point rather than a second unlabelled ring
    geom_point(data = igh_top, size = 2, shape = 21,
               fill = "white", colour = "black", stroke = 0.8) +
    annotate("text", x = igh_top$hp_mean, y = igh_top$num_inversions,
             label = "IGH", hjust = -0.35, vjust = 0.4, size = 4) +
    scale_y_continuous(trans = "log1p", breaks = c(0, 1, 5, 20, 100, 500)) +
    labs(x = "Homopolymer fraction per window",
         y = "Inversion count per window") +
    theme_classic() +
    theme(panel.background = element_blank(),
          plot.background  = element_blank(),
          axis.text  = element_text(size = 10),
          axis.title = element_text(size = 14))

  # Micro vs macro was tried as a boxplot and dropped: it shows nothing, because
  # the split is the wrong cut. Homopolymer richness rises with how SMALL a
  # chromosome is, and chromosomes 11-27 are "micro" but still 27-7 Mb, so they
  # sit with the macros. One point per chromosome against its length shows it.
  #
  # These means come straight from the 10 kb bins, NOT from the windows. The
  # window summary only exists where there are inversions, so window-based
  # means cover a biased subset: chromosome 36 would be built from 8 windows
  # against 103 bins' worth of sequence (and come out 0.019 too low), and
  # chromosomes 37, 38 and 39 -- the three smallest, so the most informative
  # for a size trend -- would vanish entirely for having no inversions at all.
  # Taking the bins directly also makes this panel independent of window size.
  per_chrom <- hp_bins %>%
    left_join(ge_report %>% select(chr = genbank_accn, chrom, seq_length),
              by = "chr") %>%
    mutate(class = factor(chrom_class(chrom), levels = CLASS_LEVELS)) %>%
    filter(!is.na(class)) %>%
    group_by(chrom_lbl = chrom, class) %>%
    summarise(len = max(seq_length), hp = mean(hp), n = n(), .groups = "drop")

  # Inversions per Mb of whole chromosome, counted from the BED. Two things to
  # be careful about:
  #
  # 1. The BED is NOT deduplicated -- LASTZ reports each inversion twice, once
  #    per arm -- and the duplication is not uniform: the raw/dedup ratio runs
  #    from 1 to 2 across chromosomes (1.505 overall, 179,942 rows for 119,593
  #    inversions). sliding_window2.py dedups before windowing, so raw counts
  #    here would not be on the same footing as anything else in the pipeline.
  #    The key matches that script's: the pair of (start, end) intervals,
  #    ordered, so arm A-B and arm B-A collapse to one.
  # 2. A mean per window is deliberately NOT used: the window summary spans
  #    only 0 to the last inversion on a sequence, so a chromosome whose
  #    inversions are clustered gets few windows and an inflated mean (it
  #    reports rho = +0.764 against homopolymer fraction, against +0.508 here).
  inv_bed <- read_tsv(GOLDENEYE_BED, show_col_types = FALSE) %>%
    mutate(first_is_left = start1 <= start2,
           s_a = pmin(start1, start2), s_b = pmax(start1, start2),
           e_a = ifelse(first_is_left, end1, end2),
           e_b = ifelse(first_is_left, end2, end1)) %>%
    distinct(chr = name1, s_a, e_a, s_b, e_b) %>%
    count(chr, name = "n_inv")
  per_chrom <- per_chrom %>%
    left_join(ge_report %>% select(chrom_lbl = chrom, chr = genbank_accn),
              by = "chrom_lbl") %>%
    left_join(inv_bed, by = "chr") %>%
    mutate(n_inv = coalesce(n_inv, 0L), inv_per_Mb = n_inv / (len / 1e6))

  # Shared between the two per-chromosome panels: same shapes, same labelling
  # rule (everything under 10 Mb), repelled but with the leader lines off.
  chrom_labels <- function() {
    ggrepel::geom_text_repel(
      data = ~ filter(.x, len < 1e7), aes(label = chrom_lbl),
      size = 3.2, min.segment.length = Inf, segment.color = NA,
      box.padding = 0.25, point.padding = 0.2, max.overlaps = Inf, seed = 1)
  }
  chrom_theme <- function() {
    list(scale_shape_manual(values = c(16, 21, 17), name = NULL),
         theme_classic(),
         theme(legend.position = "top",
               panel.background = element_blank(),
               plot.background  = element_blank(),
               axis.text  = element_text(size = 10),
               axis.title = element_text(size = 14)))
  }

  p_chrom_size <- ggplot(per_chrom, aes(x = len / 1e6, y = hp)) +
    geom_point(aes(shape = class), size = 2.2, colour = "black", fill = "white") +
    # The short chromosomes are where the trend lives and there is room for
    # them, so every chromosome under 10 Mb is named.
    chrom_labels() +
    scale_x_continuous(trans = "log10") +
    labs(x = "Chromosome length (Mb, log scale)",
         y = "Mean homopolymer fraction") +
    chrom_theme()

  # Homopolymer-rich chromosomes do carry more inversions per Mb across the
  # genome (rho = +0.508, p = 0.001, n = 40; +0.573 with chromosome length
  # partialled out), but see the note at the end of this section: it does not
  # survive inside either size class, so this panel documents a pattern that
  # the analysis goes on to explain away rather than a result to lean on.
  # log1p on y because densities run from 0 (chromosome 39) to 1,594 per Mb.
  p_chrom_inv <- ggplot(per_chrom, aes(x = hp, y = inv_per_Mb)) +
    geom_point(aes(shape = class), size = 2.2, colour = "black", fill = "white") +
    chrom_labels() +
    scale_y_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
    labs(x = "Mean homopolymer fraction",
         y = "Inversions per Mb of chromosome") +
    chrom_theme()

  sfx <- function(stem) sprintf("%s%s.svg", stem, suffix)
  save_fig(sfx("manhattan_inversions_bBucCla1"),        p_counts)
  save_fig(sfx("manhattan_covered_fraction_bBucCla1"),  p_frac)
  save_fig(sfx("manhattan_inversions_bBucCla1_marked"), p_marked)
  save_fig(sfx("manhattan_inversions_bBucCla1_hp"),     p_hp)
  save_fig(sfx("hp_vs_inversions_bBucCla1"),            p_scatter)
  save_fig(sfx("chrom_size_hp_bBucCla1"),               p_chrom_size)
  save_fig(sfx("chrom_hp_inversions_bBucCla1"),         p_chrom_inv)

  invisible(list(data = ge_hp, igh = igh_win,
                 counts = p_counts, frac = p_frac, marked = p_marked,
                 hp = p_hp, scatter = p_scatter,
                 chrom_size = p_chrom_size, chrom_inv = p_chrom_inv,
                 per_chrom = per_chrom))
}

ge_locus <- goldeneye_panels(GOLDENEYE_WINDOWS, GE_WINDOW, "")

# kept under the old names so the rest of the session can poke at them
ge     <- ge_locus$data
ge_hp  <- ge_locus$data

# At 83,825 bp windows the IGH window holds 489 inversions -- rank 1 of 13,645
# windows genome-wide against a median of 0, covered_fraction 0.539; the next
# highest anywhere else is 391. Grid-free, sliding the same window in L/4 steps:
# 1,464 inversions fall fully inside the locus, rank 3 of 54,163 (the two above
# it straddle the locus edge and pick up inversions with one arm outside it).
#
# Homopolymer richness does NOT explain that peak. At window level there is no
# relationship: Spearman rho = 0.015 (p = 0.08), Pearson r = 0.034 (p = 7e-05,
# significant only because n = 13,645), and mean homopolymer fraction is flat
# across inversion-count bins (0.292-0.310). The IGH window is mildly rich --
# 0.308, the 94th percentile -- which is weak next to rank 1 of 13,645 on
# inversions. Windows are not independent (neighbours share sequence context),
# so the p-values are anticonservative; read the effect size, and it is ~0.
#
# The signal is at chromosome level, and it is about chromosome SIZE rather
# than the micro/macro label. Taking the homopolymer bins directly (so every
# chromosome is covered, including 37-39, which carry no inversions at all),
# mean homopolymer fraction against chromosome length gives Spearman
# rho = -0.633 over 40 chromosomes. The richest are the smallest:
#   39 (0.118 Mb) 0.390   38 (0.217 Mb) 0.383   37 (0.251 Mb) 0.380
#   33 (1.98 Mb)  0.372   36 (1.03 Mb)  0.342   30 (4.19 Mb)  0.336
# against a genome median near 0.296, with every macrochromosome and Z flat at
# 0.293-0.297. Chromosome 33, which carries IGH, is the richest chromosome
# above 1 Mb and fourth overall.
#
# So homopolymer richness tracks how small a chromosome is, and IGH sitting on
# a homopolymer-rich chromosome follows from which chromosome it is on.
#
# Are homopolymers and inversions correlated at all? The answer flips sign with
# the scale, so a single pooled number misleads (Simpson's paradox). Measuring
# inversion density as inversions per Mb of WHOLE chromosome:
#   between chromosomes                     rho = +0.474  p = 0.002   n = 40
#     chromosome length partialled out      rho = +0.552  p = 3e-04
#     micros only                           rho = +0.444  p = 0.017   n = 29
#     micros, length partialled out         rho = +0.268  p = 0.16    <- gone
#     micros under 10 Mb only               rho = +0.154  p = 0.55    <- gone
#     macros + Z only                       rho = +0.836  p = 0.003   n = 11
#   within chromosomes                      flat to negative: 8 of 30 reach
#                                           p < 0.05 (1.5 expected) and the
#                                           significant ones are mostly
#                                           negative (32 = -0.485, 30 = -0.363)
#   pooled over all windows                 rho = +0.015  p = 0.08  n = 13,645
# The between-chromosome result does NOT survive within either class, so treat
# it as an aggregation artefact rather than an association. Microchromosomes
# are the only group where homopolymer fraction really varies (range 0.098,
# against 0.0035 for all macros plus Z), and within them it is close to a pure
# proxy for chromosome length (rho = -0.886, p = 6e-07); partial length out and
# it falls to +0.268 (p = 0.16), or narrow the length range to micros under
# 10 Mb and it is +0.154 (p = 0.55). The macro +0.836 turns on hp differences
# of ~0.001 and on both variables tracking length together there (+0.682 and
# +0.791, n = 11) -- the opposite sign to the genome-wide hp/length trend.
# Do NOT use a per-window chromosome mean, which
# gives +0.764: the window summary spans only 0 to the last inversion on a
# sequence, so clustered inversions yield few windows and an inflated mean.
# Conditioning on the outcome is also unstable and should not be reported:
# windows with >= 1 inversion give -0.170, windows with >= 5 give +0.209.
#
# What this does NOT license is the claim that homopolymers drive the IGH peak.
# That is a within-chromosome question, and within chromosomes the relationship
# is absent or negative -- on chromosome 33 itself rho = -0.128 (p = 0.55), and
# the peak window is the 94th percentile for homopolymer fraction while being
# rank 1 of 13,645 for inversions.
#
# Put directly: is IGH still an outlier against homopolymer-MATCHED windows?
# Yes. Nothing beats its 489 inversions in any matched set --
#   hp +/- 0.002 (n =   425)  0 windows above IGH  p = 0.0023
#   hp +/- 0.005 (n = 1,313)  0                    p = 0.00076
#   hp +/- 0.010 (n = 4,086)  0                    p = 0.00024
#   nearest 200 by hp         0                    p = 0.005
#   hp +/- 0.005, chr 33 removed (n = 1,311)  0    p = 0.00076
#   chromosome 33 alone (n = 24)              0    p = 0.04
# In the +/- 0.005 band the median window holds 0 inversions and the 95th
# percentile holds 1; the runner-up has 206. These are exact permutation
# p-values, floored by the size of each matched set (1/426 at n = 425), so the
# smaller sets are at their resolution limit rather than weaker.
