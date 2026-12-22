suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
})

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# p_combined_simple -- "Genes with RSS" vs total genes, per locus, with the phylolm
# fit -- is the left panel of the manuscript figure and is built by
# rss_correlation.R. Sourced here so this script produces the figure on its own.
# Set RSS_SOURCE_CORRELATION <- FALSE to skip it when that script has already been
# run in the session (it takes a few minutes).
if (!exists("RSS_SOURCE_CORRELATION")) RSS_SOURCE_CORRELATION <- TRUE
if (RSS_SOURCE_CORRELATION && !exists("p_combined_simple")) {
  message("[rss] sourcing rss_correlation.R for p_combined_simple ...")
  source(file.path("/home/kav67/Bird_IG", "plots", "manuscript", "rss_correlation.R"))
}

# ── INPUTS ────────────────────────────────────────────────────────────────────
# input_dir is kept as a local alias -- it is used throughout the script and in
# file.path() calls that expect the trailing slash form.
input_dir      <- paste0(INPUT_DIR, "/")
# Same gene list as rss_correlation.R, which supplies the left panel of the shared
# figure. The "igl_hN_nM" suffix records the IGL RSS calling thresholds, and IGL
# RSS detection differs 2.3-fold between this file and gene_list.csv -- the two
# panels of one figure must not come from different thresholds.
# DEMIRRORED (set in _dataset.R) selects the de-mirrored twin of the same list,
# built from it by repeat_alignment/scan_strand_mirroring.py. Every V strand in
# this script -- the D-gene orientation test, the majority-strand test, and the
# +/- split panels -- reads off that column, so this switch matters more here
# than anywhere else in the figure set.
gene_list_path <- file.path(input_dir,
  if (DEMIRRORED) "strand_mirroring_h3n7_genes.csv"
  else            "gene_list-igl_h3_n7.csv")
if (!file.exists(gene_list_path)) stop("gene list not found: ", gene_list_path)
message(sprintf("[rss_pos] gene list: %s", basename(gene_list_path)))

# Minimum fraction that must agree on one side to call orientation.
# Applied to both IGH (D-gene location) and IGL (majority strand).
# Haplotypes below this threshold are excluded as ambiguous.
ORIENTATION_THRESHOLD <- 0.70

LOCUS_COLORS <- c(IGH = "#87b4dc", IGL = "#638E6E")
GROUP_COLORS <- list(
  IGH = c("Multiple productive RSS" = "lightgrey", "Single productive RSS" = "#87b4dc"),
  IGL = c("Multiple productive RSS" = "lightgrey", "Single productive RSS" = "#638E6E")
)
RSS_SINGLE_IGH <- GROUP_COLORS$IGH[["Single productive RSS"]]
RSS_SINGLE_IGL <- GROUP_COLORS$IGL[["Single productive RSS"]]
# The histograms are drawn at this alpha with the same colour at full strength
# as the outline. The key reads the same constant, so a swatch is the colour a
# bar actually comes out as rather than the colour it started from.
RSS_ALPHA <- 0.5

# One key for two panels that colour the same category differently.
#
# "Single productive RSS" is blue in the IGH panel and green in the IGL panel,
# while "Multiple productive RSS" is grey in both. A key with a blue square and
# a green square would read as two categories; a key with only one of them
# would be wrong for the other panel. So the single-RSS swatch is ONE square
# cut corner to corner -- green above the diagonal, blue below -- and the grey
# swatch stays a plain square, because the split means "this is both panels",
# not "this is two groups".
#
# The glyph decides from the fill it is handed rather than from the level name,
# which is all a key draw function is given.
draw_key_rss <- function(data, params, size) {
  # washed-out fill, full-strength outline -- exactly what the bars are
  # the outline is what carries the colour at a key this small, so it is drawn
  # heavier than the bars' own -- a hairline of lightgrey on white is nothing
  swatch <- function(col) grid::gpar(
    fill = grDevices::adjustcolor(col, alpha.f = RSS_ALPHA), col = col, lwd = 2.2)
  fill <- as.character(data$fill)[1]
  if (is.na(fill) || tolower(fill) %in% c("lightgrey", "lightgray", "grey", "gray"))
    return(grid::rectGrob(gp = swatch(fill)))
  grid::grobTree(
    grid::polygonGrob(c(0, 0, 1), c(0, 1, 1), gp = swatch(RSS_SINGLE_IGL)),
    grid::polygonGrob(c(0, 1, 1), c(0, 0, 1), gp = swatch(RSS_SINGLE_IGH)))
}

# ── Load V gene data (same source as rss_correlation.R) ───────────────────────
df <- read.csv(gene_list_path, stringsAsFactors = FALSE, check.names = FALSE) %>%
  separate(Source, into = c("Order", "Species", "Haplotype"),
           sep = "/", remove = FALSE) %>%
  mutate(
    has_rss    = !is.na(Heptamer) & trimws(Heptamer) != "",
    productive = tolower(trimws(as.character(Productive))) %in% c("true", "1", "yes","TRUE")
  )

vgp_table <- read.delim(VGP_TABLE,
                         stringsAsFactors = FALSE, check.names = FALSE)
df <- df %>%
  left_join(vgp_table %>% select(Species, LatinName) %>% distinct(),
            by = "Species")

# ── Determine D-gene orientation per IGH haplotype ────────────────────────────
# Two methods are computed and kept for comparison:
#
#  d_orientation_meta — uses the pre-computed "Location Relative to V-Cluster"
#    column from IGHD.csv (values: "upstream", "downstream", "v_cluster").
#
#  d_orientation_pos  — analogous to IGL: directly compares D gene Pos values
#    against the median V gene Pos for the same haplotype (from gene_list.csv).
#    D genes mostly at higher Pos → downstream; mostly at lower Pos → upstream.
#
# d_orientation (used for oriented_pos) is set to d_orientation_pos.
# ORIENTATION_THRESHOLD controls how strict "mostly on one side" is for both.

# Method 1: pre-computed metadata field
get_d_orientation_meta <- function(order, species, haplotype) {
  path <- file.path(input_dir, order, species, haplotype, "IGHD.csv")
  if (!file.exists(path)) return(NA_character_)

  d <- tryCatch(
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(d)) return(NA_character_)
  if (!"Location Relative to V-Cluster" %in% names(d)) return(NA_character_)

  locs <- na.omit(trimws(d[["Location Relative to V-Cluster"]]))
  locs <- locs[locs %in% c("upstream", "downstream")]  # exclude v_cluster
  if (length(locs) == 0) return(NA_character_)

  n_down <- sum(locs == "downstream")
  n_up   <- sum(locs == "upstream")
  frac   <- max(n_down, n_up) / length(locs)

  if (frac < ORIENTATION_THRESHOLD) return(NA_character_)
  if (n_down >= n_up) "downstream" else "upstream"
}

# Method 2: position-based (analogous to IGL majority-strand approach)
get_d_orientation_pos <- function(order, species, haplotype, v_median_pos) {
  path <- file.path(input_dir, order, species, haplotype, "IGHD.csv")
  if (!file.exists(path)) return(NA_character_)

  d <- tryCatch(
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(d) || !"Pos" %in% names(d)) return(NA_character_)

  d_pos <- na.omit(d[["Pos"]])
  if (length(d_pos) == 0) return(NA_character_)

  n_down <- sum(d_pos > v_median_pos)   # D genes at higher Pos than V cluster
  n_up   <- sum(d_pos < v_median_pos)   # D genes at lower  Pos than V cluster
  total  <- n_down + n_up
  if (total == 0) return(NA_character_)

  frac <- max(n_down, n_up) / total
  if (frac < ORIENTATION_THRESHOLD) return(NA_character_)
  if (n_down >= n_up) "downstream" else "upstream"
}

# Precompute median V gene position per IGH haplotype
igh_v_medians <- df %>%
  filter(Locus == "IGH") %>%
  group_by(Order, Species, Haplotype) %>%
  summarise(v_median_pos = median(Pos, na.rm = TRUE), .groups = "drop")

igh_haplotypes <- df %>%
  filter(Locus == "IGH") %>%
  distinct(Order, Species, Haplotype) %>%
  left_join(igh_v_medians, by = c("Order", "Species", "Haplotype"))

orientation_df <- igh_haplotypes %>%
  rowwise() %>%
  mutate(
    d_orientation_meta = get_d_orientation_meta(Order, Species, Haplotype),
    d_orientation_pos  = get_d_orientation_pos(Order, Species, Haplotype, v_median_pos),
    d_orientation      = d_orientation_pos   # primary method used for oriented_pos
  ) %>%
  ungroup()

# ── Agreement between the two methods ─────────────────────────────────────────
both_called <- orientation_df %>%
  filter(!is.na(d_orientation_meta), !is.na(d_orientation_pos))
n_agree    <- sum(both_called$d_orientation_meta == both_called$d_orientation_pos)
n_disagree <- sum(both_called$d_orientation_meta != both_called$d_orientation_pos)
message(sprintf(
  "Orientation methods agree: %d / %d haplotypes  (%d disagree)",
  n_agree, nrow(both_called), n_disagree
))
if (n_disagree > 0) {
  message("Disagreeing haplotypes:")
  both_called %>%
    filter(d_orientation_meta != d_orientation_pos) %>%
    select(Order, Species, Haplotype, d_orientation_meta, d_orientation_pos) %>%
    as.data.frame() %>%
    print()
}

n_down     <- sum(orientation_df$d_orientation == "downstream", na.rm = TRUE)
n_up       <- sum(orientation_df$d_orientation == "upstream",   na.rm = TRUE)
n_excluded <- sum(is.na(orientation_df$d_orientation))
message(sprintf(
  "D orientation (pos): %d downstream (keep), %d upstream (flip), %d excluded (mixed/missing)",
  n_down, n_up, n_excluded
))

orientation_df <- orientation_df %>% filter(!is.na(d_orientation))

# Also collect the majority D-gene strand per haplotype (needed for the
# same-strand vs opposite-strand plot below).
# D genes can sit on both strands, so we apply the same threshold.
get_d_majority_strand <- function(order, species, haplotype) {
  path <- file.path(input_dir, order, species, haplotype, "IGHD.csv")
  if (!file.exists(path)) return(NA_character_)
  d <- tryCatch(read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
                error = function(e) NULL)
  if (is.null(d) || !"Strand" %in% names(d)) return(NA_character_)
  strands <- na.omit(d[["Strand"]])
  if (length(strands) == 0) return(NA_character_)
  n_plus  <- sum(strands == "+")
  n_minus <- sum(strands == "-")
  frac    <- max(n_plus, n_minus) / length(strands)
  if (frac < ORIENTATION_THRESHOLD) return(NA_character_)
  if (n_plus >= n_minus) "+" else "-"
}

orientation_df <- orientation_df %>%
  rowwise() %>%
  mutate(d_maj_strand = get_d_majority_strand(Order, Species, Haplotype)) %>%
  ungroup()

# ── Oriented IGH positions ─────────────────────────────────────────────────────
df_igh <- df %>%
  filter(Locus == "IGH") %>%
  inner_join(orientation_df, by = c("Order", "Species", "Haplotype")) %>%
  group_by(LatinName, Haplotype) %>%
  mutate(
    rel_pos      = (rank(Pos, ties.method = "first") - 1) / (n() - 1),
    oriented_pos = if_else(d_orientation == "upstream", 1 - rel_pos, rel_pos),
    n_prod_rss   = sum(has_rss & productive),
    # Infer reference strand from D-gene orientation:
    # downstream D genes (higher Pos) → + strand locus; upstream → - strand
    ref_strand   = if_else(d_orientation == "downstream", "+", "-"),
    direction    = if_else(Strand == ref_strand,
                           "same direction", "opposite direction")
  ) %>%
  ungroup()

# ── Determine strand-based orientation per IGL haplotype ─────────────────────
# V genes point their 3' end toward the J-C region.
# Majority + strand → locus runs left-to-right → J genes at higher Pos → keep
# Majority - strand → locus runs right-to-left → J genes at lower Pos → flip
# Haplotypes below ORIENTATION_THRESHOLD are excluded as ambiguous.

igl_orientation_df <- df %>%
  filter(Locus == "IGL") %>%
  group_by(Order, Species, Haplotype) %>%
  summarise(
    n_total  = n(),
    n_plus   = sum(Strand == "+"),
    n_minus  = sum(Strand == "-"),
    frac_maj = max(n_plus, n_minus) / n_total,
    maj_strand = if_else(n_plus >= n_minus, "+", "-"),
    .groups = "drop"
  ) %>%
  mutate(igl_orientation = if_else(
    frac_maj >= ORIENTATION_THRESHOLD,
    if_else(maj_strand == "+", "plus", "minus"),
    NA_character_
  ))

n_igl_plus     <- sum(igl_orientation_df$igl_orientation == "plus",  na.rm = TRUE)
n_igl_minus    <- sum(igl_orientation_df$igl_orientation == "minus", na.rm = TRUE)
n_igl_excluded <- sum(is.na(igl_orientation_df$igl_orientation))
message(sprintf(
  "IGL strand orientation: %d plus-strand (keep), %d minus-strand (flip), %d excluded (ambiguous)",
  n_igl_plus, n_igl_minus, n_igl_excluded
))

igl_orientation_df <- igl_orientation_df %>% filter(!is.na(igl_orientation))

# ── Oriented IGL positions ────────────────────────────────────────────────────
df_igl <- df %>%
  filter(Locus == "IGL") %>%
  inner_join(igl_orientation_df %>% select(Order, Species, Haplotype, igl_orientation),
             by = c("Order", "Species", "Haplotype")) %>%
  group_by(LatinName, Haplotype) %>%
  mutate(
    rel_pos      = (rank(Pos, ties.method = "first") - 1) / (n() - 1),
    oriented_pos = if_else(igl_orientation == "minus", 1 - rel_pos, rel_pos),
    n_prod_rss   = sum(has_rss & productive),
    # Reference strand is the majority strand used to orient the locus
    ref_strand   = if_else(igl_orientation == "plus", "+", "-"),
    direction    = if_else(Strand == ref_strand,
                           "same direction", "opposite direction")
  ) %>%
  ungroup()

# ── Plot helper ───────────────────────────────────────────────────────────────
make_oriented_plot <- function(data, locus, x_label = TRUE, stat = "density",
                               y_limits = NULL, key_glyph = "polygon") {
  pos_data <- data %>%
    filter(has_rss, productive) %>%
    mutate(group = if_else(n_prod_rss > 1,
                           "Multiple productive RSS",
                           "Single productive RSS"))

  x_lab <- if (x_label) {
    "Oriented relative position  (0% = away from J genes, 100% = toward J genes)"
  } else ""

  y_lab <- if (stat == "count") "Count" else "Density"

  n_multi  <- pos_data %>%
    distinct(LatinName, Haplotype, n_prod_rss) %>%
    filter(n_prod_rss > 1) %>%
    nrow()
  n_single <- pos_data %>%
    distinct(LatinName, Haplotype, n_prod_rss) %>%
    filter(n_prod_rss == 1) %>%
    nrow()

  hist_layer <- if (stat == "count") {
    geom_histogram(aes(y = after_stat(count)),
                   binwidth = 0.05, alpha = RSS_ALPHA, position = "identity",
                   key_glyph = key_glyph)
  } else {
    geom_histogram(aes(y = after_stat(density)),
                   binwidth = 0.05, alpha = RSS_ALPHA, position = "identity",
                   key_glyph = key_glyph)
  }

  ggplot(pos_data, aes(x = oriented_pos, fill = group, color = group)) +
    hist_layer +
    scale_x_continuous(
      breaks = seq(0, 1, 0.2),
      labels = function(x) paste0(round(x * 100), "%")
    ) +
    # The haplotype counts are annotated at y = Inf, so the panel needs a band
    # of its own at the top for them -- at 0.05 they were printed over the
    # bars. The bars keep their heights; only the axis runs further.
    scale_y_continuous(expand = expansion(mult = c(0, 0.24)), limits = y_limits) +
    scale_fill_manual(values  = GROUP_COLORS[[locus]], name = NULL) +
    scale_color_manual(values = GROUP_COLORS[[locus]], name = NULL) +
    annotate(
      "text",
      x = 0, y = Inf,
      label = sprintf("Single RSS: %d haplotypes\nMultiple RSS: %d haplotypes",
                      n_single, n_multi),
      hjust = 0, vjust = 1.4,
      size  = 3.2, color = "grey30"
    ) +
    labs(
      title = locus,
      x     = x_lab,
      y     = y_lab
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold"),
      axis.title      = element_text(size = 14),
      axis.text       = element_text(size = 10),
      legend.position = "none"
    )
}

p_igh_oriented <- make_oriented_plot(df_igh, "IGH", x_label = FALSE,
                                    key_glyph = draw_key_rss)
p_igl_oriented <- make_oriented_plot(df_igl, "IGL", x_label = TRUE)

# p_combined_simple is built by plots/manuscript/rss_correlation.R, not here. These two
# composite panels are convenience views, not the manuscript figure itself, so
# they are drawn only when that script has already been sourced in this session.
if (exists("p_combined_simple")) {
  print(p_combined_simple + (p_igh_oriented / p_igl_oriented))
} else message("[rss] skipping combined panel: source plots/manuscript/rss_correlation.R first")
# ── Strand-split versions: + strand up, - strand down ────────────────────────
# Density for genes on the + strand is plotted above the axis;
# density for genes on the - strand is plotted below.
# Y-axis labels are absolute values (no minus sign).

make_oriented_plot_strand <- function(data, locus, x_label = TRUE, stat = "density", y_limits = NULL) {
  pos_data <- data %>%
    filter(has_rss, productive) %>%
    mutate(group = if_else(n_prod_rss > 1,
                           "Multiple productive RSS",
                           "Single productive RSS"))

  x_lab <- if (x_label) {
    "Oriented relative position  (0% = away from J genes, 100% = toward J genes)"
  } else ""

  y_lab <- if (stat == "count") "Count" else "Density"

  n_multi  <- pos_data %>%
    distinct(LatinName, Haplotype, n_prod_rss) %>%
    filter(n_prod_rss > 1) %>%
    nrow()
  n_single <- pos_data %>%
    distinct(LatinName, Haplotype, n_prod_rss) %>%
    filter(n_prod_rss == 1) %>%
    nrow()

  # Precompute binned values manually so each group is normalised by its own
  # total — matching how geom_histogram(after_stat(density)) works per fill
  # group in the plain plot.  Both direction halves share the same denominator,
  # so the split bars add up to the same height as the unsplit histogram.
  bin_w   <- 0.05
  breaks  <- seq(0, 1, by = bin_w)
  mids    <- breaks[-length(breaks)] + bin_w / 2

  group_totals <- pos_data %>%
    count(group, name = "group_total")

  dir_bins <- pos_data %>%
    mutate(bin_mid = mids[findInterval(oriented_pos, breaks, rightmost.closed = TRUE)]) %>%
    count(group, direction, bin_mid) %>%
    left_join(group_totals, by = "group") %>%
    mutate(
      density_val = n / (group_total * bin_w),
      y_val = if_else(direction == "same direction", density_val, -density_val),
      y_count = if_else(direction == "same direction", n, -n)
    )

  plot_y <- if (stat == "count") "y_count" else "y_val"

  ggplot(dir_bins, aes(x = bin_mid, y = .data[[plot_y]],
                       fill = group, color = group)) +
    geom_col(position = "identity", alpha = 0.5, width = bin_w) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "grey60") +
    #annotate("text", x = 1, y =  Inf, label = "same direction",
    #         hjust = 1, vjust = 1.5, size = 3.2, color = "grey40") +
    #annotate("text", x = 1, y = -Inf, label = "opposite direction",
    #         hjust = 1, vjust = -0.5, size = 3.2, color = "grey40") +
    annotate(
      "text",
      x = 0, y = Inf,
      label = sprintf("Single RSS: %d haplotypes\nMultiple RSS: %d haplotypes",
                      n_single, n_multi),
      hjust = 0, vjust = 1.4, size = 3.2, color = "grey30"
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      labels = function(x) paste0(round(x * 100), "%")
    ) +
    scale_y_continuous(
      labels = function(y) abs(y),
      expand = expansion(mult = c(0.05, 0.05)),
      limits = y_limits
    ) +
    scale_fill_manual(values  = GROUP_COLORS[[locus]], name = NULL) +
    scale_color_manual(values = GROUP_COLORS[[locus]], name = NULL) +
    labs(
      title = locus,
      x     = x_lab,
      y     = y_lab
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold"),
      axis.title      = element_text(size = 14),
      axis.text       = element_text(size = 10),
      legend.position = "none"
    )
}

p_igh_oriented_strand <- make_oriented_plot_strand(df_igh, "IGH", x_label = FALSE)
p_igl_oriented_strand <- make_oriented_plot_strand(df_igl, "IGL", x_label = TRUE)

print(p_igh_oriented_strand / p_igl_oriented_strand)

# ── Count versions ────────────────────────────────────────────────────────────
p_igh_oriented_count        <- make_oriented_plot(df_igh, "IGH", x_label = FALSE, stat = "count")
p_igl_oriented_count        <- make_oriented_plot(df_igl, "IGL", x_label = TRUE,  stat = "count")
p_igh_oriented_strand_count <- make_oriented_plot_strand(df_igh, "IGH", x_label = FALSE, stat = "count")
p_igl_oriented_strand_count <- make_oriented_plot_strand(df_igl, "IGL", x_label = TRUE,  stat = "count")

print(p_igh_oriented_count / p_igl_oriented_count)
print(p_igh_oriented_strand_count / p_igl_oriented_strand_count)


# Density, shared scale
ylim_dens   <- c(0,14)
p_igh_oriented_shared <- make_oriented_plot(df_igh, "IGH", x_label = FALSE, y_limits = ylim_dens)
p_igl_oriented_shared <- make_oriented_plot(df_igl, "IGL", x_label = TRUE,  y_limits = ylim_dens)
print(p_igh_oriented_shared / p_igl_oriented_shared)
if (exists("p_combined_simple")) {
  print(p_combined_simple + (p_igh_oriented_shared / p_igl_oriented_shared))
} else message("[rss] skipping combined shared panel: source plots/manuscript/rss_correlation.R first")

# Strand-split density, shared symmetric scale
ylim_strand_dens  <- c(-20,20)
p_igh_oriented_strand_shared <- make_oriented_plot_strand(df_igh, "IGH", x_label = FALSE, y_limits = ylim_strand_dens)
p_igl_oriented_strand_shared <- make_oriented_plot_strand(df_igl, "IGL", x_label = TRUE,  y_limits = ylim_strand_dens)
print(p_igh_oriented_strand_shared / p_igl_oriented_strand_shared)


# ── Sanity check: how many haplotypes were flipped vs kept ────────────────────
# ── IGH: single productive RSS — same vs opposite strand as majority D genes ──
# For haplotypes with exactly one productive RSS gene, check whether that gene's
# strand matches the majority D-gene strand. Same strand = functional orientation
# (pointing toward the D-J-C region); opposite strand = inverted relative to D.

strand_comparison_df <- df_igh %>%
  # Only haplotypes where majority D-gene strand is clear
  dplyr::filter(!is.na(d_maj_strand)) %>%
  # Only haplotypes with exactly one productive RSS gene
  filter(n_prod_rss == 1) %>%
  # Only the RSS-bearing genes themselves
  filter(has_rss) %>%
  mutate(
    strand_match = if_else(
      Strand == d_maj_strand,
      "Same strand as D genes",
      "Opposite strand to D genes"
    )
  )

n_same <- sum(strand_comparison_df$strand_match == "Same strand as D genes")
n_opp  <- sum(strand_comparison_df$strand_match == "Opposite strand to D genes")
message(sprintf(
  "Single productive RSS strand: %d same as D, %d opposite to D", n_same, n_opp
))

strand_colors <- c(
  "Same strand as D genes"     = "#87b4dc",
  "Opposite strand to D genes" = "#c0392b"
)

p_igh_strand <- ggplot(strand_comparison_df,
                       aes(x = oriented_pos,
                           fill = strand_match, color = strand_match)) +
  geom_histogram(aes(y = after_stat(density)),
                 binwidth = 0.05, alpha = 0.5, position = "identity") +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values  = strand_colors, name = NULL) +
  scale_color_manual(values = strand_colors, name = NULL) +
  labs(
    title = sprintf(
      "IGH single productive RSS: strand relative to D genes  (same = %d, opposite = %d)",
      n_same, n_opp
    ),
    x = "Oriented relative position  (0% = away from J genes, 100% = toward J genes)",
    y = "Density"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 10),
    axis.title      = element_text(size = 12),
    axis.text       = element_text(size = 10),
    legend.position = "top"
  )

print(p_igh_strand)

# ── manuscript figure ─────────────────────────────────────────────────────────
# Exactly the composite from the original script:
#     p_combined_simple + (p_igh_oriented / p_igl_oriented)
# Left: genes with RSS vs total genes per locus, with the phylolm fit.
# Right: oriented relative position of RSS-bearing V genes, IGH above IGL --
#        "oriented" meaning 100% points toward the J genes, which is why this axis
#        differs from the plain relative position used elsewhere.
#
# Two panels, not three. The stacked IGH and IGL densities are one statement --
# the same quantity in the two loci -- so they carry a single tag B, which
# means wrapping them: patchwork tags every plot inside a plain nested
# patchwork (A, B, C), while wrap_elements() makes the pair one element and so
# one tag.
#
# Each key sits over the panel it belongs to. A is coloured by LOCUS and B by
# how many productive RSS a haplotype has; one legend off to the side would
# invite reading either meaning into the other panel.
# A key that floats in the plot's TOP MARGIN rather than taking a row of its
# own above the panel.
#
# This matters for more than the legend. A "top" legend is a real row, and
# patchwork aligns panel regions across the figure: panel A's legend row pushed
# A's panel down, so patchwork padded the IGH cell to match -- and that padding
# landed between the "IGH" title and its plot, leaving it floating a legend's
# height above its own panel while "IGL" sat right on top of its. Positioned
# inside at y > 1 a legend reserves nothing (checked: the gtable heights are
# identical to legend.position = "none"), so both titles keep their usual place
# and the only padding patchwork has to insert is above panel A, which has no
# title for it to push away from anything.
key_in_margin <- function(y = 1.08, x = 0.5)
  theme(legend.position        = "inside",
        legend.position.inside = c(x, y),
        legend.direction       = "horizontal",
        legend.title           = element_blank(),
        legend.text            = element_text(size = 13),
        legend.key.size        = unit(18, "pt"),
        legend.background      = element_blank(),
        legend.margin          = margin(0, 0, 0, 0),
        plot.margin            = margin(t = 30, r = 6, b = 6, l = 6))

if (exists("p_combined_simple")) {
  panel_a <- p_combined_simple + key_in_margin(y = 1.06) +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    labs(tag = "A")

  # The tags are set BY HAND rather than with plot_annotation(tag_levels = "A"),
  # which numbers every plot in the figure and so gives the two densities B and
  # C. wrap_elements() makes the pair one element and so one tag, but it also
  # opts them OUT of patchwork's alignment, which is what left the stack short
  # of panel A at both ends. Nested plainly, patchwork aligns the panel regions
  # across the nesting: IGH's panel starts level with A's and IGL's ends level
  # with it, which is the layout the figure had before any of this.
  #
  # Only IGH's guide is drawn. The two panels use the same level names with
  # different fills, so leaving IGL's in place would give two legends patchwork
  # has no reason to merge.
  #
  # The cost of nesting plainly is that B's tag and key live on the IGH plot
  # and come out of ITS cell, so the upper panel needs a taller share to end up
  # the same size as the lower one. That is what `heights` is for; it is a
  # fudge factor and wants re-checking if either the tag or the key changes
  # size.
  panel_b <- (p_igh_oriented + key_in_margin(y = 1.11, x = 0.58) +
                labs(tag = "B")) /
    (p_igl_oriented + guides(fill = "none", color = "none")) +
    plot_layout(heights = c(1.01, 1))

  figure_rss_oriented <- (panel_a + panel_b) &
    theme(plot.tag = element_text(size = 20, family = "Roboto", face = "plain"))
  figure_rss_oriented
  # Taller than the 472 px standard canvas, by about what the two new rows
  # take: a tag row and a legend row sit above the panels in both columns, and
  # on a fixed canvas they come straight out of the panels' own height. The
  # extra keeps every panel the size it was before the tags and keys went on.
  save_fig("IGH_IGL_RSS_pos_oriented.svg", figure_rss_oriented, height = 540)
} else {
  message("[rss] cannot build the manuscript figure: p_combined_simple missing ",
          "(source plots/manuscript/rss_correlation.R first)")
}


# ── no other figures are saved from this script ───────────────────────────────
# The only RSS panel in the manuscript is the three-panel figure built by
# rss_correlation.R (RSS_genes_and_position.svg). Everything here -- the oriented
# positional distributions, their count and strand-split variants, and the
# single-productive-RSS strand comparison against the D genes -- is kept because
# it is the analysis behind that figure and is still useful to look at
# interactively, but running the pipeline should not litter figures/ with panels
# nobody uses.
#
# To export one, source this file in RStudio and use save_fig() by hand, e.g.
#   save_fig("RSS_oriented_strand.svg",
#            p_igh_oriented_strand / p_igl_oriented_strand, width = 8, height = 8)
