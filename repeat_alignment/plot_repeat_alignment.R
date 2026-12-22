# Nucleotide-resolution figures for the arms of an inverted repeat.
#
# The dot plots show an inverted repeat as a line, which says nothing about how
# similar the two arms really are or how many V genes sit inside them. These
# panels show the bases.
#
# Three panels per repeat, drawn and saved independently:
#
#   map      the repeat in its locus: arm A, the spacer and arm B as blocks,
#            with every V gene drawn as an arrow and labelled A1..An / B1..Bn,
#            so the V elements per arm can simply be counted
#   arms     arm A against the reverse complement of arm B, every base, wrapped
#            at the same width as the CLUSTAL output. Mismatches and gaps are
#            marked, and the V genes are banded above and below
#   vpairs   each V gene in arm A against its best-matching V gene in arm B,
#            the pairs adjacent. This one stays a single page however long the
#            arms are, so it is the panel to use for a long repeat
#
# Tables come from repeat_alignment/extract_repeat_alignment.py; run that first
# for every repeat listed in SAMPLES below.
#
# A long repeat makes a tall figure: one block of 60 columns is about 0.4 in, so
# the 139 blocks of the tawny owl arms are ~55 in. Set BLOCKS_PER_PAGE to split
# the arms panel into numbered pages of a printable height.
#
# Sourced interactively in RStudio; figures land straight in the December
# manuscript's extended figures, figures/manuscript_december/extended_figures/.

library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

# ---- edit these ----
INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"

# One row per repeat to draw: the haplotype it came from, the --label the
# extract script was given, and a title for the panels.
SAMPLES <- data.table(
  order     = c("Songbirds",    "Owls",         "Songbirds",
                "Songbirds"),
  species   = c("House_Finch",  "Tawny_Owl",    "BlackCapped_Chickadee",
                "House_Finch"),
  haplotype = c("bHaeMex1.pri", "bStrAlu1_pri", "bPoeAtr1_alt",
                "bHaeMex1.pri"),
  locus     = c("IGH",          "IGH",          "IGH",  "IGH"),
  label     = c("hf",           "owl",          "chickhp", "hfhp"),
  title     = c("House finch IGH", "Tawny owl IGH",
                "Chickadee IGH", "House finch IGH")
)

# "zoom" is the three-panel figure; "hairpin" adds the fold-back test as a
# fourth panel and is only drawn for a repeat that has a hairpin.tsv -- i.e.
# one whose two arms are the halves of a diagonal inversion.
DRAW            <- c("zoom", "hairpin", "map", "arms", "vpairs")

# The zoom figure comes in two shapes. "stacked" is the manuscript layout: the
# dot plot fills the left half at its natural square aspect, and the arm
# schematic and the printed bases stack in the right half beside it. "side" puts
# all three in one row and is for reading on screen.
#
# In "stacked" the printed window runs across the whole right-hand column on a
# single row. That is the point of the figure being wide: a reader compares two
# sequences by running an eye along them, and a window broken into rows makes
# them do it several times over. Keep --zoom-width to what fits on one row --
# about 80 nt at this width -- rather than wrapping a longer one.
ZOOM_LAYOUT     <- "stacked"   # "stacked" or "side"
ZOOM_WIDTH_IN   <- 14.72       # a wide figure: C reads best as one unbroken row
ZOOM_HEIGHT_IN  <- 7.4         # whatever the square dot plot needs beside it
ZOOM_PNG_PX     <- 1472        # exact pixel width of the PNG; the SVG is vector
ZOOM_WRAP       <- 0      # nt per row in the printed window; 0 = all on one row
ZOOM_SIZE       <- 3.4    # letter size there; bigger than the full alignment
# Row spacing in the printed window, as a multiple of one nucleotide's width.
# Without it the three rows are spread over whatever height the panel happens
# to get and stop reading as an alignment.
ZOOM_RATIO      <- 2.4
# Titles and schematic labels are set for a 7 in figure; this scales them up
# for the wide one, so they are not lost on a 14 in page.
FIG_SCALE       <- 1.35
# Which of hairpin.py's windows the fold-back panel shows; palindromes.tsv
# carries 10, 15, 20 and 50, and the result is the same at all four.
HAIRPIN_WINDOW  <- 15
HAIRPIN_H_IN    <- 6.8    # four panels: A is narrower but still square
# The fold-back figure puts four panels on a shorter page than the zoom does,
# so its text is set a notch larger again. This multiplies FIG_SCALE and
# ZOOM_SIZE for that figure only -- the zoom figure, which is the manuscript
# one, is left exactly as it was.
HAIRPIN_TEXT    <- 1.3
# Panel B used to carry a row of locus coordinates along each arm and a key
# saying what the +/- in the gene boxes meant. Both are off: the arm labels
# already give each arm's range and direction, and the legend explains the
# signs. TRUE puts them back.
SHOW_ARM_TICKS  <- FALSE
SHOW_STRAND_KEY <- FALSE
# ... and the printed window is trimmed to this many alignment columns there,
# because the letters only have room to grow if there are fewer of them. 0
# keeps the whole window. The slice is taken from the middle, and the panel
# title and identity are recomputed over what is actually drawn.
HAIRPIN_ZOOM_BP <- 125
# Panel D's letters are set a further notch above the rest of the figure. They
# are the one thing in it meant to be read base by base, and the panel has the
# full page width, so the trim above buys the size here.
HAIRPIN_ZOOM_TEXT <- 1.22
# How the four panels are arranged; see plot_hairpin_figure() for what each
# one does. "row3" is the three-across layout.
HAIRPIN_LAYOUT  <- "row3"
DOT_LABEL_V     <- TRUE   # label the V genes on the dot plot axes
# Everything the subtitles used to say belongs in the figure legend, not on the
# panels -- see the legend draft in reviewer_response.md. TRUE puts them back on
# for reading on screen.
PANEL_SUBTITLES <- FALSE
BLOCKS_PER_PAGE <- 40     # 0 = one tall page; otherwise split the arms panel
BASE_SIZE       <- 2.1    # nucleotide letter size; 2.1 is readable at 1:1
SHOW_RULER      <- TRUE   # position of the first column of each block
MARK            <- "mismatch"  # "mismatch" shades differences, "identity"
                               # shades matches, "none" draws letters only
# --------------------

WRAP_IN   <- 60   # columns per block the figure is sized for; must match --wrap
NAME_COLS <- 26   # left margin for sequence names, in column widths

# characters per subtitle line, per panel, for each layout
SUB_WRAP <- if (identical(ZOOM_LAYOUT, "stacked"))
  c(dot = 62, vgene = 52, zoom = 118, hairpin = 40) else
  c(dot = 74, vgene = 86, zoom = 86, hairpin = 46)

# These go straight into the December manuscript's figure tree rather than a
# working folder of their own -- the same routing
# tree_analyses/plot_population_v_tree.R uses.
#
# Two destinations, because the panel types are not all the same kind of
# figure. `map`, `zoom`, `arms` and `vpairs` are working and supplementary
# views and belong in extended_figures/; the fold-back figure is a main
# manuscript figure and goes in the manuscript folder itself.
FIG_DIR <- file.path(REPO_DIR, "figures", "manuscript_december", "extended_figures")
HAIRPIN_FIG_DIR <- file.path(REPO_DIR, "figures", "manuscript_december")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(HAIRPIN_FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# The dot plot uses the same scale as the PatchWorkPlot figures in the
# manuscript -- viridis reversed over 75-100%, so 75% is yellow and 100% is
# purple -- so that a reader moving between the two reads colour the same way.
# The floor must match --dot-minpi, which defaults to the same 75.
DOT_LIMITS <- c(75, 100)
DOT_PAL    <- function(x) viridisLite::viridis(1, begin = 1 - x, end = 1 - x,
                                               option = "D")

# Blue and green are the manuscript's IGH / IGL colours, so the arms must not
# use them or a reader will take arm A for IGH. Pink and orange are clear of
# that, clear of each other, and clear of the viridis ramp the identity scale
# and the ribbons use.
ARM_A      <- "#C8669B"   # arm A, pink
ARM_B      <- "#E08A2E"   # arm B, orange
ARM_A_DARK <- "#9E3D77"   # the same two, dark enough to read as text
ARM_B_DARK <- "#A85F10"
MISMATCH  <- "#c44536"
GAP_COL   <- "#4F4F4F"   # gaps: dark, so they read against either arm
MATCH_COL <- "#dfe8f0"
MARK_COL  <- "#D55E00"   # the orange the mindir tree marks clades with
# The colour of a given percent identity, on the scale the dot plot and the
# ribbons use. One function, so nothing else has to restate the 75-100 mapping.
id_col <- function(pct) DOT_PAL((pct - DOT_LIMITS[1]) / diff(DOT_LIMITS))

# A ribbon in panel B is that colour drawn at RIBBON_ALPHA over white, which is
# what makes it pastel rather than the full-strength colour of a dot plot hit.
RIBBON_ALPHA <- 0.42

# Panel C's three fills.
#
# These are CATEGORY colours, not values -- and they used to come from the
# two ends of panel B's ribbon scale, which invited exactly the reading they
# are not: a reader who has just taken percentages off that ramp in A and B
# sees the same purple and yellow in C and looks for a value in them. The y
# axis is where the value is. So the three are a cool monochrome instead:
# nowhere on the viridis ramp, nowhere near either arm colour, and no hue that
# could be mistaken for a percentage, while still sitting with the greys and
# the pastels the rest of the figure is drawn in.
HAIRPIN_COLS <- c("#A7BCCF",             # random window: light slate
                  "#6E8CA6",             # the center: the same blue, deeper
                  "#E2E2E2")             # whole inversion: light grey
GENE_PLUS <- "grey25"
GENE_MINUS <- "grey60"

# A panel subtitle, wrapped for its slot -- or nothing, when the text belongs in
# the figure legend instead.

# Text size is FIG_SCALE everywhere, except inside a figure that asks for more.
# The panels are shared between the zoom and the fold-back figures, so the
# multiplier cannot be an argument threaded through all of them without
# touching every call; .TEXT_MULT is what they read instead, and
# with_text_scale() raises it for the duration of one figure's build.
.TEXT_MULT <- 1

.scale      <- function() FIG_SCALE * .TEXT_MULT
.zoom_size  <- function() ZOOM_SIZE * .TEXT_MULT

with_text_scale <- function(mult, expr) {
  old <- .TEXT_MULT
  .TEXT_MULT <<- mult
  on.exit(.TEXT_MULT <<- old, add = TRUE)
  force(expr)
}

# Titles are off for the same reason the subtitles are: the figure legend is
# where a reader looks for what a panel is, and four titles across a 14.72 in
# page cost height the panels need. TRUE puts them back for working on screen.
PANEL_TITLES <- FALSE
panel_title <- function(txt) if (PANEL_TITLES) txt else NULL

panel_sub <- function(txt, slot) {
  if (!PANEL_SUBTITLES) return(NULL)
  paste(strwrap(txt, width = SUB_WRAP[[slot]]), collapse = "\n")
}

mono <- function(size = BASE_SIZE) {
  theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 9 * .scale(), hjust = 0,
                                    colour = "grey10"),
          plot.subtitle = element_text(size = 7.5 * .scale(),
                                       colour = "grey30"),
          plot.margin = margin(6, 10, 6, 10),
          # explicit white, or the SVG is transparent and the letters vanish
          # against a dark viewer background
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          legend.position = "none")
}

# The extract script writes beside the data, not into the repo, so the tables
# are found under INPUT_DIR/{Order}/{Species}/{Haplotype}/repeat_alignment/.
sample_prefix <- function(i) {
  file.path(INPUT_DIR, SAMPLES$order[i], SAMPLES$species[i],
            SAMPLES$haplotype[i], "repeat_alignment",
            sprintf("%s_%s_%s", SAMPLES$haplotype[i], SAMPLES$locus[i],
                    SAMPLES$label[i]))
}

read_tbl <- function(prefix, what) {
  path <- paste0(prefix, "_", what, ".tsv")
  if (!file.exists(path)) return(NULL)
  fread(path, na.strings = c("", "NA"))
}

# ---------------------------------------------------------------- panel: map --

plot_map <- function(prefix, title) {
  s  <- read_tbl(prefix, "summary")
  g  <- read_tbl(prefix, "arm_genes")
  if (is.null(s) || is.null(g)) return(NULL)

  arms <- data.table(
    arm   = c("A", "B"),
    start = c(s$arm_a_start, s$arm_b_start),
    end   = c(s$arm_a_end,   s$arm_b_end),
    fill  = c(ARM_A, ARM_B)
  )
  # V genes sit on the arm they belong to; strand drawn as an arrow.
  # rel_* are locus offsets; the arm blocks are in LASTZ (1-based) coordinates,
  # which differ by one base -- immaterial at this scale, so plot on rel_*.
  #
  # 40% of V calls in gene_list.csv overlap an opposite-strand call, so drawing
  # them all on one line hides half of them and makes the count impossible to
  # check by eye. Pack them into lanes instead, as IGV packs reads: each gene
  # goes in the first lane whose last gene has already ended.
  g <- as.data.table(g)[order(arm, rel_start)]
  g[, lane := {
    last_end <- numeric(0)
    vapply(seq_len(.N), function(i) {
      free <- which(last_end < rel_start[i])
      k <- if (length(free)) free[1] else length(last_end) + 1
      last_end[k] <<- rel_end[i]
      k
    }, numeric(1))
  }, by = arm]
  n_lane <- max(g$lane)
  LANE_H <- 0.17
  # arm A above the midline, arm B below, lanes stacking away from it
  g[, y := ifelse(arm == "A", 1 + (lane - 1) * LANE_H,
                  0 - (lane - 1) * LANE_H)]
  half <- 0.18 + (n_lane - 1) * LANE_H

  spacer <- data.table(start = s$arm_a_end, end = s$arm_b_start)

  ggplot() +
    geom_segment(data = spacer,
                 aes(x = start, xend = end, y = 0.5, yend = 0.5),
                 colour = "grey70", linewidth = 0.5, linetype = "22") +
    geom_rect(data = arms,
              aes(xmin = start, xmax = end,
                  ymin = ifelse(arm == "A", 1 - 0.18, 0 - half),
                  ymax = ifelse(arm == "A", 1 + half, 0 + 0.18),
                  fill = arm), alpha = 0.35) +
    geom_segment(data = g,
                 aes(x = ifelse(strand == "+", rel_start, rel_end),
                     xend = ifelse(strand == "+", rel_end, rel_start),
                     y = y, yend = y, colour = strand),
                 arrow = arrow(length = unit(0.055, "in"), type = "closed"),
                 linewidth = 1.4) +
    ggrepel::geom_text_repel(
      data = g, aes(x = (rel_start + rel_end) / 2, y = y, label = gene_id),
      size = 2.1, colour = "grey20", segment.colour = "grey75",
      segment.size = 0.25, min.segment.length = 0,
      direction = "y", box.padding = 0.12, max.overlaps = Inf,
      nudge_y = ifelse(g$arm == "A", 0.42, -0.42)) +
    geom_text(data = arms,
              aes(x = (start + end) / 2,
                  y = ifelse(arm == "A", 1 + half + 0.62, 0 - half - 0.62),
                  label = sprintf("arm %s  %s-%s  (%s bp)", arm,
                                  format(start, big.mark = ","),
                                  format(end, big.mark = ","),
                                  format(end - start + 1, big.mark = ","))),
              size = 2.5, colour = "grey20") +
    geom_text(data = spacer,
              aes(x = (start + end) / 2, y = 0.62,
                  label = sprintf("spacer %s bp",
                                  format(end - start - 1, big.mark = ","))),
              size = 2.4, colour = "grey45") +
    scale_fill_manual(values = c(A = ARM_A, B = ARM_B)) +
    scale_colour_manual(values = c("+" = GENE_PLUS, "-" = GENE_MINUS)) +
    coord_cartesian(ylim = c(0 - half - 0.85, 1 + half + 0.85)) +
    labs(title = sprintf("%s — inverted repeat, %s V genes in arm A, %s in arm B",
                         title, s$n_genes_a, s$n_genes_b),
         subtitle = sprintf(
           "%s %s; LASTZ identity %.1f%%. Arrows are V gene calls, pointing in the direction of the call; arm B is drawn in locus orientation.",
           s$haplotype, s$contig, s$lastz_identity)) +
    mono()
}

# ------------------------------------------------- shared alignment renderer --

#' Draw a wrapped nucleotide alignment.
#'
#' `cols` is one row per sequence per column: sequence, column, base, and
#' `row` giving the order sequences stack within a block.
#' `groups` is an optional named vector, sequence -> group. Agreement is scored
#' inside a group, never across them: with several V pairs on one page, each
#' pair has to be compared with its own partner, not with the whole page.
#' `bands` is optional: sequence, column_start, column_end, label, for the gene
#' extents drawn beside the rows.
render_alignment <- function(cols, wrap, seq_order, bands = NULL,
                             title = NULL, subtitle = NULL,
                             block_from = 1, block_to = NULL, groups = NULL) {
  cols <- as.data.table(cols)
  cols[, row := match(sequence, seq_order)]
  cols[, grp := if (is.null(groups)) 1L else as.integer(groups[sequence])]
  cols[, block := ((column - 1) %/% wrap) + 1]
  cols[, x := ((column - 1) %% wrap) + 1]
  if (is.null(block_to)) block_to <- max(cols$block)
  cols <- cols[block >= block_from & block <= block_to]
  if (!nrow(cols)) return(NULL)

  n_seq <- length(seq_order)
  gap_rows <- 1.6                       # blank rows between blocks
  cols[, y := -((block - block_from) * (n_seq + gap_rows) + row)]

  # per-column agreement within each group, for the shading
  rows_in <- cols[, .(row_lo = min(row), row_hi = max(row)), by = grp]
  agree <- cols[, .(all_same = uniqueN(base) == 1 && base[1] != "-",
                    any_gap = any(base == "-")),
                by = .(grp, block, x, column)]
  agree <- merge(agree, rows_in, by = "grp")
  agree[, y_top := -((block - block_from) * (n_seq + gap_rows) + row_lo - 0.5)]
  agree[, y_bot := -((block - block_from) * (n_seq + gap_rows) + row_hi + 0.5)]
  agree[, fill := ifelse(any_gap, GAP_COL,
                         ifelse(all_same, MATCH_COL, MISMATCH))]

  shade <- switch(MARK,
    mismatch = agree[all_same == FALSE],
    identity = agree[all_same == TRUE | any_gap == TRUE],
    none     = agree[0])

  p <- ggplot()
  if (nrow(shade)) {
    p <- p + geom_rect(data = shade,
                       aes(xmin = x - 0.5, xmax = x + 0.5,
                           ymin = y_bot, ymax = y_top, fill = fill),
                       alpha = 0.35) +
      scale_fill_identity()
  }
  p <- p +
    geom_text(data = cols, aes(x = x, y = y, label = base),
              family = "mono", size = BASE_SIZE, colour = "grey10") +
    # sequence names, once per block
    geom_text(data = cols[, .SD[1], by = .(block, row)],
              aes(x = -1.5, y = y, label = sequence),
              hjust = 1, size = 2.2, colour = "grey30", family = "mono")

  if (SHOW_RULER) {
    ruler <- cols[, .(column = min(column)), by = block]
    ruler[, y := -((block - block_from) * (n_seq + gap_rows) + 0.2)]
    p <- p + geom_text(data = ruler,
                       aes(x = 0.5, y = y, label = format(column, big.mark = ",")),
                       hjust = 1, size = 2, colour = "grey55", family = "mono")
  }

  if (!is.null(bands) && nrow(bands)) {
    bands <- as.data.table(bands)
    # clip each gene to the blocks it crosses
    seg <- bands[, {
      b0 <- ((column_start - 1) %/% wrap) + 1
      b1 <- ((column_end   - 1) %/% wrap) + 1
      blk <- seq.int(b0, b1)
      .(block = blk,
        from = pmax(column_start, (blk - 1) * wrap + 1),
        to   = pmin(column_end,    blk * wrap))
    }, by = .(sequence, label, row_hint = row)]
    seg <- seg[block >= block_from & block <= block_to]
    if (nrow(seg)) {
      seg[, x0 := ((from - 1) %% wrap) + 1]
      seg[, x1 := ((to - 1) %% wrap) + 1]
      seg[, y := -((block - block_from) * (n_seq + gap_rows) + row_hint) +
            ifelse(row_hint == 1, 0.55, -0.55)]
      p <- p +
        geom_segment(data = seg, aes(x = x0 - 0.5, xend = x1 + 0.5,
                                     y = y, yend = y),
                     colour = "grey35", linewidth = 0.9) +
        geom_text(data = seg[, .SD[which.max(x1 - x0)], by = .(sequence, label)],
                  aes(x = (x0 + x1) / 2, y = y, label = label,
                      vjust = ifelse(row_hint == 1, -0.5, 1.4)),
                  size = 1.9, colour = "grey20")
    }
  }

  if (!is.null(subtitle))
    subtitle <- paste(strwrap(subtitle, width = 118), collapse = "\n")
  # fixed room on the left for the sequence names and the ruler, in column
  # widths, so a long name is not clipped; save_alignment() adds the same
  # allowance to the figure width.
  p + scale_x_continuous(expand = expansion(add = c(NAME_COLS, 1))) +
    scale_y_continuous(expand = expansion(add = c(1, 1.2))) +
    labs(title = title, subtitle = subtitle) + mono()
}

# --------------------------------------------------------------- panel: arms --

plot_arms <- function(prefix, title) {
  s <- read_tbl(prefix, "summary")
  c0 <- read_tbl(prefix, "arm_columns")
  g <- read_tbl(prefix, "arm_genes")
  if (is.null(s) || is.null(c0)) return(NULL)
  c0 <- as.data.table(c0)

  name_a <- sprintf("armA_%d_%d", s$arm_a_start, s$arm_a_end)
  name_b <- sprintf("armB_%d_%d_rc", s$arm_b_end, s$arm_b_start)
  long <- rbindlist(list(
    c0[, .(sequence = name_a, column, base = base_a)],
    c0[, .(sequence = name_b, column, base = base_b)]
  ))

  bands <- NULL
  if (!is.null(g) && nrow(g)) {
    g <- as.data.table(g)[!is.na(column_start) & !is.na(column_end)]
    bands <- g[, .(sequence = ifelse(arm == "A", name_a, name_b),
                   row = ifelse(arm == "A", 1, 2),
                   label = gene_id, column_start, column_end)]
  }

  sub <- sprintf(
    "%s %s, arm A %s-%s vs reverse complement of arm B %s-%s. %s columns, %.1f%% identical, %s gap columns. LASTZ identity %.1f%%.",
    s$haplotype, s$contig,
    format(s$arm_a_start, big.mark = ","), format(s$arm_a_end, big.mark = ","),
    format(s$arm_b_start, big.mark = ","), format(s$arm_b_end, big.mark = ","),
    format(s$aln_columns, big.mark = ","), s$aln_percent_identity,
    format(s$aln_gap_columns, big.mark = ","), s$lastz_identity)

  n_block <- s$aln_blocks
  per <- if (BLOCKS_PER_PAGE > 0) BLOCKS_PER_PAGE else n_block
  pages <- list()
  for (p0 in seq(1, n_block, by = per)) {
    p1 <- min(p0 + per - 1, n_block)
    ttl <- if (n_block > per)
      sprintf("%s — inverted repeat arms, blocks %d-%d of %d",
              title, p0, p1, n_block)
    else sprintf("%s — inverted repeat arms", title)
    pages[[length(pages) + 1]] <- list(
      plot = render_alignment(long, s$wrap, c(name_a, name_b), bands,
                              ttl, sub, block_from = p0, block_to = p1),
      blocks = p1 - p0 + 1, n_seq = 2,
      tag = if (n_block > per) sprintf("_p%d", length(pages) + 1) else "")
  }
  pages
}

# ------------------------------------------------------------- panel: vpairs --

plot_vpairs <- function(prefix, title) {
  s <- read_tbl(prefix, "summary")
  pc <- read_tbl(prefix, "v_pair_columns")
  pr <- read_tbl(prefix, "v_pairs")
  if (is.null(s) || is.null(pc) || !nrow(pc)) return(NULL)
  pc <- as.data.table(pc)

  # pairs keep arm A above arm B; order by arm-A gene number
  ord <- unique(pc[, .(sequence, gene_id, arm)])
  ord[, num := as.integer(sub("^[AB]", "", gene_id))]
  ord <- ord[order(arm, num)]
  a_names <- ord[arm == "A"]$sequence
  b_names <- ord[arm == "B"]$sequence
  # interleave: each arm-A gene followed by the arm-B gene it was paired with
  # v_pairs.tsv holds every arm-A gene; v_pair_columns.tsv holds only the pairs
  # that cleared --min-pair-identity, so the ordering is driven by the latter.
  pr <- as.data.table(pr)
  seq_order <- character(0)
  grp <- integer(0)
  pair_no <- 0L
  for (nm in a_names) {
    gid <- unique(pc[sequence == nm]$gene_id)
    hit <- pr[arm_a_gene == gid]
    pair_no <- pair_no + 1L
    seq_order <- c(seq_order, nm)
    grp <- c(grp, pair_no)
    if (nrow(hit)) {
      partner <- setdiff(ord[gene_id == hit$arm_b_gene[1]]$sequence, seq_order)
      if (length(partner)) {
        seq_order <- c(seq_order, partner[1])
        grp <- c(grp, grp[length(grp)])
      }
    }
  }
  leftover <- setdiff(unique(pc$sequence), seq_order)
  if (length(leftover)) {
    seq_order <- c(seq_order, leftover)
    grp <- c(grp, pair_no + seq_along(leftover))
  }
  groups <- setNames(grp, seq_order)
  pc <- pc[sequence %in% seq_order]

  ident <- pr[arm_a_gene %in% ord[arm == "A"]$gene_id]
  ident <- ident[order(-identity)]
  shown <- head(ident, 8)
  lab <- paste(sprintf("%s/%s %.1f%%", shown$arm_a_gene, shown$arm_b_gene,
                       shown$identity), collapse = "   ")
  if (nrow(ident) > nrow(shown))
    lab <- paste0(lab, sprintf("   (+%d more)", nrow(ident) - nrow(shown)))

  wrap <- s$wrap
  n_block <- ceiling(max(pc$column) / wrap)
  list(list(
    plot = render_alignment(pc[, .(sequence, column, base)], wrap, seq_order,
                            bands = NULL, groups = groups,
                            title = sprintf("%s — V genes in the two arms, best cross-arm match",
                                            title),
                            subtitle = sprintf(
                              "%s %s. Each arm-A V gene above its best-matching arm-B V gene; differences within a pair are marked. %s",
                              s$haplotype, s$contig, lab)),
    blocks = n_block, n_seq = length(seq_order), tag = ""))
}

# --------------------------------------------------- panel: zoomed dot plot --

#' The dot plot at a scale where the repeat is one line rather than a smudge.
#'
#' A ~20 kb window, both axes the same locus, every self-alignment hit drawn as
#' one segment: forward hits on the main diagonal in grey, inverted hits on the
#' antidiagonal in colour. The two arms are shaded on both axes and the V genes
#' are ticked along them, so the count inside a repeat can be read off.
plot_dotplot <- function(prefix, title, mark_rel = NULL) {
  s <- read_tbl(prefix, "summary")
  d <- read_tbl(prefix, "dotplot")
  g <- read_tbl(prefix, "window_genes")
  if (is.null(s) || is.null(d)) return(NULL)
  d <- as.data.table(d); g <- as.data.table(g)

  lo <- s$window_start; hi <- s$window_end
  pad <- (hi - lo) * 0.045          # room for the gene ticks outside the box
  arms <- data.table(
    arm   = c("A", "B"),
    start = c(s$arm_a_start, s$arm_b_start),
    end   = c(s$arm_a_end,   s$arm_b_end))

  g[, col := ifelse(in_arm == "A", ARM_A,
                    ifelse(in_arm == "B", ARM_B, "grey55"))]

  p <- ggplot() +
    # arm bands on both axes
    geom_rect(data = arms, aes(xmin = start, xmax = end,
                               ymin = lo - pad, ymax = hi + pad, fill = arm),
              alpha = 0.09) +
    geom_rect(data = arms, aes(ymin = start, ymax = end,
                               xmin = lo - pad, xmax = hi + pad, fill = arm),
              alpha = 0.09) +
    # LASTZ drops the trivial self-match, so the main diagonal has to be drawn:
    # without it the panel does not read as a self-alignment at all. It is the
    # sequence against itself, so it belongs at the top of the scale.
    annotate("segment", x = lo - pad, xend = hi + pad,
             y = lo - pad, yend = hi + pad,
             colour = DOT_PAL(1), linewidth = 0.5) +
    # forward hits first, so the inverted ones draw on top. Both are drawn on
    # the same scale: an inversion is a repeat like any other, and it is the
    # direction of the line, not its colour, that says which it is.
    geom_segment(data = d[inverted == FALSE],
                 aes(x = x1, xend = x2, y = y1, yend = y2, colour = identity),
                 linewidth = 0.45) +
    geom_segment(data = d[inverted == TRUE],
                 aes(x = x1, xend = x2, y = y1, yend = y2,
                     colour = identity), linewidth = 0.6) +
    # the repeat the other panels describe, so the reader knows which line
    geom_segment(data = data.table(x = s$arm_a_start, xend = s$arm_a_end,
                                   y = s$arm_b_end,   yend = s$arm_b_start),
                 aes(x = x, xend = xend, y = y, yend = yend),
                 colour = "grey10", linewidth = 3, alpha = 0.22) +
    # V genes as ticks just outside the plotting square, on both axes
    geom_segment(data = g, aes(x = rel_start, xend = rel_end,
                               y = hi + pad * 0.45, yend = hi + pad * 0.45,
                               colour = NULL), colour = g$col, linewidth = 1.5) +
    geom_segment(data = g, aes(y = rel_start, yend = rel_end,
                               x = lo - pad * 0.45, xend = lo - pad * 0.45,
                               colour = NULL), colour = g$col, linewidth = 1.5) +
    scale_fill_manual(values = c(A = ARM_A, B = ARM_B), guide = "none") +
    scale_colour_viridis_c(option = "D", direction = -1, name = "identity %",
                           limits = DOT_LIMITS, oob = scales::squish,
                           breaks = seq(DOT_LIMITS[1], DOT_LIMITS[2],
                                        length.out = 6),
                           guide = guide_colourbar(raster = FALSE,
                                                   barwidth = grid::unit(0.13, "in"),
                                                   barheight = grid::unit(2.3, "in"),
                                                   ticks.colour = "white",
                                                   title.position = "left")) +
    coord_fixed(xlim = c(lo - pad, hi + pad), ylim = c(hi + pad, lo - pad),
                expand = FALSE)

  # where the printed window sits on the antidiagonal
  if (!is.null(mark_rel))
    p <- p + geom_point(data = mark_rel, aes(x = x, y = y),
                        shape = 21, size = 3.4 * .scale(),
                        stroke = 0.7 * .scale(),
                        colour = "grey10", fill = NA)

  # y runs top to bottom, as the other dot plots in the manuscript do. This
  # needs scale_y_reverse; reversing coord_fixed's ylim on its own does nothing.
  p + scale_x_continuous(labels = function(v) sprintf("%.0f kb", v / 1000)) +
    scale_y_reverse(labels = function(v) sprintf("%.0f kb", v / 1000)) +
    labs(title = panel_title(sprintf("%s \u2014 self-alignment, %s kb window",
                         title,
                         format(round((hi - lo) / 1000), big.mark = ","))),
         subtitle = panel_sub(sprintf(
           "%s %s. The antidiagonal is the inverted repeat. Ticks are V gene calls, %s in arm A and %s in arm B, at %s positions each. Hits \u2265 %s bp; the circle marks the window printed base by base.",
           s$haplotype, s$contig, s$n_genes_a, s$n_genes_b, s$n_positions_a,
           format(s$dot_minlen, big.mark = ",")), "dot"),
         x = NULL, y = NULL) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(size = 9 * .scale(), colour = "grey10"),
          plot.subtitle = element_text(size = 7 * .scale(), colour = "grey30"),
          panel.grid = element_blank(),
          axis.text = element_text(size = 7 * .scale(), colour = "grey35"),
          # Vertical, on the LEFT of the plot. A square panel pays for a
          # legend in whichever direction it sits, so the one thing that
          # matters is how much room it takes: the title is rotated to read up
          # the bar instead of sitting above it, which is what keeps the whole
          # legend to about half an inch. The column was widened to match, so
          # the square itself is the size it was with the bar underneath.
          legend.position = "left",
          legend.direction = "vertical",
          legend.box.spacing = unit(3, "pt"),
          legend.title = element_text(size = 7 * .scale(), angle = 90,
                                      hjust = 0.5),
          legend.text = element_text(size = 6.5 * .scale()),
          legend.margin = margin(0, 0, 0, 0),
          plot.background = element_rect(fill = "white", colour = NA))
}

# ------------------------------------------- panel: the printed base window --

#' The 60-100 bp the reviewer asked to be able to read, at a size they can.
plot_zoom_window <- function(prefix, title, max_cols = 0, top_pad = 2.1) {
  s <- read_tbl(prefix, "summary")
  z <- read_tbl(prefix, "zoom")
  if (is.null(s) || is.null(z) || !nrow(z)) return(NULL)
  z <- as.data.table(z)[order(column)]
  # Trimmed from the middle, so the window stays centred on whatever
  # --zoom-pick chose. The title and the identity below are then recomputed
  # over the columns actually drawn -- quoting the untrimmed window's numbers
  # against a shorter stretch of bases is exactly the kind of mismatch a
  # reviewer catches.
  n_full <- nrow(z)
  if (max_cols > 0 && n_full > max_cols) {
    from <- (n_full - max_cols) %/% 2 + 1
    z <- z[from:(from + max_cols - 1)]
  }
  ungapped <- sum(!(z$base_a == "-" | z$base_b == "-"))
  pid <- 100 * sum(z$match) / max(ungapped, 1)
  z[, i := .I]
  wrap <- if (ZOOM_WRAP > 0) ZOOM_WRAP else nrow(z)
  z[, block := ((i - 1) %/% wrap) + 1]
  z[, x := ((i - 1) %% wrap) + 1]

  rows <- rbindlist(list(
    z[, .(block, x, column, rel_a, rel_b, row = 1, base = base_a, match)],
    z[, .(block, x, column, rel_a, rel_b, row = 2, base = base_b, match)]
  ))
  # blank rows between blocks: wide when the window is one long row and the gap
  # is only cosmetic, tight when it has been wrapped and the rows have to read
  # as one continuous stretch of sequence
  gap_rows <- if (wrap < nrow(z)) 1.2 else 1.9
  rows[, y := -((block - 1) * (2 + gap_rows) + row)]
  z[, y_top := -((block - 1) * (2 + gap_rows) + 0.5)]
  z[, y_bot := -((block - 1) * (2 + gap_rows) + 2.5)]
  z[, fill := ifelse(base_a == "-" | base_b == "-", GAP_COL,
                     ifelse(match, NA_character_, MISMATCH))]
  # the match line clustal prints under each block
  z[, tick := ifelse(base_a == "-" | base_b == "-", " ",
                     ifelse(match, "*", " "))]
  z[, y_tick := -((block - 1) * (2 + gap_rows) + 2.9)]
  # Locus coordinate for each arm, set ABOVE the block rather than to the left
  # of it. Hanging them off the left pushed the sequence itself inwards, so the
  # bases no longer lined up with the panel title; above the block they cost no
  # horizontal room and the first base sits flush with the title.
  lab_cex <- .zoom_size() * 0.8
  # BOTH ends of each row, not just the first. Arm B is drawn reverse
  # complemented, so its coordinates run DOWN the row while arm A's run up --
  # printing both ends makes that visible in the numbers themselves rather
  # than asking the reader to take "rev. comp." on trust. The wording is panel
  # B's, so the two panels say it the same way -- and like B, neither label
  # carries an arrow: the arms are folded back on each other, so a direction
  # on the page would read as the same direction in both.
  cm <- function(v) format(v, big.mark = ",", trim = TRUE)
  ends <- z[, .(a1 = rel_a[1], a2 = rel_a[.N], b1 = rel_b[1], b2 = rel_b[.N],
                y_lab = -((block[1] - 1) * (2 + gap_rows) - 0.25)), by = block]
  ends[, lab_a := sprintf("arm A  %s\u2013%s", cm(a1), cm(a2))]
  ends[, lab_b := sprintf("arm B  %s\u2013%s  rev. comp.", cm(b1), cm(b2))]
  # Arm B's label goes UNDER the block, below the match line, because arm B is
  # the lower of the two sequences. Both labels beside each other on top left
  # it ambiguous which coordinate belonged to which row.
  ends[, y_lab_b := -((block - 1) * (2 + gap_rows) + 3.7)]

  ggplot() +
    geom_rect(data = z[!is.na(fill)],
              aes(xmin = x - 0.5, xmax = x + 0.5, ymin = y_bot, ymax = y_top,
                  fill = fill), alpha = 0.45) +
    scale_fill_identity() +
    geom_text(data = rows, aes(x = x, y = y, label = base),
              family = "mono", size = .zoom_size(), colour = "grey10") +
    geom_text(data = z, aes(x = x, y = y_tick, label = tick),
              family = "mono", size = .zoom_size(), colour = "grey45") +
    geom_text(data = ends, aes(x = 1, y = y_lab, label = lab_a),
              hjust = 0, size = lab_cex, colour = ARM_A_DARK,
              family = "mono") +
    geom_text(data = ends, aes(x = 1, y = y_lab_b, label = lab_b),
              hjust = 0, size = lab_cex, colour = ARM_B_DARK,
              family = "mono") +
    scale_x_continuous(expand = expansion(add = c(0.6, 0.6))) +
    scale_y_continuous(expand = expansion(add = c(0.8, top_pad))) +
    # NOT coord_fixed: a fixed ratio centres the bases inside the panel, which
    # left a gap between the panel title and the first base. Letting x fill the
    # panel aligns the two and spreads the sequence over the full width; the
    # row spacing is set by the y range against the panel's height instead.
    coord_cartesian(clip = "off") +
    labs(title = panel_title(
           sprintf("%d bp of the repeat, base by base", nrow(z))),
         subtitle = panel_sub(sprintf(
           "Arm A above, arm B (reverse complemented) below, each row labelled with its locus coordinate. A %s window: %.1f%% identical, against %.1f%% over the whole repeat (%s aligned columns).",
           s$zoom_pick, pid, s$aln_percent_identity,
           format(s$aln_columns - s$aln_gap_columns, big.mark = ",")),
           "zoom")) +
    mono()
}

# --------------------------------------- panel: the V genes on this repeat --

#' Every V gene in arm A against its best partner in arm B, as identities.
#'
#' This is the other half of what a dot plot cannot show: not just that the arms
#' are similar, but that the V genes inside them come in pairs, and how close
#' each pair is. Genes are in arm order, so the ladder reads along the repeat.
plot_vgene_identity <- function(prefix, title) {
  s  <- read_tbl(prefix, "summary")
  pr <- read_tbl(prefix, "v_pairs")
  if (is.null(s) || is.null(pr) || !nrow(pr)) return(NULL)
  pr <- as.data.table(pr)[order(a_rel_start)]
  pr[, pair := sprintf("%s\u2013%s", arm_a_gene, arm_b_gene)]
  pr[, pair := factor(pair, levels = rev(pair))]
  pr[, prod := ifelse(isTRUE(a_productive) & isTRUE(b_productive),
                      "both productive", "")]

  ggplot(pr, aes(x = identity, y = pair)) +
    geom_vline(xintercept = s$aln_percent_identity, linetype = "22",
               colour = "grey60", linewidth = 0.4) +
    geom_segment(aes(x = 0, xend = identity, yend = pair),
                 colour = "grey85", linewidth = 1.6) +
    geom_point(aes(fill = identity), shape = 21, size = 2.6, stroke = 0.3,
               colour = "grey25") +
    geom_text(aes(label = sprintf("%.1f", identity)), hjust = -0.35,
              size = 2.4, colour = "grey25") +
    scale_fill_viridis_c(option = "D", direction = -1, guide = "none",
                         limits = c(min(60, min(pr$identity)), 100)) +
    scale_x_continuous(limits = c(0, 112), breaks = c(0, 25, 50, 75, 100),
                       labels = function(v) paste0(v, "%")) +
    labs(title = "V gene pairs across the repeat",
         subtitle = paste(strwrap(sprintf(
           "%s V calls in arm A, %s in arm B. Dashed line is the whole repeat (%.1f%%). A pair near 100%% is one V gene present twice, once per arm.",
           s$n_genes_a, s$n_genes_b, s$aln_percent_identity),
           width = SUB_WRAP[["vgene"]]), collapse = "\n"),
         x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 9, colour = "grey10"),
          plot.subtitle = element_text(size = 7, colour = "grey30"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
          axis.text.y = element_text(size = 6.6, family = "mono",
                                     colour = "grey25"),
          axis.text.x = element_text(size = 7, colour = "grey45"),
          plot.background = element_rect(fill = "white", colour = NA))
}

# ------------------------------------- panel: the two arms, aligned, with V --

#' The two arms drawn against the alignment, with their V genes and identities.
#'
#' x is the alignment column, so the arms are drawn as the aligner sees them:
#' arm A left to right along the locus, arm B reverse complemented, which means
#' arm B's genes run backwards along the locus. The first V position of arm A
#' therefore faces the last of arm B, and the ribbons show it.
#'
#' Genes here are V gene *positions*, not V calls. Most positions carry two
#' overlapping calls on opposite strands; `n_calls` is on the box when it is
#' more than one, and `gene_positions.tsv` lists which calls went into each.
#' Legend for the sign drawn on each V gene box.
#'
#' Arrows used to be drawn here, pointing towards the D cluster. They had to
#' go: the two arms are drawn in opposite coordinate frames -- arm A's
#' coordinates increase left to right, arm B is reverse complemented so its
#' decrease -- and arm B is folded round to meet arm A, so any arrow is read
#' against whichever frame the eye picks. Unfolding the hairpin would send
#' every arm-B arrow the other way.
#'
#' The strand itself has no such problem. It is a property of the gene in the
#' assembly, not of the drawing, and it says the thing the panel is for: a
#' gene and its inverted copy carry opposite signs, so the pairs that line up
#' across the ribbons read +/- or -/+.
d_note <- function(s, arm = "A") {
  "+ / \u2212 = strand in the assembly"
}

plot_arm_schematic <- function(prefix, title, short = FALSE) {
  s  <- read_tbl(prefix, "summary")
  gp <- read_tbl(prefix, "arm_gene_pairs")
  pos <- read_tbl(prefix, "gene_positions")
  cl <- read_tbl(prefix, "arm_columns")
  if (is.null(s) || is.null(gp) || is.null(pos) || !nrow(gp)) return(NULL)
  gp <- as.data.table(gp); pos <- as.data.table(pos); cl <- as.data.table(cl)

  n <- s$aln_columns
  # The panel is tall and its contents were not, so a third of it was white.
  # Everything here is in the same arbitrary y units, which means only the
  # RATIOS matter -- the panel rescales to whatever ylim ends up being. So the
  # arms move further apart (yA 1.0 -> 1.15, widening the band the ribbons and
  # their identities live in) AND the bars and gene boxes grow, while the
  # padding above and below shrinks. Growing the boxes alone would have been
  # swallowed by the rescale.
  yA <- 1.15; yB <- 0.0; hh <- 0.10      # bar half-height
  gh <- 0.20                             # gene box half-height

  # the arms themselves, and where each carries a gap in the alignment
  bars <- data.table(arm = c("A", "B"), y = c(yA, yB))
  gapruns <- function(v, y) {
    r <- rle(v)
    e <- cumsum(r$lengths); st <- e - r$lengths + 1
    k <- r$values
    if (!any(k)) return(data.table(x1 = numeric(0), x2 = numeric(0), y = y))
    data.table(x1 = st[k], x2 = e[k], y = y)
  }
  gaps <- rbindlist(list(gapruns(cl$base_a == "-", yA),
                         gapruns(cl$base_b == "-", yB)))

  pos <- pos[!is.na(column_start)]
  pos[, y := ifelse(arm == "A", yA, yB)]

  # Which way each V gene points, one arrow per gene.
  #
  # The caller mirrors nearly every V call onto the opposite strand, so a
  # merged position usually carries one '+' call and one '-' call and the
  # Strand column alone cannot say which is the gene. The extract script tells
  # them apart by translating each call in its own orientation: a real V gene
  # shows the IGHV framework motifs, its mirror shows none. `strand_locus` is
  # the surviving call's strand (`strand_source` says how it was decided).
  #
  # The sign is the strand in the ASSEMBLY, written on the box rather than
  # drawn as a direction -- see d_note() for why an arrow cannot be read here.
  # Neighbouring genes therefore alternate wherever the locus alternates, which
  # is the whole point of showing them, and paired genes read opposite.
  signs <- pos[!is.na(strand_locus), .(
    x = (column_start + column_end) / 2, y = y,
    sign = ifelse(strand_locus == "+", "+", "\u2212"))]
  if (!nrow(signs)) signs <- NULL

  # ribbons between paired positions
  gp2 <- gp[!is.na(b_position)]
  rib <- gp2[, {
    data.table(
      x = c(a_column_start, a_column_end, b_column_end, b_column_start),
      y = c(yA - gh, yA - gh, yB + gh, yB + gh))
  }, by = .(pair = a_position, identity, overlap_columns)]
  gp2[, xlab := (a_column_start + a_column_end + b_column_start +
                   b_column_end) / 4]
  setorder(gp2, xlab)
  gp2[, partial := overlap_columns <
        0.5 * pmin(a_column_end - a_column_start, b_column_end - b_column_start)]
  # One height for every number, written UP the ribbon rather than across it.
  # Alternating them above and below the midline was what kept them from
  # colliding, but it made the row read as a zigzag and there was no line to
  # compare them along. Vertical text fits inside a gene-width ribbon, so they
  # all sit at the same height, and "partial" goes on the end of the same
  # string instead of needing a second row of its own.
  gp2[, ylab := (yA + yB) / 2]
  gp2[, ident_lab := ifelse(partial, sprintf("%.1f%%  partial", identity),
                            sprintf("%.1f%%", identity))]

  # a handful of locus coordinates along each arm, to show B running backwards
  at <- round(seq(0.09 * n, 0.91 * n, length.out = 5))
  ax <- cl[column %in% at]
  # the arm label sits above the coordinate ticks when they are drawn, and in
  # their place when they are not
  lab_off <- if (SHOW_ARM_TICKS) 0.72 else 0.38
  y_floor <- yB - gh - lab_off - (if (SHOW_STRAND_KEY) 0.48 else 0.13)

  # The two arms are one piece of DNA: arm A runs into the spacer and the spacer
  # runs into arm B. Drawing that join on the right, where the end of arm A and
  # the start of arm B meet, is what makes the panel a repeat rather than two
  # unrelated sequences -- and it puts A8 next to B1, which is its partner.
  d    <- 0.075 * n
  loop <- data.table(x = c(n, n + d, n + d, n),
                     y = c(yA, yA, yB, yB))
  # A fold-back has no spacer -- the end of arm A runs straight into the start
  # of arm B -- so the bracket stays but there is no length to write on it.
  sp_txt <- if (is.finite(s$spacer) && s$spacer > 0)
    data.table(x = n + d * 1.45, y = (yA + yB) / 2,
               label = sprintf("spacer %s bp",
                               format(s$spacer, big.mark = ","))) else
    data.table(x = numeric(0), y = numeric(0), label = character(0))
  x_pad <- if (nrow(sp_txt)) c(0.15, 0.145) else c(0.105, 0.10)

  ggplot() +
    geom_polygon(data = rib, aes(x = x, y = y, group = pair, fill = identity),
                 alpha = RIBBON_ALPHA, colour = NA) +
    geom_segment(data = bars, aes(x = 1, xend = n, y = y, yend = y),
                 colour = "grey70", linewidth = 0.3) +
    geom_rect(data = bars, aes(xmin = 1, xmax = n, ymin = y - hh,
                               ymax = y + hh, colour = arm),
              fill = "grey96", linewidth = 0.3) +
    geom_rect(data = gaps, aes(xmin = x1, xmax = x2, ymin = y - hh,
                               ymax = y + hh),
              fill = GAP_COL, colour = NA, alpha = 0.75) +
    geom_rect(data = pos, aes(xmin = column_start, xmax = column_end,
                              ymin = y - gh, ymax = y + gh, fill = NULL),
              fill = ifelse(pos$arm == "A", ARM_A, ARM_B),
              colour = "grey25", linewidth = 0.25) +
    {if (!is.null(signs)) geom_text(
       data = signs, aes(x = x, y = y, label = sign), colour = "white",
       fontface = "bold", size = 3.5 * .scale()) else NULL} +
    geom_text(data = pos, aes(x = (column_start + column_end) / 2,
                              y = y + ifelse(arm == "A", gh + 0.15,
                                             -gh - 0.15),
                              label = position_id),
              size = 2.7 * .scale(), colour = "grey15") +
    geom_text(data = gp2, aes(x = xlab, y = ylab, label = ident_lab),
              angle = 90, size = 2.5 * .scale(), colour = "grey10") +
    # locus coordinates: arm A increases, arm B decreases
    {if (SHOW_ARM_TICKS) geom_text(
       data = ax, aes(x = column, y = yA + gh + 0.42,
                      label = format(rel_a, big.mark = ",")),
       size = 2 * .scale(), colour = ARM_A_DARK) else NULL} +
    {if (SHOW_ARM_TICKS) geom_text(
       data = ax, aes(x = column, y = yB - gh - 0.42,
                      label = format(rel_b, big.mark = ",")),
       size = 2 * .scale(), colour = ARM_B_DARK) else NULL} +
    # Just which arm it is, centred over the bar. The coordinate ranges are
    # gone: they are in the legend, and here they only competed with the
    # identities inside the ribbons for the reader's eye. So are the arrows --
    # the arms are drawn folded back on each other, where a left or right
    # arrow on the page does not mean the same thing in the two of them, and
    # "rev. comp." is the honest way to say what arm B is.
    annotate("text", x = (1 + n) / 2, y = yA + gh + lab_off, hjust = 0.5,
             size = 3.0 * .scale(),
             colour = ARM_A_DARK, fontface = "bold", label = "arm A") +
    annotate("text", x = (1 + n) / 2, y = yB - gh - lab_off, hjust = 0.5,
             size = 3.0 * .scale(),
             colour = ARM_B_DARK, fontface = "bold",
             label = "arm B \u2013 rev. comp.") +
    # The key gets a line of its own under the arm B label. Beside either arm
    # label it ran into the coordinate range as soon as panel C took more width.
    {if (SHOW_STRAND_KEY) annotate(
       "text", x = n, y = yB - gh - lab_off - 0.36, hjust = 1,
       size = 2.2 * .scale(), colour = "grey30",
       label = d_note(s, "A")) else NULL} +
    geom_path(data = loop, aes(x = x, y = y), colour = "grey45",
              linewidth = 0.4, linejoin = "round") +
    geom_text(data = sp_txt, aes(x = x, y = y, label = label), angle = 90,
              size = 2.3 * .scale(), colour = "grey35") +
    scale_colour_manual(values = c(A = ARM_A, B = ARM_B), guide = "none") +
    scale_fill_viridis_c(option = "D", direction = -1, guide = "none",
                         limits = c(min(85, min(gp2$identity)), 100)) +
    # the spacer bracket and its label hang off the right end, so the left
    # needs the same room back or the two arms sit off-centre under C
    scale_x_continuous(expand = expansion(mult = x_pad)) +
    coord_cartesian(ylim = c(y_floor, yA + gh + lab_off + 0.15)) +
    labs(title = panel_title(
           if (short) "The two arms aligned, with V genes" else
             "The two arms aligned, with their V genes"),
         subtitle = panel_sub(sprintf(
           "%s V gene positions per arm (from %s and %s overlapping calls). Each arm-A position faces the arm-B position aligned to it, labelled with identity over the columns they share. The sign on a gene is the strand it sits on in the assembly: arm B is drawn reverse complemented, so a direction on the page would mean different things in the two arms, while a gene and its inverted copy always read opposite signs. Where the caller reports a gene on both strands, the one that translates into the IGHV frameworks is drawn. Dark ticks mark columns where that arm carries a gap.",
           s$n_positions_a, s$n_genes_a, s$n_genes_b), "vgene"),
         x = NULL, y = NULL) +
    mono()
}

# ------------------------------------------- panel: the fold-back test --------

#' Where this repeat's center sits in the distribution of every diagonal one.
#'
#' hairpin.py scores the middle of a diagonal inversion -- the putative hairpin
#' tip -- against a random window of the same width. On its own that number
#' says nothing; what matters is whether this repeat's center is unusual, so
#' the panel draws the whole distribution and marks this one on it.
plot_hairpin <- function(prefix, title) {
  all <- read_tbl(prefix, "hairpin_all")
  if (is.null(all) || !nrow(all)) return(NULL)
  all <- as.data.table(all)
  w   <- sprintf("%dbp", HAIRPIN_WINDOW)

  cols <- c(paste0("RandomIdentity", w), paste0("MiddleIdentity", w),
            "WholeIdentity")
  lab  <- c(sprintf("random\n%d bp", HAIRPIN_WINDOW),
            sprintf("center\n%d bp", HAIRPIN_WINDOW), "whole\ninversion")

  long <- rbindlist(lapply(seq_along(cols), function(i)
    data.table(what = lab[i],
               identity = suppressWarnings(as.numeric(all[[cols[i]]])))))
  long <- long[!is.na(identity)]
  long[, what := factor(what, levels = lab)]

  # The fills are already set at the lightness the rest of the figure is drawn
  # at, so they go on at full opacity -- another alpha would wash them out.
  fills <- setNames(HAIRPIN_COLS[seq_along(lab)], lab)

  ggplot(long, aes(x = what, y = identity, fill = what)) +
    geom_violin(trim = FALSE, alpha = 1, colour = "grey45", linewidth = 0.3) +
    geom_boxplot(width = 0.2, colour = "grey20", alpha = 0.7,
                 outlier.shape = NA, linewidth = 0.3) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_y_continuous(breaks = seq(0, 100, 20),
                       labels = function(v) paste0(v, "%"),
                       expand = expansion(mult = c(0.04, 0.06))) +
    labs(title = panel_title("Identity across regions"),
         subtitle = panel_sub(sprintf(
           "All %s diagonal inversions in the IGH dataset. The center of the alignment is the putative hairpin tip; the random window is the same width elsewhere in the same alignment. The two windows share a fill, deliberately off the identity scale of panels A and B; the whole inversion is the neutral reference.",
           format(nrow(all), big.mark = ",")), "hairpin"),
         x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(size = 9 * .scale(), colour = "grey10"),
          plot.subtitle = element_text(size = 7 * .scale(), colour = "grey30"),
          axis.text = element_text(size = 7 * .scale(), colour = "grey25"),
          plot.background = element_rect(fill = "white", colour = NA))
}

# --------------------------------------------- the two of them, side by side --

#' Where on the drawn repeat the printed window sits.
#'
#' The dot plot draws the repeat as a straight segment, but the alignment
#' itself wanders off that line wherever there is an indel, so marking the
#' window at (mean rel_a, mean rel_b) leaves the circle beside the line rather
#' than on it. Take the arm-A coordinate, which is what the window is anchored
#' to, and read the arm-B coordinate off the segment that is actually drawn.
window_mark <- function(s, z) {
  mx <- mean(z$rel_a)
  f  <- (mx - s$arm_a_start) / (s$arm_a_end - s$arm_a_start)
  data.table(x = mx, y = s$arm_b_end - f * (s$arm_b_end - s$arm_b_start))
}

#' The four-panel figure: dot plot, arms, fold-back test, bases.
#'
#' Only for a repeat whose two arms are the halves of a diagonal inversion.
#' There the spacer is zero by construction, which is the whole point of
#' putting it next to the separated repeat: the same locus makes both kinds.
plot_hairpin_figure <- function(prefix, title) {
  s <- read_tbl(prefix, "summary")
  z <- read_tbl(prefix, "zoom")
  if (is.null(s) || is.null(z) || !nrow(z)) return(NULL)
  z  <- as.data.table(z)
  if (is.null(read_tbl(prefix, "hairpin"))) return(NULL)   # not a fold-back
  parts <- with_text_scale(HAIRPIN_TEXT, list(
    dp = plot_dotplot(prefix, title, mark_rel = window_mark(s, z)),
    vg = plot_arm_schematic(prefix, title, short = TRUE),
    hp = plot_hairpin(prefix, title)))
  # D is built at its own size: it is the only panel whose job is to be read
  # letter by letter, and it has the whole page width to do it in.
  #
  # free(type = "panel", side = "l") is what actually gives it that width.
  # Patchwork aligns PANEL regions across a design grid, so D -- which spans
  # every column -- had its left edge pulled in to meet panel A's, i.e. to the
  # right of A's y axis AND its colour bar. That is about an inch and a half of
  # blank page before the first base, and it got worse every time the legend
  # grew. Freeing the left releases D from that alignment; it has no axis of
  # its own (theme_void), so there is nothing the alignment was buying.
  zw <- patchwork::free(
    with_text_scale(HAIRPIN_TEXT * HAIRPIN_ZOOM_TEXT,
                    plot_zoom_window(prefix, title,
                                     max_cols = HAIRPIN_ZOOM_BP,
                                     top_pad = 1.2)),
    type = "panel", side = "l")
  dp <- parts$dp; vg <- parts$vg; hp <- parts$hp
  if (is.null(dp) || is.null(zw) || is.null(hp) || is.null(vg)) return(NULL)
  # the bases get the full width -- they are the one panel that needs it --
  # and the other three share the row above
  # the dot plot's title is the longest thing in the row, so its column has to
  # be wide enough to hold it or it runs into the next panel's tag
  # The base-by-base panel wants the full page width in every arrangement:
  # its letters are a fixed size, so narrowing it means printing fewer bases,
  # not smaller ones. Only the three panels above it move.
  #
  # Each arrangement is a `design` grid rather than nested `+` and `/`
  # expressions. Patchwork FLATTENS a patchwork used as the left operand
  # instead of nesting it, so `(A + B + plot_layout(widths = ...)) / C` fails
  # with "need 4 panels but nrow and ncol provide 2"; a design string has no
  # such trap, and the column counts read as the relative widths directly.
  #
  #   row3      A | B | C across the top          the three-across layout
  #   rightcol  A on the left, B over C right     B gets the height
  #   bleft     B on the left, A over C right     B gets the width
  #   stack     A | B across, C on its own row    C full width
  #
  # B holds a schematic with seven labelled genes and five ribbons and is the
  # panel that suffers first when squeezed; A is square, so every column of
  # width it gives up is also height off the whole top block.
  design <- switch(
    HAIRPIN_LAYOUT,
    # A gets a wider column than it used to: its colour bar moved underneath
    # the plot, so the whole column is now the square, and a square panel
    # turns width into height. C is the narrowest -- three violins and a y
    # axis is all it holds.
    row3 = paste(c(rep("AAAAAAAAAAAAAAABBBBBBBBBBBBBBBBBCCCCCCCC", 10),
                   rep("DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD", 3)),
                 collapse = "\n"),
    rightcol = paste(c(rep("AAAAAAAAAABBBBBBBBBB", 6),
                       rep("AAAAAAAAAACCCCCCCCCC", 4),
                       rep("DDDDDDDDDDDDDDDDDDDD", 3)), collapse = "\n"),
    bleft = paste(c(rep("BBBBBBBBBBBBAAAAAAAA", 6),
                    rep("BBBBBBBBBBBBCCCCCCCC", 4),
                    rep("DDDDDDDDDDDDDDDDDDDD", 3)), collapse = "\n"),
    stack = paste(c(rep("AAAAAAABBBBBBBBBBBBB", 8),
                    rep("CCCCCCCCCCCCCCCCCCCC", 5),
                    rep("DDDDDDDDDDDDDDDDDDDD", 3)), collapse = "\n"),
    stop("unknown HAIRPIN_LAYOUT: ", HAIRPIN_LAYOUT))

  # The tags are the one thing in this figure set in Roboto rather than the
  # device default, and the one thing not bold -- matching Figure 1's
  # contig/strand composite, which the same reader sees. `family` is resolved
  # by fontconfig at render time (save_pair draws the SVG through cairo, which
  # writes the glyphs as outlines), so Roboto has to be installed on the
  # machine doing the rendering: `fc-list | grep -i roboto`. Without it cairo
  # falls back silently rather than erroring. The zoom figure's tags, below,
  # are deliberately left as they were.
  wrap_plots(A = dp, B = vg, C = hp, D = zw, design = design) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 13 * FIG_SCALE * HAIRPIN_TEXT,
                                  family = "Roboto", face = "plain"))
}

plot_zoom <- function(prefix, title) {
  s <- read_tbl(prefix, "summary")
  z <- read_tbl(prefix, "zoom")
  if (is.null(s) || is.null(z) || !nrow(z)) return(NULL)
  z <- as.data.table(z)
  mark <- window_mark(s, z)
  dp <- plot_dotplot(prefix, title, mark_rel = mark)
  zw <- plot_zoom_window(prefix, title)
  if (is.null(dp) || is.null(zw)) return(NULL)
  vg <- plot_arm_schematic(prefix, title)
  if (is.null(vg)) vg <- plot_vgene_identity(prefix, title)
  if (identical(ZOOM_LAYOUT, "stacked")) {
    # the dot plot is square (coord_fixed), so the right-hand column is as tall
    # as it is wide and the schematic stretches into whatever the bases leave
    right <- if (is.null(vg)) zw else vg / zw + plot_layout(heights = c(1, 0.4))
    out <- dp + right + plot_layout(widths = c(1, 1.35))
  } else {
    right <- if (is.null(vg)) zw else zw / vg + plot_layout(heights = c(1, 1.15))
    out <- dp + right + plot_layout(widths = c(1, 1.15))
  }
  out + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 10 * .scale(), face = "bold"))
}

# ------------------------------------------------------------------- saving --

#' Write a plot as both a PNG and an SVG that look the same.
#'
#' ggsave picks svglite for a .svg, and svglite writes one font-family with no
#' fallback. Any viewer without that exact font silently drops to its default
#' serif, which is why the SVGs were coming out looking like Times while the
#' PNGs were fine. The cairo device draws text as glyph outlines, so the SVG
#' carries the same typeface the PNG does -- at the cost of the text no longer
#' being selectable in the file.
#' cairo = FALSE keeps ggsave's svglite for the base-by-base alignment pages:
#' they are one monospace family throughout, so the fallback problem does not
#' bite, outlining tens of thousands of glyphs would multiply the file size,
#' and leaving the bases as text means the sequence can still be copied out.
save_pair <- function(path_noext, plot, width, height, png_dpi = 300,
                      bg = "white", cairo = TRUE) {
  ggsave(paste0(path_noext, ".png"), plot, width = width, height = height,
         units = "in", dpi = png_dpi, bg = bg, limitsize = FALSE)
  if (cairo && isTRUE(capabilities("cairo"))) {
    grDevices::svg(paste0(path_noext, ".svg"), width = width, height = height,
                   bg = bg)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot)
  } else {
    ggsave(paste0(path_noext, ".svg"), plot, width = width, height = height,
           units = "in", dpi = 400, bg = bg, limitsize = FALSE)
  }
  invisible(path_noext)
}

# A block is pg$n_seq sequence rows plus the blank rows between blocks, so the
# height has to follow the number of sequences, not just the block count --
# otherwise a ten-sequence V-pair page is drawn on top of itself.
ROW_IN   <- 0.135   # height of one sequence row
BLOCK_PAD <- 1.6    # blank rows between blocks, matching render_alignment()

save_alignment <- function(pg, key, what) {
  if (is.null(pg$plot)) return(invisible(NULL))
  width  <- 0.6 + 0.105 * (WRAP_IN + NAME_COLS)
  height <- 1.1 + pg$blocks * (pg$n_seq + BLOCK_PAD) * ROW_IN
  save_pair(file.path(FIG_DIR, sprintf("%s_%s%s", key, what, pg$tag)),
            pg$plot, width = width, height = min(height, 200), cairo = FALSE)
  cat(sprintf("  %s_%s%s  (%d blocks x %d seqs, %.1f x %.1f in)\n",
              key, what, pg$tag, pg$blocks, pg$n_seq, width, height))
}

for (i in seq_len(nrow(SAMPLES))) {
  prefix <- sample_prefix(i)
  key    <- sprintf("%s_%s_%s", SAMPLES$haplotype[i], SAMPLES$locus[i],
                    SAMPLES$label[i])
  title  <- SAMPLES$title[i]
  cat(key, "\n")
  if (is.null(read_tbl(prefix, "summary"))) {
    cat("  no tables -- run extract_repeat_alignment.py for this sample\n")
    next
  }

  if ("map" %in% DRAW) {
    p <- plot_map(prefix, title)
    if (!is.null(p)) {
      save_pair(file.path(FIG_DIR, sprintf("%s_map", key)), p,
                width = 9, height = 3.2)
      cat("  ", key, "_map\n", sep = "")
    }
  }
  if ("zoom" %in% DRAW) {
    p <- plot_zoom(prefix, title)
    if (!is.null(p)) {
      zw_in <- if (identical(ZOOM_LAYOUT, "stacked")) ZOOM_WIDTH_IN else 13
      zh_in <- if (identical(ZOOM_LAYOUT, "stacked")) ZOOM_HEIGHT_IN else 6.6
      # the PNG is asked for at an exact pixel width, so its dpi follows from
      # the figure's width in inches; the SVG is vector and does not care
      save_pair(file.path(FIG_DIR, sprintf("%s_zoom", key)), p,
                width = zw_in, height = zh_in, png_dpi = ZOOM_PNG_PX / zw_in)
      cat("  ", key, "_zoom\n", sep = "")
    }
  }
  if ("hairpin" %in% DRAW) {
    p <- plot_hairpin_figure(prefix, title)
    if (!is.null(p)) {
      save_pair(file.path(HAIRPIN_FIG_DIR, sprintf("%s_hairpin", key)), p,
                width = ZOOM_WIDTH_IN, height = HAIRPIN_H_IN,
                png_dpi = ZOOM_PNG_PX / ZOOM_WIDTH_IN)
      cat("  ", key, "_hairpin\n", sep = "")
    }
  }
  if ("arms" %in% DRAW)
    for (pg in plot_arms(prefix, title)) save_alignment(pg, key, "arms")
  if ("vpairs" %in% DRAW)
    for (pg in plot_vpairs(prefix, title)) save_alignment(pg, key, "vpairs")
}

cat("figures written to", FIG_DIR, "\n")
if ("hairpin" %in% DRAW)
  cat("  ... except the fold-back figure:", HAIRPIN_FIG_DIR, "\n")
