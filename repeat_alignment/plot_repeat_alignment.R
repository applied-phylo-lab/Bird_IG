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
# Sourced interactively in RStudio; figures land in figures/repeat_alignment/.

library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)

# ---- edit these ----
INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"

# One row per repeat to draw: the haplotype it came from, the --label the
# extract script was given, and a title for the panels.
SAMPLES <- data.table(
  order     = c("Songbirds",    "Owls"),
  species   = c("House_Finch",  "Tawny_Owl"),
  haplotype = c("bHaeMex1.pri", "bStrAlu1_pri"),
  locus     = c("IGH",          "IGH"),
  label     = c("hf",           "owl"),
  title     = c("House finch IGH", "Tawny owl IGH")
)

DRAW            <- c("map", "arms", "vpairs")  # which panels to save
BLOCKS_PER_PAGE <- 40     # 0 = one tall page; otherwise split the arms panel
BASE_SIZE       <- 2.1    # nucleotide letter size; 2.1 is readable at 1:1
SHOW_RULER      <- TRUE   # position of the first column of each block
MARK            <- "mismatch"  # "mismatch" shades differences, "identity"
                               # shades matches, "none" draws letters only
# --------------------

WRAP_IN   <- 60   # columns per block the figure is sized for; must match --wrap
NAME_COLS <- 26   # left margin for sequence names, in column widths

FIG_DIR <- file.path(REPO_DIR, "figures", "repeat_alignment")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

ARM_A     <- "#87b4dc"   # the IGH blue the other figures use
ARM_B     <- "#638E6E"
MISMATCH  <- "#c44536"
GAP_COL   <- "#e8b04b"
MATCH_COL <- "#dfe8f0"
GENE_PLUS <- "grey25"
GENE_MINUS <- "grey60"

mono <- function(size = BASE_SIZE) {
  theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 9, hjust = 0, colour = "grey10"),
          plot.subtitle = element_text(size = 7.5, colour = "grey30"),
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

# ------------------------------------------------------------------- saving --

# A block is pg$n_seq sequence rows plus the blank rows between blocks, so the
# height has to follow the number of sequences, not just the block count --
# otherwise a ten-sequence V-pair page is drawn on top of itself.
ROW_IN   <- 0.135   # height of one sequence row
BLOCK_PAD <- 1.6    # blank rows between blocks, matching render_alignment()

save_alignment <- function(pg, key, what) {
  if (is.null(pg$plot)) return(invisible(NULL))
  width  <- 0.6 + 0.105 * (WRAP_IN + NAME_COLS)
  height <- 1.1 + pg$blocks * (pg$n_seq + BLOCK_PAD) * ROW_IN
  for (ext in c("svg", "png")) {
    ggsave(file.path(FIG_DIR, sprintf("%s_%s%s.%s", key, what, pg$tag, ext)),
           pg$plot, width = width, height = min(height, 200),
           units = "in", dpi = 300, limitsize = FALSE)
  }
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
      for (ext in c("svg", "png"))
        ggsave(file.path(FIG_DIR, sprintf("%s_map.%s", key, ext)), p,
               width = 9, height = 3.2, units = "in", dpi = 300)
      cat("  ", key, "_map\n", sep = "")
    }
  }
  if ("arms" %in% DRAW)
    for (pg in plot_arms(prefix, title)) save_alignment(pg, key, "arms")
  if ("vpairs" %in% DRAW)
    for (pg in plot_vpairs(prefix, title)) save_alignment(pg, key, "vpairs")
}

cat("figures written to", FIG_DIR, "\n")
