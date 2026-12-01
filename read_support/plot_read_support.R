# IGV-like read-support figure for one IG locus.
#
# Shows the HiFi reads that built an assembly laid out over an IG locus, against
# the inversions called from that locus's LASTZ self-alignment, to make the point
# that the inverted structure is read-supported rather than an assembly artefact.
# IGL, which has no inverted alignments at all, is the contrast.
#
# Support comes at two levels, and the figures keep them apart. Most inversions
# are covered end to end by a single read. The few longer than any read are not
# thereby unsupported: every position inside them is crossed by reads carrying
# kilobases of aligned sequence on both sides, so an overlapping chain pins the
# span down. Only a feature with neither is a real gap, drawn in red.
#
# Tracks are built by read_support/extract_read_support.py; run that first for
# every haplotype x locus listed in SAMPLES below.
#
# A second figure per locus pairs the self-alignment dot plot with the reads on
# a shared x axis, so you can see which structure on the dot plot each read
# crosses -- and that the big inversions on the antidiagonal are the ones no
# read reaches.
#
# Panels, top to bottom:
#   coverage    binned read depth
#   reads       one segment per read, packed into rows as IGV does
#   inversions  one segment per inverted segment, coloured by whether a single
#               read covers it end to end
#   V genes     ticks, plus strand up and minus strand down
#
# CloseRead's own QC panels are NOT here: they are drawn by
# read_support/plot_closeread_combined.py, which reproduces them exactly from
# CloseRead's output. This script keeps the single-locus views, the dot plot and
# the length scatter.
#
# Sourced interactively in RStudio; figures land in figures/read_support/.

library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

# ---- edit these ----
INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"
ORDER     <- "Songbirds"
SPECIES   <- "RedWinged_Blackbird"

# haplotype x locus to draw; the IGH/IGL pair figure uses the first row of each
SAMPLES <- data.table(
  haplotype = c("bAgePho2_pri", "bAgePho2_pri", "bAgePho2_alt"),
  locus     = c("IGH",          "IGL",          "IGL")
)

SHOW_PAIRS <- FALSE   # TRUE adds a track of inverted-repeat pairs (two arms apart)
MIN_MAPQ   <- 20      # must match the extract run; reads below it are drawn amber
MINLEN     <- 250     # must match the extract run; only used for axis labelling
READ_COLOUR <- "none" # "none", "strand", or "mapq" -- what the read segments encode
BIG_INV     <- 20000  # inversions at least this long get a label on the dot plot
# A V gene matches every other V gene, so at the 250 bp used for counting the dot
# plot is a solid lattice. 1 kb keeps the structure and drops the gene-on-gene
# hits, as the old dotplot_1000.R did.
DOT_MINLEN  <- 1000
# --------------------

FIG_DIR <- file.path(REPO_DIR, "figures", "read_support")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

IGH_BLUE    <- "#87b4dc"
IGL_GREEN   <- "#638E6E"
SPANNED     <- "#2a7f62"   # covered end to end by a single read
CHAINED     <- "#3f7ea8"   # longer than a read, but held by an overlapping chain
UNSUPPORTED <- "#c44536"   # neither -- a real gap in the evidence
READ_GREY   <- "grey55"

SUPPORT_COLS <- c(read = SPANNED, chain = CHAINED, none = UNSUPPORTED)
SUPPORT_LABS <- c(read  = "spanned by one read",
                  chain = "held by an overlapping read chain",
                  none  = "unsupported")
DOT_COLS <- c(forward = "grey82", pair = "#b9c7d4",
              read = SPANNED, chain = CHAINED, none = UNSUPPORTED)
DOT_LABS <- c(forward = "forward match",
              pair    = "inverted repeat pair",
              read    = "inversion, spanned by one read",
              chain   = "inversion, held by a read chain",
              none    = "inversion, unsupported")

# only draw keys for the levels actually present, so IGL's empty panel and a
# locus with no gaps do not advertise categories that never occur
support_scale <- function(vals, guide = "legend") {
  lv <- intersect(names(SUPPORT_COLS), unique(as.character(vals)))
  # breaks and labels must be the same length, so subset both to what is present
  scale_colour_manual(values = SUPPORT_COLS, breaks = lv,
                      labels = unname(SUPPORT_LABS[lv]), name = NULL,
                      guide = guide, na.value = "grey72")
}

dot_scale <- function(present) {
  lv <- intersect(names(DOT_COLS), present)
  scale_colour_manual(values = DOT_COLS, breaks = lv,
                      labels = unname(DOT_LABS[lv]), name = NULL,
                      na.value = "grey82")
}

locus_colour <- function(locus) if (locus == "IGH") IGH_BLUE else IGL_GREEN

# Tracks are written to {haplotype_dir}/read_support/ by the extract script.
track <- function(haplotype, locus, name) {
  path <- file.path(INPUT_DIR, ORDER, SPECIES, haplotype, "read_support",
                    sprintf("%s_%s_%s.tsv", haplotype, locus, name))
  if (!file.exists(path)) stop("missing track, run extract_read_support.py first: ", path)
  fread(path)
}

# Everything is plotted in kb from the start of the refined locus, so the two
# loci are comparable and IGL's 6.3 Mb contig offset stays out of the axis.
to_kb <- function(x) x / 1000

# The x window is the locus plus the flanks the extract script fetched. Panels
# use coord_cartesian so a read running past the edge is drawn cut off, the way
# IGV shows it, instead of being dropped by the scale.
clip_x <- function(p, xlim) p + coord_cartesian(xlim = xlim, expand = FALSE)

# Dashed verticals at the annotated locus boundaries, on every panel.
locus_edges <- function(locus_len) {
  geom_vline(xintercept = c(0, to_kb(locus_len)), linetype = 2,
             colour = "grey75", linewidth = 0.3)
}

base_theme <- theme_classic(base_size = 10) +
  theme(
    plot.title      = element_text(size = 10, face = "bold"),
    plot.subtitle   = element_text(size = 8, colour = "grey30"),
    axis.title.x    = element_blank(),
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.line.x     = element_blank(),
    plot.margin     = margin(2, 6, 2, 6)
  )


# ---- panels ---------------------------------------------------------------

# Read depth, with the chain drawn over it: the darker line is how many reads
# cross each base carrying at least `anchor` bp of alignment on both sides.
# Where that line stays well above zero, an overlapping run of reads holds the
# sequence together even where nothing spans a whole feature.
coverage_panel <- function(cov, xlim, locus, locus_len) {
  cov <- cov[, mid := to_kb((start + end) / 2 - locus_start)]
  inside <- cov[mid >= 0 & mid <= to_kb(locus_len)]
  anchor_kb <- if ("anchor" %in% names(cov)) cov$anchor[1] / 1000 else NA

  p <- ggplot(cov, aes(mid)) +
    locus_edges(locus_len) +
    geom_area(aes(y = depth), fill = locus_colour(locus), colour = NA, alpha = 0.75)
  if ("anchor_depth" %in% names(cov)) {
    p <- p + geom_line(aes(y = anchor_depth), colour = CHAINED, linewidth = 0.5)
  }
  p <- p +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(y = "depth",
         subtitle = if ("anchor_depth" %in% names(cov))
           sprintf("mean %.0fx read depth; blue: reads crossing with >= %.0f kb aligned either side (median %.0fx, min %.0fx)",
                   mean(inside$depth), anchor_kb,
                   median(inside$anchor_depth), min(inside$anchor_depth))
         else sprintf("mean %.0fx over the locus", mean(inside$depth))) +
    base_theme
  clip_x(p, xlim)
}

reads_panel <- function(reads, xlim, locus_len) {
  reads <- reads[, `:=`(x = to_kb(rel_start), xend = to_kb(rel_end),
                        low_mapq = mapq < MIN_MAPQ)]
  n_low <- sum(reads$low_mapq)
  sub <- sprintf("%d reads, median %.1f kb aligned; %s",
                 nrow(reads), median(reads$aln_len) / 1000,
                 if (n_low > 0) sprintf("%d below MAPQ %d, in amber", n_low, MIN_MAPQ)
                 else sprintf("all at MAPQ >= %d", MIN_MAPQ))

  key <- switch(READ_COLOUR,
    strand = list(aes(colour = strand),
                  scale_colour_manual(values = c("+" = "#7d9ec0", "-" = "#c08f7d"),
                                      name = NULL)),
    mapq   = list(aes(colour = mapq),
                  scale_colour_viridis_c(name = "MAPQ", option = "mako",
                                         direction = -1)),
    list(aes(colour = low_mapq),
         scale_colour_manual(values = c("FALSE" = READ_GREY, "TRUE" = "#e4b363"),
                             guide = "none")))

  p <- ggplot(reads) +
    locus_edges(locus_len) +
    geom_segment(modifyList(aes(x = x, xend = xend, y = row, yend = row), key[[1]]),
                 linewidth = 1.1, lineend = "butt") +
    key[[2]] +
    scale_y_reverse(expand = expansion(mult = 0.02)) +
    labs(y = "reads", subtitle = sub) +
    base_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          legend.position = if (READ_COLOUR == "none") "none" else "right")
  clip_x(p, xlim)
}

inversion_panel <- function(inv, xlim, locus_len, which_kind = "diagonal",
                            label = "inversions") {
  sel <- if (nrow(inv) == 0) inv else inv[inv$kind == which_kind]
  if (nrow(sel) == 0) {
    p <- ggplot() +
      locus_edges(locus_len) +
      annotate("text", x = mean(xlim), y = 0, size = 3, colour = "grey40",
               label = sprintf("no inverted self-alignments (arms >= %d bp)",
                               MINLEN)) +
      scale_y_continuous(breaks = NULL) +
      labs(y = label) +
      base_theme +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            axis.line.y = element_blank())
    return(clip_x(p, xlim))
  }
  sel <- sel[, `:=`(x = to_kb(rel_start), xend = to_kb(rel_end))]
  n_read  <- sum(sel$support == "read")
  n_chain <- sum(sel$support == "chain")
  n_none  <- sum(sel$support == "none")
  sub <- sprintf("%d of %d spanned by one read (%.0f%%, median %d reads each)%s%s",
                 n_read, nrow(sel), 100 * n_read / nrow(sel),
                 as.integer(median(sel$n_reads_span)),
                 if (n_chain > 0)
                   sprintf("; %d held by a read chain, weakest %dx",
                           n_chain, min(sel[support == "chain"]$chain_depth)) else "",
                 if (n_none > 0) sprintf("; %d UNSUPPORTED", n_none) else "")
  p <- ggplot(sel) +
    locus_edges(locus_len) +
    geom_segment(aes(x = x, xend = xend, y = row, yend = row, colour = support),
                 linewidth = 1.4, lineend = "butt") +
    support_scale(sel$support) +
    scale_y_reverse(expand = expansion(mult = 0.04)) +
    labs(y = label, subtitle = sub) +
    base_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.key.height = unit(6, "pt"))
  clip_x(p, xlim)
}

# Inverted-repeat pairs: the two arms, joined by a thin line across the spacer.
pairs_panel <- function(inv, xlim, locus_len) {
  sel <- if (nrow(inv) == 0) inv else inv[inv$kind == "pair"]
  if (nrow(sel) == 0) return(NULL)
  arms <- rbindlist(list(
    sel[, .(row, support, x = to_kb(arm1_start - locus_start),
            xend = to_kb(arm1_end - locus_start))],
    sel[, .(row, support, x = to_kb(arm2_start - locus_start),
            xend = to_kb(arm2_end - locus_start))]
  ))
  p <- ggplot() +
    locus_edges(locus_len) +
    geom_segment(data = sel,
                 aes(x = to_kb(rel_start), xend = to_kb(rel_end),
                     y = row, yend = row, colour = support),
                 linewidth = 0.2, alpha = 0.5) +
    geom_segment(data = arms,
                 aes(x = x, xend = xend, y = row, yend = row, colour = support),
                 linewidth = 1.2, lineend = "butt") +
    support_scale(sel$support, guide = "none") +
    scale_y_reverse(expand = expansion(mult = 0.04)) +
    labs(y = "inverted pairs",
         subtitle = sprintf("%d pairs, %d with both arms in one read (%.0f%%), %d chained",
                            nrow(sel), sum(sel$support == "read"),
                            100 * mean(sel$support == "read"),
                            sum(sel$support == "chain"))) +
    base_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank())
  clip_x(p, xlim)
}

# Self-alignment dot plot. Forward hits lie along the main diagonal, inverted
# hits run against it, so a palindrome shows up as an X.
#
# The two sorts of inverted hit are drawn apart, because they answer different
# questions. An inverted-repeat *pair* is two arms elsewhere in the locus, and
# there are hundreds of them: that is the repeat lattice filling the square, and
# it stays pale. A *diagonal* inversion is a segment that is its own reverse
# complement, so its streak crosses the main diagonal -- these are the
# manuscript's inversions, and the handful no read spans is drawn heaviest and
# labelled with its length.
dotplot_panel <- function(aln, xlim, locus_len, label_big = TRUE) {
  if (nrow(aln) == 0) {
    p <- ggplot() +
      annotate("text", x = mean(xlim), y = mean(xlim), size = 3, colour = "grey40",
               label = sprintf("no self-alignments (>= %d bp)", MINLEN)) +
      labs(y = "self-alignment (kb)") + base_theme
    return(p + coord_cartesian(xlim = xlim, ylim = xlim, expand = FALSE))
  }
  aln <- aln[length >= DOT_MINLEN]
  aln <- aln[, `:=`(x1k = to_kb(x1), x2k = to_kb(x2),
                    y1k = to_kb(y1), y2k = to_kb(y2))]
  fwd       <- aln[inverted == FALSE]
  pairs     <- aln[inverted == TRUE & kind == "pair"]
  diag_read <- aln[inverted == TRUE & kind == "diagonal" & support == "read"]
  inv_chain <- aln[inverted == TRUE & kind == "diagonal" & support == "chain"]
  inv_none  <- aln[inverted == TRUE & kind == "diagonal" & support == "none"]

  # drawn back to front, so the long inversions sit on top of the repeat
  # lattice rather than being buried in it
  p <- ggplot() +
    geom_abline(slope = 1, intercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_segment(data = fwd, aes(x = x1k, xend = x2k, y = y1k, yend = y2k,
                                 colour = "forward"), linewidth = 0.25) +
    geom_segment(data = pairs, aes(x = x1k, xend = x2k, y = y1k, yend = y2k,
                                   colour = "pair"), linewidth = 0.3) +
    geom_segment(data = diag_read, aes(x = x1k, xend = x2k, y = y1k, yend = y2k,
                                       colour = "read"), linewidth = 0.7) +
    geom_segment(data = inv_chain, aes(x = x1k, xend = x2k, y = y1k, yend = y2k,
                                       colour = "chain"), linewidth = 1.2) +
    geom_segment(data = inv_none, aes(x = x1k, xend = x2k, y = y1k, yend = y2k,
                                      colour = "none"), linewidth = 1.2) +
    dot_scale(c(if (nrow(fwd)) "forward", if (nrow(pairs)) "pair",
                if (nrow(diag_read)) "read", if (nrow(inv_chain)) "chain",
                if (nrow(inv_none)) "none")) +
    labs(y = "self-alignment (kb)",
         subtitle = sprintf("%d hits >= %d bp: %d forward, %d repeat pairs, %d inversions (%d chained, %d unsupported)",
                            nrow(aln), DOT_MINLEN, nrow(fwd), nrow(pairs),
                            nrow(diag_read) + nrow(inv_chain) + nrow(inv_none),
                            nrow(inv_chain), nrow(inv_none)))

  # label the long inversions; each is one antidiagonal streak, and the label
  # sits at its midpoint
  labelled <- rbind(inv_chain, inv_none)
  if (label_big && nrow(labelled) > 0) {
    big <- labelled[abs(x2 - x1) >= BIG_INV]
    # longest first, one label per streak
    big <- big[order(-abs(big$x2 - big$x1))][seq_len(min(.N, 8))]
    if (nrow(big) > 0) {
      big <- big[, `:=`(mx = (x1k + x2k) / 2, my = (y1k + y2k) / 2,
                        lab = sprintf("%.0f kb", abs(x2 - x1) / 1000))]
      p <- p +
        ggrepel::geom_text_repel(
          data = big, aes(x = mx, y = my, label = lab),
          size = 2.7, colour = CHAINED, segment.colour = "grey45",
          segment.size = 0.3, min.segment.length = 0, box.padding = 0.6,
          point.padding = 0.3, max.overlaps = Inf, seed = 1,
          bg.colour = "white", bg.r = 0.12)
    }
  }

  p + base_theme +
    theme(axis.title.x = element_blank(),
          axis.text.y = element_text(size = 8), axis.ticks.y = element_line(),
          axis.line.y = element_line(),
          legend.position = "right", legend.key.height = unit(10, "pt")) +
    # not coord_fixed: a fixed aspect would stop patchwork lining this panel's
    # x axis up with the reads below it. Set the figure height to taste instead.
    coord_cartesian(xlim = xlim, ylim = xlim, expand = FALSE)
}

genes_panel <- function(genes, xlim, locus, locus_len) {
  genes <- genes[, `:=`(x = to_kb(rel_start), xend = to_kb(rel_end),
                        y = ifelse(strand == "+", 0.15, -0.15),
                        yend = ifelse(strand == "+", 0.85, -0.85))]
  p <- ggplot(genes) +
    locus_edges(locus_len) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_segment(aes(x = x, xend = x, y = y, yend = yend, colour = strand),
                 linewidth = 0.6) +
    scale_colour_manual(values = c("+" = "grey15", "-" = "#b0b0b0"),
                        labels = c("+" = "+ strand", "-" = "- strand"),
                        name = NULL) +
    scale_y_continuous(limits = c(-1, 1), breaks = NULL) +
    labs(y = "V genes", x = sprintf("position in %s locus (kb)", locus),
         subtitle = sprintf("%d V genes, %d on the minus strand",
                            nrow(genes), sum(genes$strand == "-"))) +
    base_theme +
    theme(axis.title.x = element_text(size = 9),
          axis.text.x = element_text(size = 8),
          axis.ticks.x = element_line(), axis.line.x = element_line(),
          axis.text.y = element_blank(), axis.line.y = element_blank(),
          legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.key.height = unit(6, "pt"))
  clip_x(p, xlim)
}

# ---- one locus ------------------------------------------------------------

# `heights` forces the panel heights instead of deriving them from the track
# sizes; the IGH-vs-IGL figure passes one vector to both columns so their panels
# line up across the page.
locus_figure <- function(haplotype, locus, heights = NULL) {
  reads <- track(haplotype, locus, "reads")
  cov   <- track(haplotype, locus, "coverage")
  inv   <- track(haplotype, locus, "inversions")
  genes <- track(haplotype, locus, "genes")

  locus_len <- reads$locus_end[1] - reads$locus_start[1]
  # the window the extract script fetched: the locus plus its flanks. A read
  # running past it is clipped rather than dropped.
  xlim <- to_kb(c(reads$win_start[1], reads$win_end[1]) - reads$locus_start[1])

  title <- sprintf("%s  %s  (%s, %.1f kb)", haplotype, locus,
                   reads$contig[1], locus_len / 1000)

  # panel heights follow how many packing rows each track needs, so an empty
  # inversion track does not leave a hole the size of the reads track
  n_inv_rows <- if (nrow(inv) == 0) 0 else
    max(c(-1, inv[inv$kind == "diagonal"]$row)) + 1
  inv_height <- if (n_inv_rows == 0) 0.5 else
    max(1, min(3, n_inv_rows / (max(reads$row) + 1) * 3.5))

  panels <- list(
    coverage_panel(cov, xlim, locus, locus_len) + labs(title = title),
    reads_panel(reads, xlim, locus_len),
    inversion_panel(inv, xlim, locus_len, "diagonal", "inversions")
  )
  h <- c(0.8, 3, inv_height)
  if (SHOW_PAIRS) {
    p <- pairs_panel(inv, xlim, locus_len)
    if (!is.null(p)) { panels <- c(panels, list(p)); h <- c(h, 2) }
  }
  panels <- c(panels, list(genes_panel(genes, xlim, locus, locus_len)))
  h <- c(h, 0.9)

  wrap_plots(panels, ncol = 1, heights = if (is.null(heights)) h else heights)
}


# ---- dot plot over the reads ------------------------------------------------
# Same x axis top to bottom: a streak on the dot plot sits directly above the
# reads that do or do not cross it.

dotplot_figure <- function(haplotype, locus) {
  reads <- track(haplotype, locus, "reads")
  inv   <- track(haplotype, locus, "inversions")
  aln   <- track(haplotype, locus, "alignment")

  locus_len <- reads$locus_end[1] - reads$locus_start[1]
  xlim <- to_kb(c(reads$win_start[1], reads$win_end[1]) - reads$locus_start[1])

  title <- sprintf("%s  %s  (%s, %.1f kb)", haplotype, locus,
                   reads$contig[1], locus_len / 1000)

  wrap_plots(
    list(dotplot_panel(aln, xlim, locus_len) + labs(title = title),
         inversion_panel(inv, xlim, locus_len, "diagonal", "inversions"),
         reads_panel(reads, xlim, locus_len) +
           labs(x = sprintf("position in %s locus (kb)", locus)) +
           theme(axis.title.x = element_text(size = 9),
                 axis.text.x = element_text(size = 8),
                 axis.ticks.x = element_line(), axis.line.x = element_line())),
    ncol = 1, heights = c(4.5, 1.6, 2.4))
}


# ---- support vs inversion length -----------------------------------------
# The quantitative version of the same claim: spanning support falls away only
# once an inversion is longer than the reads.

support_vs_length <- function(samples) {
  d <- rbindlist(lapply(seq_len(nrow(samples)), function(i) {
    inv <- track(samples$haplotype[i], samples$locus[i], "inversions")
    if (nrow(inv) == 0) return(NULL)
    inv[kind == "diagonal",
        .(haplotype = samples$haplotype[i], locus = samples$locus[i],
          span_len, n_reads_span, chain_depth, support)]
  }))
  if (nrow(d) == 0) return(NULL)
  reads <- track(samples$haplotype[1], samples$locus[1], "reads")
  ggplot(d, aes(span_len / 1000, n_reads_span)) +
    geom_vline(xintercept = max(reads$aln_len) / 1000, linetype = 2,
               colour = "grey50") +
    annotate("text", x = max(reads$aln_len) / 1000, y = Inf, hjust = -0.05,
             vjust = 1.5, size = 2.8, colour = "grey40",
             label = "longest read") +
    geom_point(aes(y = chain_depth), colour = CHAINED, shape = 4,
               size = 1.6, alpha = 0.55) +
    geom_point(aes(colour = support), size = 1.8, alpha = 0.85) +
    support_scale(d$support) +
    labs(x = "inversion length (kb)",
         y = "reads supporting it",
         subtitle = paste("dots: reads covering the inversion end to end\n",
                          "crosses: weakest anchored depth of the read chain,",
                          "which does not fall away with length")) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom",
          plot.subtitle = element_text(size = 8, colour = "grey30"))
}


# ---- build and save ------------------------------------------------------

figs <- list()
for (i in seq_len(nrow(SAMPLES))) {
  hap <- SAMPLES$haplotype[i]; loc <- SAMPLES$locus[i]
  key <- paste(hap, loc, sep = "_")
  figs[[key]] <- locus_figure(hap, loc)
  ggsave(file.path(FIG_DIR, sprintf("read_support_%s.svg", key)),
         figs[[key]], width = 9, height = 8.5)
  ggsave(file.path(FIG_DIR, sprintf("read_support_%s.png", key)),
         figs[[key]], width = 9, height = 8.5, dpi = 150)
}

# IGH next to IGL -- the contrast panel. Both columns are rebuilt on one height
# vector so the four tracks line up across the page.
PAIR_HEIGHTS <- c(0.8, 3, 2.2, 0.9)
if (all(c("bAgePho2_pri_IGH", "bAgePho2_pri_IGL") %in% names(figs))) {
  pair_fig <- locus_figure("bAgePho2_pri", "IGH", heights = PAIR_HEIGHTS) |
              locus_figure("bAgePho2_pri", "IGL", heights = PAIR_HEIGHTS)
  ggsave(file.path(FIG_DIR, "read_support_bAgePho2_pri_IGH_IGL.svg"),
         pair_fig, width = 15, height = 8.5)
  ggsave(file.path(FIG_DIR, "read_support_bAgePho2_pri_IGH_IGL.png"),
         pair_fig, width = 15, height = 8.5, dpi = 150)
}

for (i in seq_len(nrow(SAMPLES))) {
  hap <- SAMPLES$haplotype[i]; loc <- SAMPLES$locus[i]
  key <- paste(hap, loc, sep = "_")
  dp <- dotplot_figure(hap, loc)
  ggsave(file.path(FIG_DIR, sprintf("dotplot_%s.svg", key)), dp,
         width = 8, height = 10)
  ggsave(file.path(FIG_DIR, sprintf("dotplot_%s.png", key)), dp,
         width = 8, height = 10, dpi = 150)
}

svl <- support_vs_length(SAMPLES)
if (!is.null(svl)) {
  ggsave(file.path(FIG_DIR, "read_support_vs_inversion_length.svg"),
         svl, width = 6, height = 4.6)
  ggsave(file.path(FIG_DIR, "read_support_vs_inversion_length.png"),
         svl, width = 6, height = 4.6, dpi = 150)
}

cat("figures written to", FIG_DIR, "\n")
