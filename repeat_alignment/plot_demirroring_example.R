# What de-mirroring changed, shown on the bases.
#
# The IGH V caller writes nearly every gene twice, once per strand, as two
# calls offset by ~100-200 bp over the same DNA. Every number in the manuscript
# that counts V genes was therefore computed on roughly twice the real gene
# count, unevenly inflated (kept fraction 0.071-0.801 per haplotype). This
# figure is the evidence for that in one picture, for a reviewer who wants to
# see it rather than be told it.
#
#   A  a window of the chicken IGH V region, the calls as the caller writes
#      them above the genes that survive de-mirroring below. The overlapping
#      pairs are the artefact; the lone calls are genes called once.
#   B  one mirrored pair to scale, then both calls translated. Only one of the
#      two reads as an immunoglobulin V framework.
#   C  a second pair, where the surviving call is on the OTHER strand -- so the
#      artefact is not a constant offset that would cancel out of a ratio.
#
# Tables come from
#   python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
#     -g $INPUT_DIR/gene_list-igl_h3_n7.csv --locus IGH \
#     --examples Landfowl/White_Leghorn_Layer_Chicken/bGalGal1_pri
# which picks the pairs; --example-positions overrides the choice.
#
# Sourced interactively in RStudio; the figure lands straight in the December
# manuscript's extended figures,
# figures/manuscript_december/extended_figures/.

library(data.table)
library(ggplot2)
library(patchwork)

# ---- edit these ----
INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"

ORDER     <- "Landfowl"
SPECIES   <- "White_Leghorn_Layer_Chicken"
HAPLOTYPE <- "bGalGal1_pri"
LOCUS     <- "IGH"
TITLE     <- "Chicken IGH (White Leghorn, bGalGal1_pri)"

# Panel A's window, in locus bp. Wide enough to hold several mirrored pairs
# and a couple of lone calls for contrast, narrow enough that a 105 bp offset
# is still visible -- at 5 kb across this width one base is about 0.3 px, so a
# pair's overlap reads as an overlap rather than as one thick box.
WINDOW    <- c(130200, 135400)

# The footnote's dataset-wide numbers are read from the scan of the SAME gene
# list this figure's tables came from, restricted to the manuscript set, so the
# figure cannot quote a number from a different run.
SCAN_TSV  <- file.path(INPUT_DIR, "strand_mirroring_h3n7.tsv")
SET_TABLE <- file.path(INPUT_DIR, "IGH_VGP_table_v2_demirrored.tsv")

OUT_NAME  <- "demirroring_example"
WIDTH_IN  <- 14.72     # plot_repeat_alignment.R's width, so the two match
HEIGHT_IN <- 7.6
PNG_PX    <- 1472      # exact pixel width of the PNG; the SVG is vector
# --------------------

# An extended figure of the December manuscript, so it goes straight there,
# beside the one plot_repeat_alignment.R writes.
FIG_DIR <- file.path(REPO_DIR, "figures", "manuscript_december", "extended_figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# A call that survives is drawn black, as the de-mirrored gene tracks are, and
# one that is dropped grey. Colour is kept for the two things a reader has to
# find in a wall of letters: the framework motifs and the stop codons. The red
# is the same red plot_repeat_alignment.R marks mismatches with.
KEEP_COL <- "#1A1A1A"
DROP_COL <- "#A8A8A8"
RAW_COL  <- "#6E6E6E"    # a raw call, before anything is known about it
STOP_COL <- "#C44536"
FR_COL   <- c(FR1 = "#7B5EA7", FR2 = "#C8669B", FR3 = "#D98A2B")
OV_COL   <- "#E8D9A0"    # the DNA both calls claim
RSS_COL  <- "#3F7F6F"

hap_dir <- file.path(INPUT_DIR, ORDER, SPECIES, HAPLOTYPE, "repeat_alignment")
calls <- fread(file.path(hap_dir, sprintf("%s_%s_demirror_calls.tsv",
                                          HAPLOTYPE, LOCUS)))
res   <- fread(file.path(hap_dir, sprintf("%s_%s_demirror_residues.tsv",
                                          HAPLOTYPE, LOCUS)))
stopifnot(nrow(calls) > 0, nrow(res) > 0)

# Panels B and C read left to right along the locus, so a reader following the
# brackets in A meets them in the order the figure presents them -- not in the
# order pick_examples() happened to rank them.
EX <- calls[is_example == TRUE,
            .(x1 = min(rel_start), x2 = max(rel_end)),
            by = position_id][order(x1)]
EX[, tag := LETTERS[seq_len(.N) + 1L]]

# ---------------------------------------------------------------- helpers ----

# One arrow per call: a rectangle with one end drawn to a point, so the panel
# says which way the call reads without a separate arrowhead layer that would
# drift away from the box at this aspect ratio.
arrows_of <- function(d, h = 0.30, tip_frac = 0.22, tip_max = Inf) {
  rbindlist(lapply(seq_len(nrow(d)), function(i) {
    r   <- d[i]
    tip <- min((r$x2 - r$x1) * tip_frac, tip_max)
    xs  <- if (r$strand == "+")
      c(r$x1, r$x2 - tip, r$x2, r$x2 - tip, r$x1) else
      c(r$x2, r$x1 + tip, r$x1, r$x1 + tip, r$x2)
    data.table(poly = i, px = xs,
               py = r$y + c(-h, -h, 0, h, h),
               fill = r$fill, colour = r$colour)
  }))
}

# The 3' end of a gene in locus coordinates -- where its RSS heptamer sits.
three_prime <- function(r) if (r$strand == "+") r$rel_end else r$rel_start

# ------------------------------------------------------------ panel A --------

panel_a <- function() {
  cw <- calls[rel_end > WINDOW[1] & rel_start < WINDOW[2]]
  stopifnot(nrow(cw) > 0)

  # four lanes: raw + / raw - above, surviving + / surviving - below
  Y_RAW <- c(`+` = 3.55, `-` = 2.75)
  Y_DEM <- c(`+` = 1.35, `-` = 0.55)
  raw <- cw[, .(x1 = rel_start, x2 = rel_end, strand,
                y = Y_RAW[strand], fill = RAW_COL, colour = RAW_COL)]
  dem <- cw[kept == TRUE, .(x1 = rel_start, x2 = rel_end,
                            strand = strand_locus,
                            y = Y_DEM[strand_locus],
                            fill = KEEP_COL, colour = KEEP_COL)]
  a_raw <- arrows_of(raw, tip_max = 120)
  a_dem <- arrows_of(dem, tip_max = 120)

  # the pairs, bracketed over the raw block: this is the artefact itself
  pairs <- cw[n_calls_at_position >= 2,
              .(x1 = min(rel_start), x2 = max(rel_end)), by = position_id]
  ex <- EX[position_id %in% cw$position_id]

  ggplot() +
    # the window of DNA each block is drawn over
    annotate("segment", x = WINDOW[1], xend = WINDOW[2],
             y = c(3.15, 0.95), yend = c(3.15, 0.95),
             colour = "grey75", linewidth = 0.35) +
    geom_rect(data = pairs, aes(xmin = x1, xmax = x2, ymin = 2.40, ymax = 3.90),
              fill = "grey90", colour = NA) +
    geom_polygon(data = a_raw, aes(px, py, group = poly, fill = I(fill),
                                   colour = I(colour)), linewidth = 0.2) +
    geom_polygon(data = a_dem, aes(px, py, group = poly, fill = I(fill),
                                   colour = I(colour)), linewidth = 0.2) +
    # which positions panels B and C show
    geom_segment(data = ex, aes(x = x1, xend = x2, y = 4.22, yend = 4.22),
                 colour = "grey20", linewidth = 0.5) +
    geom_text(data = ex, aes(x = (x1 + x2) / 2, y = 4.40, label = tag),
              fontface = "bold", size = 4.0, colour = "grey10") +
    annotate("text", x = WINDOW[1], y = 4.40, hjust = 0, size = 3.2,
             colour = "grey35",
             label = "shaded: one position, two calls — the mirrored pairs") +
    annotate("text", x = WINDOW[2], y = c(3.55, 2.75, 1.35, 0.55),
             label = c("+", "−", "+", "−"), hjust = -0.6,
             size = 3.4, colour = "grey30") +
    scale_x_continuous(
      name = sprintf("%s, locus position (kb)", calls$contig[1]),
      labels = function(x) sprintf("%.1f", x / 1000),
      expand = expansion(mult = c(0.004, 0.012))) +
    scale_y_continuous(
      breaks = c(3.15, 0.95),
      labels = c(sprintf("as called\n(%d calls)", nrow(raw)),
                 sprintf("de-mirrored\n(%d genes)", nrow(dem))),
      expand = expansion(add = c(0.35, 0.25))) +
    coord_cartesian(clip = "off") +
    labs(title = sprintf(
           "A   %s — %.1f–%.1f kb of the V region",
           TITLE, WINDOW[1] / 1000, WINDOW[2] / 1000),
         subtitle = sprintf(
           "whole contig: %d V calls collapse to %d positions, %d of them a gene — %.0f%% of the calls are mirrors",
           nrow(calls), uniqueN(calls$position_id), sum(calls$kept),
           100 * (1 - sum(calls$kept) / nrow(calls)))) +
    theme_classic(base_size = 11) +
    theme(axis.title.y = element_blank(),
          axis.line.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_text(colour = "grey10", lineheight = 1.05),
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9.5, colour = "grey35",
                                       margin = margin(b = 4)),
          plot.margin = margin(4, 26, 2, 4))
}

# --------------------------------------------------- one example: schematic ---

# The two calls to scale, with the DNA they both claim shaded between them.
# Arrowheads here are drawn with arrow() rather than as tapered polygons: a
# 300 bp call fills most of a 14 in panel, so a taper of any sensible length in
# bp comes out as a wedge several inches long and stops reading as an arrow.
schematic <- function(pid) {
  e <- calls[position_id == pid][order(-(strand == "+"))]
  stopifnot(nrow(e) == 2)
  ov <- c(max(e$rel_start), min(e$rel_end))
  x0 <- min(e$rel_start) - 60
  x1 <- max(e$rel_end) + 60
  e[, y := ifelse(strand == "+", 1.1, -0.1)]
  e[, fill := ifelse(kept, KEEP_COL, DROP_COL)]
  e[, five := ifelse(strand == "+", rel_start, rel_end)]
  e[, three := ifelse(strand == "+", rel_end, rel_start)]
  e[, inner := five + (three - five) * 0.055]

  frs <- function(g) {
    f <- sort(unique(res[gene_id == g & motif != "", motif]))
    if (!length(f)) "no V framework" else
      sprintf("V frameworks %s", paste(f, collapse = " + "))
  }
  # one line per call, not two: this sub-panel is about an inch tall, and two
  # stacked lines of 9 pt in it land on top of each other
  e[, lab := sprintf(
      "%s  \u00b7  %s strand  \u00b7  %d bp  \u00b7  %s      %s  \u00b7  %d stop codon%s  \u00b7  V-gene 12-mers %.2f as stored / %.2f reverse-complemented  \u00b7  %s",
      gene_id, ifelse(strand == "+", "+", "\u2212"), length,
      ifelse(kept, "KEPT", "dropped"),
      vapply(gene_id, frs, ""), n_stops, ifelse(n_stops == 1, "", "s"),
      hom_fwd, hom_rev,
      ifelse(is.na(Heptamer) | Heptamer == "", "no RSS",
             sprintf("RSS heptamer %s at its 3\u2032 end", Heptamer)))]
  e[, y_lab := ifelse(strand == "+", 1.95, -0.95)]
  rss <- e[!is.na(Heptamer) & Heptamer != ""]

  ggplot() +
    annotate("rect", xmin = ov[1], xmax = ov[2], ymin = -0.52, ymax = 1.52,
             fill = OV_COL, alpha = 0.55, colour = NA) +
    annotate("text", x = mean(ov), y = 0.5, size = 3.3, colour = "grey25",
             label = sprintf("%d bp of the same DNA, called twice",
                             ov[2] - ov[1])) +
    geom_rect(data = e, aes(xmin = rel_start, xmax = rel_end,
                            ymin = y - 0.26, ymax = y + 0.26,
                            fill = I(fill)), colour = NA) +
    geom_segment(data = e, aes(x = inner, xend = three, y = y, yend = y),
                 colour = "white", linewidth = 0.4,
                 arrow = arrow(length = unit(0.085, "in"), type = "open",
                               angle = 22)) +
    geom_text(data = e, aes(x = five, y = y, label = gene_id,
                            hjust = I(ifelse(strand == "+", 1.18, -0.18)),
                            colour = I(fill)), size = 3.0,
              fontface = "bold") +
    {if (nrow(rss)) geom_segment(
       data = rss, aes(x = three, xend = three, y = y - 0.36, yend = y + 0.36),
       colour = RSS_COL, linewidth = 0.8) else NULL} +
    geom_text(data = e, aes(x = x0, y = y_lab, label = lab,
                            colour = I(ifelse(kept, "grey10", "grey50"))),
              hjust = 0, size = 3.2) +
    scale_x_continuous(
      labels = function(x) format(round(x), big.mark = ","),
      breaks = sort(unique(c(e$rel_start, e$rel_end))),
      limits = c(x0, x1), expand = expansion(0)) +
    scale_y_continuous(limits = c(-1.30, 2.30), expand = expansion(0)) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 11) +
    theme(axis.title = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          axis.text.x = element_text(size = 8, colour = "grey40"),
          axis.line.x = element_line(colour = "grey70", linewidth = 0.3),
          axis.ticks.x = element_line(colour = "grey70", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 12,
                                    margin = margin(b = 7)),
          plot.margin = margin(2, 8, 0, 4))
}

# -------------------------------------------------- one example: residues -----

residues <- function(pid) {
  r <- res[position_id == pid]
  stopifnot(nrow(r) > 0)
  info <- calls[position_id == pid]
  # the + strand call on top, the same way round as the schematic above it --
  # ordering these by kept/dropped instead would put the two panels of one
  # example the other way up from each other half the time
  top <- info[strand == "+", gene_id]
  top <- if (length(top)) top[1] else info$gene_id[1]
  r[, row := ifelse(gene_id == top, 2L, 1L)]
  r[, col := fifelse(is_stop, STOP_COL,
                     fifelse(motif == "", "grey25", FR_COL[motif]))]
  r[, face := fifelse(is_stop | motif != "", "bold", "plain")]

  # a band behind each framework run, and its name over it
  runs <- r[motif != "", .(x1 = min(aa_index) - 0.5, x2 = max(aa_index) + 0.5,
                           row = row[1]), by = .(gene_id, motif)]
  labs <- info[, .(gene_id, lab = sprintf(
    "%s  %s\n%s", gene_id, ifelse(strand == "+", "+", "−"),
    ifelse(kept, "kept", "dropped")))]
  r <- merge(r, labs, by = "gene_id", sort = FALSE)
  ylabs <- r[, .(lab = lab[1]), by = row][order(row)]

  n <- max(r$aa_index)
  ggplot() +
    {if (nrow(runs)) geom_rect(
      data = runs, aes(xmin = x1, xmax = x2, ymin = row - 0.34,
                       ymax = row + 0.34, fill = I(FR_COL[motif])),
      alpha = 0.16, colour = NA) else NULL} +
    geom_text(data = r, aes(aa_index, row, label = residue, colour = I(col),
                            fontface = I(face)),
              size = 3.5, family = "mono") +
    {if (nrow(runs)) geom_text(
      data = runs, aes(x = (x1 + x2) / 2, y = row + 0.44, label = motif,
                       colour = I(FR_COL[motif])),
      size = 2.7, fontface = "bold") else NULL} +
    scale_x_continuous(
      breaks = c(1, seq(10, n, by = 10)),
      limits = c(0.0, n + 1.0), expand = expansion(0),
      name = "residue of the call's own translation, read 5'→3' in its own direction") +
    scale_y_continuous(breaks = ylabs$row, labels = ylabs$lab,
                       limits = c(0.45, 2.75), expand = expansion(0)) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 11) +
    theme(axis.title.y = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(colour = "grey10", size = 9,
                                     lineheight = 1.05, hjust = 0),
          axis.title.x = element_text(size = 8.5, colour = "grey45"),
          axis.text.x = element_text(size = 7.5, colour = "grey55"),
          axis.line.x = element_line(colour = "grey80", linewidth = 0.3),
          axis.ticks.x = element_line(colour = "grey80", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 12),
          plot.margin = margin(0, 26, 2, 4))
}

example_panel <- function(pid, tag) {
  info <- calls[position_id == pid]
  k <- info[kept == TRUE]
  title <- sprintf(
    "%s   Position %s: two calls, %s strand kept — only that one translates into a V framework",
    tag, pid, ifelse(k$strand == "+", "+", "−"))
  (schematic(pid) + labs(title = title) +
     theme(plot.title = element_text(face = "bold", size = 12))) /
    residues(pid) + plot_layout(heights = c(1.1, 1.15))
}


# ---------------------------------------------------------------- footnote ---

# FR1 is never marked in a chicken call, and a reader looking at LDESGG in the
# kept translation will want to know why. Say it here rather than widen the
# pattern: the pattern is what every de-mirroring decision in the manuscript
# was made with, and loosening it now would mean re-running all of it.
fr1_note <- paste(
  "FR1 is not marked above: the pattern the de-mirroring scores with is",
  "[LV]ESGG, and chicken's framework 1 reads LDESGG, so a chicken V call",
  "scores at most 2 of 3. The test is conservative, not wrong \u2014 the mirror",
  "of each pair scores 0, and the k-mer homology, which is what actually",
  "decides a pair, does not depend on translation at all.")

scan_note <- tryCatch({
  s <- fread(SCAN_TSV)[locus == LOCUS & is.na(error)]
  tab <- fread(SET_TABLE)
  s <- s[source %in% tab[, paste(Order, Species, Haplotype, sep = "/")]]
  per <- s[, .(k = sum(n_decided) / sum(n_calls)), by = source]$k
  sprintf(paste("Across the %d manuscript haplotypes, %s IGH V calls collapse",
                "to %s positions, %.0f%% of which carry two calls \u2014 and every",
                "one of those carries one on each strand. %.0f%% of calls",
                "survive overall, but per haplotype that runs %.0f%%\u2013%.0f%%",
                "(median %.0f%%), so the inflation is not a constant factor",
                "and does not cancel out of a count."),
          uniqueN(s$source), format(sum(s$n_calls), big.mark = ","),
          format(sum(s$n_positions), big.mark = ","),
          100 * sum(s$n_positions_multi) / sum(s$n_positions),
          100 * sum(s$n_decided) / sum(s$n_calls),
          100 * min(per), 100 * max(per), 100 * median(per))
}, error = function(e) NA_character_)

# hard-wrapped: a caption is one long string to ggplot, which will not break
# it, and at this size about 200 characters fit across the figure
CAPTION <- paste(vapply(na.omit(c(fr1_note, scan_note)),
                        function(s) paste(strwrap(s, width = 200),
                                          collapse = "\n"), ""),
                 collapse = "\n")

# ----------------------------------------------------------------- assemble ---

stopifnot(nrow(EX) >= 1)

fig <- panel_a() /
  wrap_elements(full = example_panel(EX$position_id[1], EX$tag[1])) /
  {if (nrow(EX) >= 2)
     wrap_elements(full = example_panel(EX$position_id[2], EX$tag[2]))
   else plot_spacer()} +
  plot_layout(heights = c(1.00, 1.15, 1.15)) +
  plot_annotation(caption = CAPTION,
                  theme = theme(plot.caption = element_text(
                    hjust = 0, size = 8.2, colour = "grey40",
                    lineheight = 1.25, margin = margin(t = 6)),
                    plot.margin = margin(2, 4, 4, 4)))

save_pair <- function(path_noext, plot, width, height, png_dpi) {
  ggsave(paste0(path_noext, ".png"), plot, width = width, height = height,
         units = "in", dpi = png_dpi, bg = "white", limitsize = FALSE)
  if (isTRUE(capabilities("cairo"))) {
    grDevices::svg(paste0(path_noext, ".svg"), width = width, height = height,
                   bg = "white")
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot)
  } else {
    ggsave(paste0(path_noext, ".svg"), plot, width = width, height = height,
           units = "in", bg = "white", limitsize = FALSE)
  }
  invisible(path_noext)
}

out <- file.path(FIG_DIR, sprintf("%s_%s_%s", HAPLOTYPE, LOCUS, OUT_NAME))
save_pair(out, fig, WIDTH_IN, HEIGHT_IN, PNG_PX / WIDTH_IN)
cat("wrote", paste0(out, c(".png", ".svg")), sep = "\n  ")
cat("\n")
