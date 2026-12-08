# Species tree overview -- the sampled birds as a bare phylogeny, drawn wide and
# short (the standard 1472 x 472 manuscript canvas) hanging downwards, with the
# clades the dataset is organised by named along the bottom and the five
# Figure 1C species picked out in colour.
#
# No traits, no bars: this is the "what is in the dataset" figure. Every other
# tree figure (mindir_tree.R, phylolm_tree.R) hangs data off the same topology.
#
# LABEL_MODES decides what the clades are called, and both versions are written
# in one run, the filename carrying the choice:
#
#   "informal"   the Order column of the VGP table -- the pipeline's own English
#                groups (Songbirds, Waterfowl, ...), which is what the directory
#                tree and every summary table are keyed on. Not Linnaean:
#                "MiscBirds" lumps 29 species across many orders and is not a
#                clade, so it is never labelled, and "Songbirds"/"Suboscines"
#                are two halves of Passeriformes.
#   "taxonomic"  TaxOrder from species_annotation_summary.tsv -- real Linnaean
#                orders (Passeriformes, Galliformes, ...). Covers every tip, so
#                nothing is dropped as a catch-all, but it leaves 18 singleton
#                orders unlabelled instead.
#
# Four things worth knowing about:
#
# ORIENTATION. Root at the top, branches growing downwards, tips along the
# bottom. ggtree only draws left-to-right, so the whole plot is built in tree
# coordinates (x = depth, y = tip index) and flipped once at the end with
# coord_flip() + scale_x_reverse(); scale_y_reverse() mirrors the tip axis so
# the figure reads Songbirds on the left to Landfowl on the right. Everything
# added before that flip is written the way ggtree thinks about it: "x" is
# depth (down the page after the flip) and "y" is the tip axis (across the page
# after the flip). geom_text is not rotated by coord_flip, so angle = 0 still
# comes out horizontal and readable.
#
# DOTTED LEADERS. The tree is not ultrametric -- terminal branches differ by
# four orders of magnitude (1.9e-05 to 0.149 substitutions/site), so the tips
# end at wildly different depths and the bottom edge of a plain cladogram is a
# ragged mess. Each tip gets a dotted leader from where its branch really ends
# down to a common baseline, so the tips line up and the clade bars have
# something straight to sit against. The dots are a ruler, not data: the solid
# part of each line is the branch length.
#
# HIGHLIGHTS. The five species in the Figure 1C panel, each given a shaded box
# over its terminal branch and its leader drawn in the same colour. The box is
# prepended to the layer list rather than added, so it sits behind the tree and
# the black branch still reads on top of it. The coloured leader is what makes
# the species findable at a glance -- a terminal branch alone is a few pixels
# on a 121-tip tree.
#
# STACKED LABELS. 121 tips across 1472 px is ~12 px per tip, so a two-species
# bar is 24 px wide while the word above it ("Cormorants", "Strigiformes") is
# three times that. Labels are laid out greedily left to right onto as many
# rows as it takes, a new row being used only when a label would run into its
# neighbour, and any label below the first row gets a leader back up to its
# bar. Widths are estimated from the character count rather than measured,
# which is close enough at these sizes but will need revisiting if the font or
# the canvas changes a lot. Leaders stay vertical: the tip axis is padded by
# however much the outermost labels overhang the tree ("Struthioniformes" is
# wider than the three tips it names), and labels are drawn on an opaque patch
# so a leader passing a label on its way down is masked rather than running
# through the word.
#
# Every group that gets a label is checked for monophyly first -- a
# non-monophyletic one would silently draw a bar over species that do not
# belong to it. All 13 informal and all 14 Linnaean groups of 2+ species pass.
#
# Figures are exported by hand for the manuscript -- save_fig is for unattended
# reproduction, not final artwork.

library(data.table)
library(ape)
library(ggplot2)
library(ggtree)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# ---- switch these ----
# Which species the tree is pruned to. VGP_TABLE is the active dataset: 121
# tips once de-mirroring drops Melopsittacus undulatus and Lathamus discolor
# below the NumV > 2 cut. The pre-de-mirroring v2 table is the manuscript's
# "123-tip tree" and is one line away.
SPECIES_TABLE <- VGP_TABLE                                       # 121 tips
# SPECIES_TABLE <- file.path(INPUT_DIR, "IGH_VGP_table_v2.tsv")  # 123 tips
TREE_SOURCE   <- TREE_FILE
TAXONOMY_FILE <- file.path(INPUT_DIR, "species_annotation_summary.tsv")

LABEL_MODES <- c("informal", "taxonomic")
MIN_SPECIES <- 2          # smallest group that gets a label; 1 has no MRCA
DROP_GROUPS <- "MiscBirds"

# Figure 1C species, keyed on tree tip. Note the ostrich tip is the subspecies
# name -- Struthio_camelus on its own is not in this tree.
HIGHLIGHT <- c(
  Haemorhous_mexicanus       = "#4767A6FC",   # House Finch
  Strix_aluco                = "#4D78CDFC",   # Tawny Owl
  Pluvialis_apricaria        = "#4D98CDFC",   # European Golden Plover
  Gallus_gallus              = "#8FC3EEFC",   # White Leghorn Chicken
  Struthio_camelus_australis = "#9FEAF7FC"    # Common Ostrich
)
# ----------------------

BRANCH_LW   <- 0.55       # tree branches
HILITE_W    <- 0.46       # half-width of a highlight box, in tips
LEADER_GAP  <- 0.004      # gap between a branch end and its leader, as a fraction of depth
LABEL_SIZE  <- 4.4        # label text size (mm)

# A little taller than the 1472 x 472 standard canvas. The tip axis is fixed by the 121
# species, but the depth axis is where the nodes pile up, so the extra height
# is what unpicks the crowded parts of the backbone.
FIG_H       <- 500
MARGIN_PX   <- 12         # plot.margin, top + bottom

# Everything below the tips is measured in pixels and converted to data units,
# because the text is: as a fraction of tree depth the gap between label rows
# would grow with the number of rows, so the three-row taxonomic version would
# reserve more space than it uses and leave a dead band at the bottom.
TOP_PX      <- 10         # sliver above the root
BAR_PX      <- 14         # tips -> clade bar
GAP_PX      <- 11         # clade bar -> first label row
ROW_PX      <- 27         # step down to each further label row
TEXT_PX     <- 21         # height of a label, for the bottom margin

stopifnot(file.exists(SPECIES_TABLE), file.exists(TREE_SOURCE))

tree <- read.tree(TREE_SOURCE)
vgp  <- fread(SPECIES_TABLE)
vgp[, tip := gsub(" ", "_", LatinName)]
sp <- unique(vgp[, .(tip, LatinName, Order)])
sp <- sp[tip %in% tree$tip.label]

tree <- keep.tip(tree, sp$tip)
message(sprintf("[species_tree] %d tips from %s", Ntip(tree), basename(SPECIES_TABLE)))

taxonomy <- unique(fread(TAXONOMY_FILE)[, .(LatinName, TaxOrder)])
sp <- merge(sp, taxonomy, by = "LatinName", all.x = TRUE, sort = FALSE)
if (anyNA(sp$TaxOrder))
  warning(sprintf("[species_tree] %d tip(s) have no TaxOrder", sum(is.na(sp$TaxOrder))))

missing_hl <- setdiff(names(HIGHLIGHT), tree$tip.label)
if (length(missing_hl))
  warning("[species_tree] highlight tip(s) not on this tree: ",
          paste(missing_hl, collapse = ", "))


build_tree <- function(mode) {
  sp[, group := if (mode == "taxonomic") TaxOrder else Order]
  keep <- sp[!is.na(group) & !(mode == "informal" & group %in% DROP_GROUPS)]
  counts <- keep[, .N, by = group][N >= MIN_SPECIES][order(-N)]

  labelled <- counts$group[vapply(counts$group, function(g) {
    tips <- keep[group == g, tip]
    ok <- is.monophyletic(tree, tips)
    if (!ok) warning(sprintf("[species_tree/%s] %s is not monophyletic (%d species) -- not labelled",
                             mode, g, length(tips)))
    ok
  }, logical(1))]
  message(sprintf("[species_tree/%s] labelling %d of %d groups", mode,
                  length(labelled), nrow(counts)))

  p <- ggtree(tree, size = BRANCH_LW, colour = "grey15", ladderize = TRUE)

  d      <- as.data.table(p$data)
  tip_df <- d[isTip == TRUE]
  x_max  <- max(tip_df$x)
  depth  <- x_max - min(d$x)

  # ---- group spans, from the plotted tip positions (ladderize reorders) ----
  span <- tip_df[keep, on = .(label = tip)][
    group %in% labelled, .(y_lo = min(y), y_hi = max(y)), by = .(group)]
  span[, mid := (y_lo + y_hi) / 2]
  setorder(span, mid)

  # ---- lay the labels out onto as many rows as they need ----
  # Label half-widths in tip units, and the padding the outermost labels need
  # to overhang the tree. The two depend on each other -- padding the axis
  # makes every tip narrower, which makes the labels wider in tip units -- so
  # solve it by iterating a few times. Both ends get the larger padding, which
  # wastes a little space but does not depend on which end of a reversed scale
  # ggplot calls "lower".
  char_px <- LABEL_SIZE * 2.845 * (96 / 72) * 0.5      # mm -> pt -> px, per char
  pad <- 1.2
  for (.i in 1:5) {
    px_per_tip <- FIG_WIDTH_PX / (Ntip(tree) + 2 * pad)
    span[, half_w := nchar(group) * char_px / 2 / px_per_tip]
    pad <- max(1.2,
               max(span$half_w - (span$mid - 1)) + 1.0,
               max(span$half_w - (Ntip(tree) - span$mid)) + 1.0)
  }

  row <- integer(nrow(span))
  row_end <- numeric(0)
  for (i in seq_len(nrow(span))) {
    r <- which(row_end < span$mid[i] - span$half_w[i] - 0.5)[1]
    if (is.na(r)) { row_end <- c(row_end, -Inf); r <- length(row_end) }
    row_end[r] <- span$mid[i] + span$half_w[i]
    row[i] <- r
  }
  span[, row := row]
  n_rows <- max(span$row)

  # Depth axis: the tree gets whatever is left once the bars and the label
  # rows have taken their pixels, and u converts pixels to data units.
  reserve_px <- BAR_PX + GAP_PX + (n_rows - 1L) * ROW_PX + TEXT_PX
  depth_px   <- FIG_H - MARGIN_PX - TOP_PX - reserve_px
  u          <- depth / depth_px
  x_bar      <- x_max + BAR_PX * u
  span[, lab_x := x_bar + (GAP_PX + (row - 1L) * ROW_PX) * u]

  if (n_rows > 1)
    message(sprintf("[species_tree/%s] %d label row(s); below the first: %s", mode, n_rows,
                    paste(span$group[span$row > 1L], collapse = ", ")))

  # ---- highlights: terminal branch + leader, per species ----
  hl <- d[label %in% names(HIGHLIGHT)]
  hl[, colour := HIGHLIGHT[label]]
  hl[, x_parent := d$x[match(parent, d$node)]]
  hl_box <- geom_rect(data = hl, inherit.aes = FALSE,
                      aes(xmin = x_parent, xmax = x,
                          ymin = y - HILITE_W, ymax = y + HILITE_W,
                          fill = I(colour)), colour = NA)

  # Dotted leaders down to the common baseline, drawn only where there is a gap
  # to fill so the deepest tips do not get a single dot stuck on the end.
  leaders <- tip_df[x + LEADER_GAP * depth < x_max]
  leaders[, colour := HIGHLIGHT[label]]

  p <- p +
    geom_segment(data = leaders[is.na(colour)],
                 aes(x = x + LEADER_GAP * depth, xend = x_max, y = y, yend = y),
                 linetype = "16", linewidth = 0.28, colour = "grey58") +
    geom_segment(data = leaders[!is.na(colour)],
                 aes(x = x + LEADER_GAP * depth, xend = x_max, y = y, yend = y,
                     colour = I(colour)),
                 linetype = "13", linewidth = 0.9) +
    geom_segment(data = span,
                 aes(x = x_bar, xend = x_bar, y = y_lo - 0.4, yend = y_hi + 0.4),
                 linewidth = 0.8, colour = "grey25", lineend = "butt") +
    geom_segment(data = span[row > 1L],
                 aes(x = x_bar, xend = lab_x - 3 * u, y = mid, yend = mid),
                 linewidth = 0.2, colour = "grey55") +
    geom_label(data = span,
               aes(x = lab_x, y = mid, label = group),
               size = LABEL_SIZE, colour = "grey10", hjust = 0.5, vjust = 1,
               fill = "white", label.size = 0, label.r = unit(0, "pt"),
               label.padding = unit(0.25, "mm")) +
    # Room below the tips for the bars and however many label rows there are,
    # and a sliver above the root so the first branch is not clipped.
    # The depth axis is pinned by hand rather than expanded: the labels sit
    # outside the tree, so they are part of the data range, and an expansion
    # multiplier would be taken off a range that already includes them and
    # leave a dead band at the bottom.
    scale_x_reverse(expand = expansion(0)) +
    scale_y_reverse(expand = expansion(add = pad)) +
    coord_flip(clip = "off",
               xlim = c(min(d$x) - TOP_PX * u, x_max + reserve_px * u)) +
    theme(plot.margin = margin(4, 4, 8, 4))

  p$layers <- c(hl_box, p$layers)
  p
}

for (mode in LABEL_MODES) {
  save_fig(sprintf("species_tree_%s.svg", mode), build_tree(mode),
           width = FIG_WIDTH_PX, height = FIG_H)
}
