# MinDir figure -- fraction of V genes on the majority strand, per species and
# locus, mapped onto the bird phylogeny.
#
# GENE_LIST selects which gene table MinDir is computed from:
#   "current"     gene_list.csv            -- 82,451 rows (2026-08-06)
#   "legacy"      gene_list-igl_h3_n7.csv  -- 56,463 rows (2026-05-07), what the
#                 manuscript figure was made from
#   "demirrored"  strand_mirroring_all_genes.csv -- 50,959 rows, "current" with
#                 the gene caller's strand mirroring removed
#   "legacy_demirrored"  strand_mirroring_h3n7_genes.csv -- "legacy" with the
#                 mirroring removed. This is the like-for-like comparison with
#                 the manuscript figure: same calls, same IGL RSS thresholds,
#                 mirrors collapsed and nothing else changed.
# See repeat_alignment/README.md and scan_strand_mirroring.py for the method.
# Identical headers (the de-mirrored tables add StrandSource), so all four are
# drop-in interchangeable. Figure filenames carry the choice so they can be
# compared side by side.
#
# WHY "demirrored" EXISTS. In IGH the caller writes nearly every V gene twice,
# once per strand: 62.7% of IGH gene positions are built from two calls, and
# every one of those carries one '+' and one '-'. MinDir is a majority-strand
# fraction, so counting both halves of every gene pins it against its own 0.5
# floor -- across the 127 manuscript species IGH MinDir on raw calls spans only
# 0.500-0.613. The effect is IGH-specific: IGL is 1.8% mirrored and the TR loci
# are not mirrored at all, so the IGL panel barely moves.
#
# Figures are exported by hand for the manuscript -- the save_fig calls are for
# unattended reproduction, not final artwork.

library(data.table)
library(dplyr)
library(ggplot2)
library(ape)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(viridis)
library(tidyr)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# ---- switch this line ----
# "legacy_demirrored" is the revision setting -- the manuscript's own gene list
# with the mirroring removed. "legacy" reproduces the submitted figure.
GENE_LIST <- "legacy_demirrored"   # "legacy" (manuscript), "current",
                                   # "demirrored", "legacy_demirrored"
# --------------------------

GENE_LIST_FILE <- switch(GENE_LIST,
  legacy            = file.path(INPUT_DIR, "gene_list-igl_h3_n7.csv"),
  current           = file.path(INPUT_DIR, "gene_list.csv"),
  demirrored        = file.path(INPUT_DIR, "strand_mirroring_all_genes.csv"),
  legacy_demirrored = file.path(INPUT_DIR, "strand_mirroring_h3n7_genes.csv"),
  stop("GENE_LIST must be 'legacy', 'current', 'demirrored' or ",
       "'legacy_demirrored', got: ", GENE_LIST))
if (!file.exists(GENE_LIST_FILE)) stop("Gene list not found: ", GENE_LIST_FILE)
message(sprintf("[mindir] gene list: %s (%s)", basename(GENE_LIST_FILE), GENE_LIST))

# ── Load data ──────────────────────────────────────────────────────────────────

# all_species_data <- fread("/local/storage/kav67/clean_birds/all_species_stats_pruned_12052025.csv")
# all_species_data$bird <- FALSE
# all_species_data[all_species_data$VertClass == "birds", ]$bird <- TRUE
# all_species_data <- all_species_data[all_species_data$IGH_AnnotationLevel < 2, ]
# all_species_data <- all_species_data[all_species_data$VertClass %in% c("reptiles", "mammals", "birds"), ]
# bird_only <- all_species_data[all_species_data$VertClass == "birds", ]

gene_list <- fread(GENE_LIST_FILE)
gene_list[, c("GrpOrder", "Species", "Haplotype") := tstrsplit(Source, "/", fixed = TRUE)]

main_strand_frac <- function(strands) {
  tbl <- table(strands)
  max(tbl) / sum(tbl)
}

# ── How MinDir is aggregated across contigs ──────────────────────────────────
# A haplotype's locus can be split over several contigs. MinDir is a per-contig
# strand fraction, so how those are combined matters more than it looks: a contig
# carrying ONE gene scores 1.0 by construction, and 40 of 904 contigs (4.4%) in
# gene_list.csv are exactly that. Under "mean" they count as much as a 200-gene
# locus. That is what pushed the Red-billed Tropicbird IGH from 0.50 to 0.83 --
# two scrap contigs of 2 and 1 genes outvoting its real 18-gene locus 2:1.
#
#   mean       unweighted mean over contigs (original behaviour, and what the
#              manuscript figure used)
#   weighted   mean over contigs weighted by gene count
#   pooled     pool every gene of a haplotype x locus, then take one fraction
#   min_genes  drop contigs with fewer than MIN_GENES genes, then unweighted mean
# "weighted" is the pipeline setting. The other three stay available for
# comparison -- switch, re-run, and the output filename records the choice -- but
# a normal pipeline run should always be weighted.
AGGREGATION <- "weighted"  # "mean" | "weighted" | "pooled" | "min_genes"
MIN_GENES   <- 5           # only used when AGGREGATION == "min_genes"

# Size of the numeric tick labels under the bar panels.
AXIS_TEXT_SIZE <- 4.0

# Butterfly bar panel: PWIDTH is the share of the tree's width the bars get,
# BAR_OFFSET the gap between the tree and the bars (the order labels live in it).
BUTTERFLY_PWIDTH <- 0.78
# Widening the bars eats into the gap the order labels sit in, so the offset has
# to grow with PWIDTH or the longest names (Phoenicopteriformes) get overrun.
BUTTERFLY_OFFSET <- 1.20

# "<- IGH | IGL ->" above the butterfly. The separator is pinned to x = 0 rather
# than centred in the string, so it lands on the join between the two loci
# whatever the glyph widths do -- see style_axis_title().
AXIS_TITLE_SIZE <- 4.6
# Gap between the "|" and each locus name, as a fraction of one MinDir unit, so
# it keeps its spacing if BUTTERFLY_PWIDTH changes.
AXIS_TITLE_GAP  <- 0.055

# Tip rows below the last bar to park the numeric tick labels on. ggtreeExtra
# hardcodes them at y = 0, where the top of each glyph lands inside the bottom
# bar -- the bar is drawn after, so it shears the digits off. One tip row is one
# y unit; a size-4.0 glyph is roughly 1.65 rows tall, so it has to clear the bar
# edge at y = 0.55 without dropping into the panel boundary below.
AXIS_TEXT_Y <- -1.15

# The panel is clipped (clip = "on") and expands only ~0.6 rows past the outermost
# point, which is less than half a glyph -- so text sitting at either end of the
# data gets sheared, whatever the font size. It bites at BOTH edges: the tick
# numbers at the bottom, and the "<- IGH | IGL ->" title at the top, which
# ggtreeExtra puts at y.range[2] * (1 + title.height), i.e. essentially on the
# ceiling. Push both panel limits out explicitly so the text renders whole.
PANEL_EXPAND <- 0.02
# Canvas room outside the panel once it has been extended.
BOTTOM_MARGIN_PT <- 20
TOP_MARGIN_PT    <- 10

# ── Clade labelling ──────────────────────────────────────────────────────────
# ORDER_LABELS picks which names are written beside the clades:
#   "taxonomic"  TaxOrder from species_annotation_summary.tsv -- Linnaean orders
#                (Galliformes, Anseriformes, Passeriformes, ...). Every species
#                gets one, so all 28 orders are labelled.
#   "informal"   the Order column of the VGP table -- the pipeline's own English
#                group names (Landfowl, Waterfowl, Songbirds, ...). These are NOT
#                taxonomic orders: "MiscBirds" lumps ~30 species across 20 orders
#                and so cannot be labelled at all, and "Songbirds"/"Suboscines"
#                are suborders of one order. Kept only to reproduce the submitted
#                figure.
# Reviewer asked for consistent naming, so "taxonomic" is the setting -- the
# figure and the manuscript text should both say Galliformes, not "landfowl".
ORDER_LABELS <- "taxonomic"   # "taxonomic" or "informal"
if (!ORDER_LABELS %in% c("taxonomic", "informal"))
  stop("ORDER_LABELS must be 'taxonomic' or 'informal', got: ", ORDER_LABELS)

# The two clades where IGL loses its orientation bias, each defined by taxonomy rather
# than by a hardcoded list of tips, so adding species cannot silently shrink a
# mark. Verified monophyletic and exclusive against the tree below.
#
#   Galliformes     Lagopus 0.533, Tetrao 0.544, Gallus 0.608 (and, off-tree,
#                   four Odontophoridae quails at 0.56-0.65) -- the whole order.
#   Daedalornithes  Aegothelidae + Apodiformes (treeswifts, swifts,
#                   hummingbirds): Hemiprocne 0.625, Aegotheles 0.633,
#                   Calypte 0.778 (and, off-tree, Common Swift 0.683, Tourmaline
#                   Sunangel 0.679, Allen's Hummingbird 0.750, Long-tailed
#                   Hermit 0.800).
#
# Daedalornithes (Sangster 2005, Zootaxa 799:1-6) is the crown clade
# Aegothelidae + Apodiformes -- NOT Strisores, and NOT Caprimulgiformes
# sensu stricto. The distinction is the whole point of the mark: the three
# other strisorean lineages in this dataset sit OUTSIDE Daedalornithes and
# keep their bias (Podargus strigoides 1.000, Caprimulgus europaeus 1.000,
# Nyctibius grandis 0.957), so marking "Strisores" would assert a loss in
# three species that do not show one. Branching order after Chen, White &
# Field 2019 (Diversity 11:143): Caprimulgidae, then
# (Steatornithidae + Nyctibiidae), then Podargidae, then Daedalornithes.
#
# Note that TaxOrder uses Caprimulgiformes in the broad (BirdLife/AVONET)
# sense, i.e. as a synonym of Strisores, which is why the order label reads
# Caprimulgiformes and Daedalornithes is drawn as a clade nested inside it.
MARK_COLOUR     <- "#D55E00"
MARK_LABEL      <- "IGL orientation bias lost"
CLADE_MARK_OFFSET <- 0.0115

per_contig <- gene_list %>%
  group_by(GrpOrder, Species, Haplotype, Locus, Contig) %>%
  summarise(MinDir = main_strand_frac(Strand), nGenes = n(), .groups = "drop")

per_haplotype <- switch(AGGREGATION,
  mean = per_contig %>%
    group_by(GrpOrder, Species, Haplotype, Locus) %>%
    summarise(MinDir = mean(MinDir), .groups = "drop"),

  weighted = per_contig %>%
    group_by(GrpOrder, Species, Haplotype, Locus) %>%
    summarise(MinDir = weighted.mean(MinDir, nGenes), .groups = "drop"),

  pooled = gene_list %>%
    group_by(GrpOrder, Species, Haplotype, Locus) %>%
    summarise(MinDir = main_strand_frac(Strand), .groups = "drop"),

  min_genes = per_contig %>%
    filter(nGenes >= MIN_GENES) %>%
    group_by(GrpOrder, Species, Haplotype, Locus) %>%
    summarise(MinDir = mean(MinDir), .groups = "drop"),

  stop("AGGREGATION must be one of mean/weighted/pooled/min_genes, got: ",
       AGGREGATION))

message(sprintf("[mindir] aggregation: %s%s | contigs %d -> haplotype x locus %d",
                AGGREGATION,
                if (AGGREGATION == "min_genes") sprintf(" (>=%d genes)", MIN_GENES) else "",
                nrow(per_contig), nrow(per_haplotype)))

bird_only <- per_haplotype %>%
  group_by(Species, Locus) %>%
  summarise(MinDir = mean(MinDir), .groups = "drop") %>%
  pivot_wider(names_from = Locus, values_from = MinDir, names_glue = "{Locus}_MinDir") %>%
  mutate(LatinName = gsub("_", " ", Species),
         latin_tree = tolower(Species)) %>%
  as.data.frame()

bird_tree_pruned <- read.tree(TREE_FILE)
tree_species <- gsub('.*"', '', bird_tree_pruned$tip.label)
tree_species <- gsub('"', '', tree_species)
bird_tree_pruned$species <- tolower(tree_species)

# Join Order and proper LatinName from VGP table
vgp_table <- fread(VGP_TABLE)
order_map  <- vgp_table %>%
  select(LatinName, Order,Species) %>%
  distinct() %>%
  mutate(latin_tree = tolower(gsub(" ", "_", Species)))

# Linnaean order + family, keyed on LatinName. species_annotation_summary.tsv
# covers all 123 tips of the v2 tree, so "taxonomic" labels leave no clade blank.
TAXONOMY_FILE <- file.path(INPUT_DIR, "species_annotation_summary.tsv")
if (!file.exists(TAXONOMY_FILE)) stop("Taxonomy table not found: ", TAXONOMY_FILE)
taxonomy_map <- fread(TAXONOMY_FILE) %>%
  select(LatinName, TaxOrder, Family) %>%
  distinct()

# ── Match to tree ──────────────────────────────────────────────────────────────

# Join on latin_tree (lowercase underscore) — also brings in proper LatinName
bird_only <- merge(as.data.frame(bird_only %>% select(!LatinName)),
                   order_map %>% select(latin_tree, Order, LatinName),
                   by = "latin_tree", all.x = TRUE)

idx      <- match(tree_species, gsub(" ","_",bird_only$LatinName))
tip_meta <- bird_only[idx, ]

keep         <- !is.na(tip_meta$LatinName)
tip_meta     <- tip_meta[keep, ]
tree_pruned  <- drop.tip(bird_tree_pruned, bird_tree_pruned$tip.label[!keep])

# Attach Linnaean order/family and choose which name the clade labels use.
# Assigned by match(), not merge(): tip_meta's row order has to stay aligned with
# tree_pruned$tip.label, because latin_map below pairs the two off positionally.
.tx <- match(tip_meta$LatinName, taxonomy_map$LatinName)
tip_meta$TaxOrder <- taxonomy_map$TaxOrder[.tx]
tip_meta$Family   <- taxonomy_map$Family[.tx]

if (ORDER_LABELS == "taxonomic") {
  tip_meta$OrderLabel <- tip_meta$TaxOrder
  n_missing <- sum(is.na(tip_meta$OrderLabel))
  if (n_missing > 0)
    warning(sprintf("[mindir] %d tip(s) have no TaxOrder and will go unlabelled: %s",
                    n_missing,
                    paste(tip_meta$LatinName[is.na(tip_meta$OrderLabel)], collapse = ", ")))
} else {
  # "MiscBirds" is a grab bag, not a clade -- it cannot carry a label.
  tip_meta$OrderLabel <- ifelse(tip_meta$Order == "MiscBirds", NA_character_,
                                tip_meta$Order)
}

# Rename tip labels to LatinName so geom_fruit can match on y = LatinName
latin_map              <- setNames(tip_meta$LatinName, tree_pruned$tip.label)
tree_pruned$tip.label  <- latin_map[tree_pruned$tip.label]

# ── Order MRCA nodes for highlighting ─────────────────────────────────────────

# Every order gets a label, singletons included -- the reviewer asked for the
# orders labelled, and under "taxonomic" 11 of the 28 orders on the tree are
# represented by a single species (Cariamiformes, Trogoniformes, Gaviiformes,
# ...). For those, the "clade" node is the tip itself.
clade_node <- function(tips) {
  t_in <- tips[tips %in% tree_pruned$tip.label]
  if (length(t_in) == 0) return(NA_integer_)
  if (length(t_in) == 1) return(match(t_in, tree_pruned$tip.label))
  getMRCA(tree_pruned, t_in)
}

order_nodes <- tip_meta %>%
  filter(!is.na(OrderLabel)) %>%
  group_by(OrderLabel) %>%
  summarise(tips = list(LatinName), n = n(), .groups = "drop") %>%
  mutate(node = sapply(tips, clade_node)) %>%
  filter(!is.na(node)) %>%
  rename(Order = OrderLabel)

# ── The two clades where IGL loses its orientation bias ─────────────────────

marked_members <- list(
  Galliformes    = tip_meta$LatinName[!is.na(tip_meta$TaxOrder) &
                                        tip_meta$TaxOrder == "Galliformes"],
  Daedalornithes = tip_meta$LatinName[!is.na(tip_meta$Family) &
                                        tip_meta$Family %in% c("Aegothelidae",
                                                               "Hemiprocnidae",
                                                               "Apodidae",
                                                               "Trochilidae")]
)

marked_nodes <- data.frame(
  Clade = names(marked_members),
  node  = sapply(marked_members, clade_node),
  Mark  = MARK_LABEL,
  # Galliformes is already written beside the clade by the order labels under
  # ORDER_LABELS == "taxonomic", so only the nested clade needs its own name.
  NeedsLabel = !names(marked_members) %in% order_nodes$Order,
  stringsAsFactors = FALSE,
  row.names = NULL
)

# A mark that spilled onto extra species, or missed some, would misstate the
# result, so check each clade is monophyletic AND exclusive before drawing it.
for (i in seq_len(nrow(marked_nodes))) {
  cl <- marked_nodes$Clade[i]
  nd <- marked_nodes$node[i]
  want <- marked_members[[cl]]
  if (is.na(nd)) stop("No node found for marked clade: ", cl)
  got <- if (nd <= length(tree_pruned$tip.label)) tree_pruned$tip.label[nd]
         else extract.clade(tree_pruned, nd)$tip.label
  if (!setequal(got, want))
    stop(sprintf(paste0("Marked clade %s is not exclusive on this tree.\n",
                        "  members: %s\n  clade contains: %s"),
                 cl, paste(sort(want), collapse = ", "),
                 paste(sort(got), collapse = ", ")))
  message(sprintf("[mindir] marked clade %-15s node %d | %d species | IGL MinDir %.3f-%.3f",
                  cl, nd, length(want),
                  min(tip_meta$IGL_MinDir[tip_meta$LatinName %in% want], na.rm = TRUE),
                  max(tip_meta$IGL_MinDir[tip_meta$LatinName %in% want], na.rm = TRUE)))
}

# Shared between the two-panel view and the butterfly: the highlight bands that
# mark the clades, plus a name for the one that is not an order in its own right.
add_clade_marks <- function(p) {
  p +
    geom_hilight(data = marked_nodes,
                 mapping = aes(node = node, fill = Mark),
                 alpha = 0.28, to.bottom = TRUE) +
    scale_fill_manual(name = NULL, values = setNames(MARK_COLOUR, MARK_LABEL)) +
    geom_cladelab(data = marked_nodes[marked_nodes$NeedsLabel, , drop = FALSE],
                  mapping = aes(node = node, label = Clade),
                  align = TRUE, offset = CLADE_MARK_OFFSET, fontsize = 2.5,
                  fontface = "bold", hjust = 0,
                  barcolour = MARK_COLOUR, textcolour = MARK_COLOUR)
}

# ── Base tree ─────────────────────────────────────────────────────────────────

p <- ggtree(tree_pruned, layout = "rectangular") +
  geom_tiplab(size = 1.8, fontface = "italic", offset = 0.001)

# No order highlighting: geom_cladelab below already writes the order beside the
# clade, so the colour band was redundant.

p <- p + geom_cladelab(
  data    = order_nodes,
  mapping = aes(node = node, label = Order),
  align   = TRUE,
  offset  = 0.002,
  fontsize = 2.5,
  hjust   = 0
)

p <- add_clade_marks(p)

# ── IGH_MinDir panel ──────────────────────────────────────────────────────────

p <- p + new_scale_fill()

p <- p + geom_fruit(
  data    = tip_meta,
  geom    = geom_bar,
  mapping = aes(y = LatinName, x = IGH_MinDir, fill = IGH_MinDir),
  stat    = "identity",
  orientation = "y",
  offset  = 0.15,
  pwidth  = 0.25,
  axis.params = list(axis = "x", text.size = AXIS_TEXT_SIZE, title = "IGH orientation bias",
                     title.size = 3, title.height = 0.02)
) +
# guide_colourbar(raster = FALSE) draws the legend bar as a column of solid
# rectangles instead of an embedded raster. The cairo SVG device renders a
# rasterised bar through <filter>/<feImage>/<mask>, which many viewers fall back
# on as a checkerboard.
  scale_fill_viridis_c(name = "IGH orientation bias", option = "D", na.value = "grey90",
                       direction = -1, limits = c(0.5, 1),
                       guide = guide_colourbar(raster = FALSE))

# ── IGL_MinDir panel ──────────────────────────────────────────────────────────

p <- p + new_scale_fill()

p <- p + geom_fruit(
  data    = tip_meta,
  geom    = geom_bar,
  mapping = aes(y = LatinName, x = IGL_MinDir, fill = IGL_MinDir),
  stat    = "identity",
  orientation = "y",
  offset  = 0.05,
  pwidth  = 0.25,
  axis.params = list(axis = "x", text.size = AXIS_TEXT_SIZE, title = "IGL orientation bias",
                     title.size = 3, title.height = 0.02)
) +
  scale_fill_viridis_c(name = "IGL orientation bias", option = "D", na.value = "grey90",
                       direction = -1, limits = c(0.5, 1),
                       guide = guide_colourbar(raster = FALSE))

# MinDir is max(tbl)/sum(tbl), so it cannot fall below 0.5 -- the observed range
# is exactly 0.5000 to 1.0000. Both panels use viridis "D" reversed over that
# range, so 1.0 is dark purple and 0.5 is yellow. IGH previously used option "C"
# (plasma) against c(0, 1), which both clashed with the IGL panel and spent half
# the colour scale on values MinDir can never take.
p

# ── Butterfly version: IGH and IGL mirrored about zero ───────────────────────
# This is the manuscript figure.

p2 <- ggtree(tree_pruned, layout = "rectangular") #+
  #geom_tiplab(size = 1.8, fontface = "italic", offset = 0.001)

# No geom_hilight here: the order is already written beside the clade by
# geom_cladelab below, so the colour band only added noise.

p2 <- p2 + geom_cladelab(
  data    = order_nodes,
  mapping = aes(node = node, label = Order),
  align   = TRUE,
  offset  = 0.002,
  fontsize = 2.5,
  hjust   = 0
)

# Galliformes and Daedalornithes banded, Daedalornithes additionally named --
# the two independent losses of IGL orientation bias.
p2 <- add_clade_marks(p2)
p2

butterfly_data <- tip_meta %>%
  select(LatinName, IGH_MinDir, IGL_MinDir) %>%
  pivot_longer(c(IGH_MinDir, IGL_MinDir), names_to = "Locus", values_to = "MinDir") %>%
  mutate(x_pos = if_else(Locus == "IGH_MinDir", -MinDir, MinDir),
         bar_alpha = 1)

# Transparent ghost bar at x = -1 using a real tree species so ggtreeExtra
# includes it in scale computation, extending the IGH side to -1
ghost_sp <- tip_meta$LatinName[which.max(tip_meta$IGH_MinDir)]
butterfly_data <- butterfly_data %>%
  add_row(LatinName = ghost_sp, Locus = "IGH_MinDir", MinDir = 1,
          x_pos = -1, bar_alpha = 0)

p2 <- p2 + new_scale_fill()

p2 <- p2 + geom_fruit(
  data    = butterfly_data,
  geom    = geom_bar,
  mapping = aes(y = LatinName, x = x_pos, fill = MinDir, alpha = bar_alpha),
  stat    = "identity",
  orientation = "y",
  offset  = BUTTERFLY_OFFSET,
  pwidth  = BUTTERFLY_PWIDTH,
  # The x values are signed to mirror the two loci, but the tick labels should
  # read as magnitudes -- MinDir has no negative values. `text` overrides the
  # labels; line.alpha = 0 hides the axis rule under the bars.
  # line.alpha = 0 hides the axis rule that ran under the bars. The tick labels
  # are fixed up afterwards by mirror_axis_labels(); axis.params$text only takes
  # effect when there is a single break (see ggtreeExtra:::build_axis), so it
  # cannot relabel a mirrored axis.
  # The title is set to a single space here and rebuilt by style_axis_title()
  # below; ggtreeExtra parks it at mean(tick positions), which is not x = 0, and
  # the old string compensated with 24 leading spaces. limits are symmetric so
  # the bar block is centred on 0 in the panel as well.
  axis.params = list(axis = "x", text.size = AXIS_TEXT_SIZE,
                     title = " ",
                     title.size = AXIS_TITLE_SIZE, title.height = 0.02,
                     limits = c(-1.1, 1.1),
                     line.alpha = 0)
) +
# guide_colourbar(raster = FALSE) draws the legend bar as a column of solid
# rectangles instead of an embedded raster. The cairo SVG device renders a
# rasterised bar through <filter>/<feImage>/<mask>, which many viewers fall back
# on as a checkerboard.
  scale_fill_viridis_c(name = "Orientation bias", option = "D", na.value = "grey90",
                       direction = -1, limits = c(0.5, 1),
                       guide = guide_colourbar(raster = FALSE)) +
  scale_alpha_identity(guide = "none")

# The butterfly mirrors IGH onto negative x, so ggtreeExtra labels those ticks
# -1, -0.8 ... MinDir has no negative values, and the sign only encodes which
# locus a bar belongs to, which the axis title already says. This rewrites the
# tick layer to the breaks we want, labelled by magnitude.
#
# The axis layer carries the label in one column and the plotting position in
# another (aes(x = new_<xid>, label = <xid>)), so the two can be set
# independently: label with the magnitude, position with the signed value.
# Index of ggtreeExtra's tick-label layer: the only layer whose data is exactly
# two columns, one being the generated "new_<xid>" plotting position. The bar
# layer carries a new_<xid> column too, which is what the column count rules out.
# Resolved up front because mirror_axis_labels() adds a third column to that
# data, after which this test no longer matches.
axis_layer_index <- function(plot) {
  for (i in seq_along(plot$layers)) {
    d <- plot$layers[[i]]$data
    if (!is.data.frame(d) || ncol(d) != 2) next
    if (length(grep("^new_", names(d))) == 1) return(i)
  }
  NA_integer_
}

# Plot units per MinDir unit, read off the tick layer; data value 0 maps to 0.
axis_slope <- function(plot, i) {
  d <- plot$layers[[i]]$data
  pos_col <- grep("^new_", names(d), value = TRUE)
  lab_col <- setdiff(names(d), pos_col)
  nz <- d[[lab_col]] != 0
  mean(abs(d[[pos_col]][nz] / d[[lab_col]][nz]))
}

mirror_axis_labels <- function(plot, i, slope,
                               breaks = c(-1, -0.5, 0, 0.5, 1),
                               digits = 2, y_at = AXIS_TEXT_Y) {
  d <- plot$layers[[i]]$data
  pos_col <- grep("^new_", names(d), value = TRUE)
  lab_col <- setdiff(names(d), pos_col)
  new_d <- data.frame(abs(round(breaks, digits)), breaks * slope, y_at)
  names(new_d) <- c(lab_col, pos_col, "y")
  plot$layers[[i]]$data <- new_d
  # ggtreeExtra hardcodes these labels at y = 0 -- one row below the first tip.
  # At AXIS_TEXT_SIZE 4.6 a glyph is about 1.9 tip-rows tall, so centred on 0 it
  # reaches up into the bottom bar, which is drawn over it and shears off the
  # tops of the digits. Remap y so the row is parked clear of the bars.
  plot$layers[[i]]$mapping <- aes(x = !!rlang::sym(pos_col),
                                  y = !!rlang::sym("y"),
                                  label = !!rlang::sym(lab_col))
  plot
}

# ggtreeExtra builds the axis title as a one-row geom_text layer placed at
# mean(tick positions) -- for a mirrored axis that is nowhere in particular, and
# the previous version nudged it into place with leading spaces. Rebuild that
# layer as three anchored pieces instead:
#
#   "<- IGH"  right-aligned (hjust 1) just left of centre
#   "|"       centred (hjust 0.5) at data x = 0, the join between the two loci
#   "IGL ->"  left-aligned  (hjust 0) just right of centre
#
# Anchoring each piece means the separator sits on 0 exactly, instead of relying
# on "IGH" and "IGL" happening to be the same width (they are not -- H is wider
# than L). The layer is mutated rather than replaced so it keeps ggtreeExtra's
# position_identityx(hexpand), which is what shifts it into the bar panel; a
# fresh geom_text would land in the tree's coordinates instead.
#
# The tick layer gives the data -> position scale: value 1 sits at `slope`, and
# value 0 at 0, so the gap is expressed in MinDir units and survives a change to
# BUTTERFLY_PWIDTH.
style_axis_title <- function(plot, slope, left = "IGH", right = "IGL",
                             size = AXIS_TITLE_SIZE, gap = AXIS_TITLE_GAP) {
  for (i in seq_along(plot$layers)) {
    d <- plot$layers[[i]]$data
    # The generated title layer is the only one whose data is exactly x/y/label.
    if (!is.data.frame(d) || ncol(d) != 3) next
    if (!setequal(names(d), c("x", "y", "label"))) next
    plot$layers[[i]]$data <- data.frame(
      x     = c(-gap, 0, gap) * slope,
      y     = d$y[1],
      label = c(paste0("← ", left), "|", paste0(right, " →")),
      hjust = c(1, 0.5, 0)
    )
    plot$layers[[i]]$mapping <- aes(x = .data$x, y = .data$y,
                                    label = .data$label, hjust = .data$hjust)
    plot$layers[[i]]$aes_params$size     <- size
    plot$layers[[i]]$aes_params$fontface <- "bold"
    plot$layers[[i]]$aes_params$hjust    <- NULL
    return(plot)
  }
  warning("style_axis_title(): no title layer found; title left unchanged")
  plot
}

.axis_i <- axis_layer_index(p2)
if (is.na(.axis_i)) stop("mindir: could not find the axis tick layer on p2")
.axis_slope <- axis_slope(p2, .axis_i)
p2 <- mirror_axis_labels(p2, .axis_i, .axis_slope)
p2 <- style_axis_title(p2, .axis_slope)
p2 <- p2 +
  vexpand(PANEL_EXPAND, direction = -1) +   # floor, for the tick numbers
  vexpand(PANEL_EXPAND, direction =  1) +   # ceiling, for the IGH | IGL title
  theme(plot.margin = margin(t = TOP_MARGIN_PT, r = 4, b = BOTTOM_MARGIN_PT,
                             l = 4, unit = "pt"))
p2

# ---- save -------------------------------------------------------------------
# Only the butterfly (p2) is saved -- that is the manuscript figure. `p`, the
# two-panel IGH/IGL view, is still built above and prints to the viewer, but the
# pipeline should not write a figure nobody uses. Export it by hand if wanted:
#   save_fig(sprintf("mindir_tree_panels%s.svg", .tag), p, width = 9, height = 12)
#
# The filename carries GENE_LIST and AGGREGATION so a figure made with a
# non-default combination can never be mistaken for the pipeline's own.
.tag <- sprintf("_%s_%s%s", GENE_LIST, AGGREGATION,
                if (ORDER_LABELS == "informal") "_informalorders" else "")
# Tree figure: tall, so it keeps its own canvas rather than the 1472x472 default.
save_fig(sprintf("mindir_tree%s.svg", .tag), p2,
         width = 9, height = 12, units = "in", dpi = FIG_DPI)

cat(sprintf("[mindir] species on tree: %d | gene list: %s | dataset: %s\n",
            length(tree_pruned$tip.label), GENE_LIST, DATASET))
