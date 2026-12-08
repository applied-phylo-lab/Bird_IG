# Population V gene tree -- every IGH V element of every individual in the
# published dot plot panel, in one tree.
#
# Answers the reviewer question the dot plots cannot: at the scale of Fig. 2 /
# S6.2 / S6.3 you can see that individuals differ, but not whether individual V
# elements can be traced across individuals, nor whether the functional V
# element proximal to the D cluster is conserved. The tree does both.
#
# Inputs come from tree_analyses/population_v_tree.py:
#   {label}_tree.treefile     IQ-TREE tree over all individuals pooled
#   {label}_aligned.fasta     the Clustal Omega alignment it was built from
#   {label}_metadata.tsv      Individual, Productive, HasRSS, DProxRank per tip
#
# Marks on the figure:
#   tip colour     individual -- the question is whether colours form blocks
#                  (within-individual expansion) or mix (orthologues shared
#                  across the population)
#   inner ring     functional (Productive) vs pseudogene
#   outer ring     the element's sequence is identical in another individual,
#                  i.e. the same V element mapped across birds
#   labelled star  the most D-proximal V element of that individual
#
# Statistics printed and written to {label}_clustering_stats.txt:
#   - fraction of V elements whose nearest relative is from the same individual,
#     against a label-permutation null
#   - mean patristic distance within vs between individuals
#   - how closely the D-proximal V elements of different individuals resemble
#     each other, against random cross-individual sets of the same size
#
# Sourced interactively in RStudio; figures land in figures/population_v_tree/.

library(ape)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

# ---- edit these ----
REPO_DIR <- "/home/kav67/Bird_IG"
WITHIN   <- "/local/storage/kav67/within_species_updated/Songbirds"

# One entry per population panel. Add a species here rather than copying the
# script; each needs population_v_tree.py to have been run into `dir` first.
DATASETS <- list(
  Woodhouse_scrub_jay = list(
    dir     = file.path(WITHIN, "Woodhouse_scrub_jay", "population_v_tree"),
    label   = "Woodhouse_scrub_jay_IGH",
    species = "Woodhouse's scrub-jay"),
  Island_scrub_jay = list(
    dir     = file.path(WITHIN, "Island_scrub_jay", "population_v_tree"),
    label   = "Island_scrub_jay_IGH",
    species = "Island scrub-jay"),
  Florida_scrub_jay = list(
    dir     = file.path(WITHIN, "Florida_scrub_jay", "population_v_tree"),
    label   = "Florida_scrub_jay_IGH",
    species = "Florida scrub-jay")
)

DATASET   <- "Woodhouse_scrub_jay"         # which one to build when sourced
# Datasets the cross-species comparison panels draw on. They only need
# population_v_tree.py to have been run (metadata, not a tree), and any that are
# missing are skipped.
COMPARE   <- c("Woodhouse_scrub_jay", "Florida_scrub_jay", "Island_scrub_jay")
N_PERM    <- 1000                          # permutation replicates
COMPOSITE <- TRUE                          # also build the multi-panel figure
PHYLOGRAM <- FALSE                         # TRUE: panel A keeps branch lengths
SEED      <- 1
# --------------------

# From the shell the dataset can be given as an argument, so both species build
# from one script:  Rscript plot_population_v_tree.R Island_scrub_jay
# --phylogram switches panel A from the cladogram to real branch lengths and
# writes to *_phylogram.* so the two can be compared without overwriting.
.args <- commandArgs(trailingOnly = TRUE)
if ("--phylogram" %in% .args) PHYLOGRAM <- TRUE
.args <- .args[.args != "--phylogram"]
if (length(.args) && nzchar(.args[1])) DATASET <- .args[1]
if (!DATASET %in% names(DATASETS))
  stop("unknown DATASET '", DATASET, "'; have: ",
       paste(names(DATASETS), collapse = ", "))
TREE_DIR  <- DATASETS[[DATASET]]$dir
LABEL     <- DATASETS[[DATASET]]$label
SPECIES_T <- DATASETS[[DATASET]]$species

FIG_DIR <- file.path(REPO_DIR, "figures", "population_v_tree")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
SUF <- if (PHYLOGRAM) "_phylogram" else ""

treefile <- file.path(TREE_DIR, paste0(LABEL, "_tree.treefile"))
metafile <- file.path(TREE_DIR, paste0(LABEL, "_metadata.tsv"))
alnfile  <- file.path(TREE_DIR, paste0(LABEL, "_aligned.fasta"))
for (f in c(treefile, metafile)) {
  if (!file.exists(f)) stop("missing input: ", f,
    "\nRun tree_analyses/population_v_tree.py first.")
}

set.seed(SEED)

# ── Load ──────────────────────────────────────────────────────────────────────

tr   <- read.tree(treefile)
# Individual ids are sample numbers, not integers: some have leading zeros
# (00513), which fread would silently turn into 513 and break the match to
# the sample name.
meta <- fread(metafile, colClasses = c(Individual = "character"))

# Gene trees have no outgroup, so midpoint-root: it makes the figure readable
# and does not affect any statistic below (all of them are distance-based).
tr <- phytools::midpoint.root(tr)
tr <- ladderize(tr, right = FALSE)

missing <- setdiff(tr$tip.label, meta$TipLabel)
if (length(missing)) stop(length(missing), " tips not in the metadata, e.g. ",
                          paste(head(missing, 3), collapse = ", "))
meta <- meta[match(tr$tip.label, TipLabel)]
meta[, Individual := factor(Individual, levels = sort(unique(Individual)))]
# Three levels, not two: among the productive calls the ones with a downstream
# RSS heptamer are the only ones that can actually recombine, and that split is
# what the ring in A and the bars in C now show.
CLS_LV <- c("productive (RSS)", "productive (no RSS)", "pseudogene")
CLS_COL <- setNames(c("#111111", "#737373", "#D9D9D9"), CLS_LV)
meta[, GeneClass := factor(fifelse(!Productive, CLS_LV[3],
                           fifelse(HasRSS,      CLS_LV[1], CLS_LV[2])), levels = CLS_LV)]

cat(sprintf("[tree] %d V elements, %d individuals\n",
            length(tr$tip.label), nlevels(meta$Individual)))
cat(sprintf("[tree] %d functional, %d with an RSS heptamer, %d D-proximal marks\n",
            sum(meta$Productive), sum(meta$HasRSS), sum(meta$IsDProximal)))
meta[, Sharing := ifelse(SharedAcrossIndiv, "shared", "individual-specific")]

# ── Clustering statistics ─────────────────────────────────────────────────────

Dfin <- cophenetic(tr)[tr$tip.label, tr$tip.label]
D <- Dfin
diag(D) <- Inf

indiv <- as.character(meta$Individual)

# Identical V sequences occur both within and between individuals, so nearest
# relatives come in ties. Score each tip by the fraction of its tie set that is
# from the same individual rather than taking an arbitrary first hit.
nn_same_frac <- function(labels) {
  vapply(seq_len(nrow(D)), function(i) {
    d  <- D[i, ]
    hit <- which(d == min(d))
    mean(labels[hit] == labels[i])
  }, numeric(1))
}

obs_nn   <- mean(nn_same_frac(indiv))
perm_nn  <- replicate(N_PERM, mean(nn_same_frac(sample(indiv))))
p_nn     <- (1 + sum(perm_nn >= obs_nn)) / (1 + N_PERM)

same  <- outer(indiv, indiv, "==")
offd  <- upper.tri(same)
within_d  <- mean(Dfin[offd & same])
between_d <- mean(Dfin[offd & !same])

stats_lines <- c(
  sprintf("Population V gene tree -- %s", SPECIES_T),
  sprintf("tips: %d V elements from %d individuals (%d functional, %d pseudogene)",
          length(tr$tip.label), nlevels(meta$Individual),
          sum(meta$Productive), sum(!meta$Productive)),
  "",
  "Can individual V elements be mapped across individuals?",
  sprintf("  distinct V sequences: %d among %d elements",
          uniqueN(meta$SeqGroup), nrow(meta)),
  sprintf("  elements whose sequence is identical in another bird: %d (%.1f%%)",
          sum(meta$SharedAcrossIndiv), 100 * mean(meta$SharedAcrossIndiv)),
  sprintf("  most widely shared sequence: identical in %d of %d individuals",
          max(meta$NIndivWithSeq), nlevels(meta$Individual)),
  "",
  "Do V elements cluster within individuals?",
  sprintf("  nearest-relative from the same individual: %.3f observed", obs_nn),
  sprintf("  permutation null (%d reps): %.3f (sd %.3f), p = %.4f",
          N_PERM, mean(perm_nn), sd(perm_nn), p_nn),
  sprintf("  mean patristic distance within individuals : %.4f", within_d),
  sprintf("  mean patristic distance between individuals: %.4f", between_d),
  sprintf("  ratio within/between: %.3f", within_d / between_d),
  ""
)

# Per-individual version of the same statistic.
per_ind <- data.table(Individual = indiv, nn = nn_same_frac(indiv))[
  , .(n = .N, nn_same = mean(nn)), by = Individual][order(Individual)]
stats_lines <- c(stats_lines, "Per individual (nearest relative from the same bird):",
  sprintf("  %-10s n=%4d  %.3f", per_ind$Individual, per_ind$n, per_ind$nn_same), "")

# ── Is the D-proximal V element conserved across individuals? ─────────────────

dprox <- meta[IsDProximal == TRUE]
if (nrow(dprox) > 1) {
  idx    <- match(dprox$TipLabel, rownames(Dfin))
  dsub   <- Dfin[idx, idx]
  obs_d  <- mean(dsub[upper.tri(dsub)])

  # Null: sets of the same size drawn one V element per individual, from the
  # individuals that have a D-proximal call, so set size and the
  # one-per-bird structure match.
  pool   <- split(seq_len(nrow(meta)), indiv)[unique(as.character(dprox$Individual))]
  null_d <- replicate(N_PERM, {
    pick <- vapply(pool, function(ii) ii[sample.int(length(ii), 1)], integer(1))
    m <- Dfin[pick, pick]
    mean(m[upper.tri(m)])
  })
  p_d <- (1 + sum(null_d <= obs_d)) / (1 + N_PERM)

  stats_lines <- c(stats_lines,
    "Is the D-proximal V element conserved across individuals?",
    sprintf("  %d individuals have an assembled D cluster on the panel contig",
            nrow(dprox)),
    sprintf("  mean patristic distance among their D-proximal V elements: %.4f", obs_d),
    sprintf("  null, one random V per the same individuals (%d reps): %.4f (sd %.4f), p = %.4f",
            N_PERM, mean(null_d), sd(null_d), p_d),
    sprintf("  functional: %d of %d; with an RSS: %d",
            sum(dprox$Productive), nrow(dprox), sum(dprox$HasRSS)),
    sprintf("  V-D gap per individual (bp): %s",
            paste(sprintf("%s=%.1fk", dprox$Individual, dprox$VDGapBp / 1000),
                  collapse = ", ")),
    "")

  if (file.exists(alnfile)) {
    aln <- read.dna(alnfile, format = "fasta", as.matrix = TRUE)
    rownames(aln) <- sub("\\s.*$", "", rownames(aln))
    keep <- intersect(dprox$TipLabel, rownames(aln))
    pid  <- dist.dna(aln[keep, ], model = "raw", pairwise.deletion = TRUE)
    stats_lines <- c(stats_lines,
      sprintf("  pairwise identity of the D-proximal V elements: %.1f%%-%.1f%% (median %.1f%%)",
              100 * (1 - max(pid)), 100 * (1 - min(pid)), 100 * (1 - median(pid))),
      "")
  }
}

no_d <- sort(unique(meta[is.na(DProxRank), as.character(Individual)]))
if (length(no_d)) stats_lines <- c(stats_lines,
  sprintf("No D cluster on the panel contig (locus split across contigs): %s",
          paste(no_d, collapse = ", ")), "")

writeLines(stats_lines)
writeLines(stats_lines, file.path(TREE_DIR, paste0(LABEL, "_clustering_stats.txt")))

# ── Figure ────────────────────────────────────────────────────────────────────

# A maximally separated qualitative set -- the tip points are ~1 pt, so every
# colour has to stay legible at that size; no pastels.
indiv_cols <- c(
  "#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4",
  "#00A5B5", "#F032E6", "#7F8C00", "#B07AA1", "#469990",
  "#9A6324", "#800000", "#000075", "#808000", "#E69F00",
  "#56B4E9", "#D55E00", "#CC79A7", "#0072B2", "#1A1A1A"
)
cols <- setNames(indiv_cols[seq_len(nlevels(meta$Individual))], levels(meta$Individual))

tipdf <- as.data.frame(meta[, .(label = TipLabel, Individual, GeneClass, Sharing,
                                HasRSS, IsDProximal, IsDProximalProd)])

# branch.length = "none" by default: with 850 tips the ring annotations are the
# point, and a phylogram puts every ring outside the LONGEST root-to-tip path
# (1.35 vs a median of 0.72), leaving a wide empty annulus and squeezing the
# topology into the middle third of the disc. Divergence is reported in the
# statistics and kept with branch lengths in the D-proximal panel below.
# --phylogram overrides this when the real branch lengths are wanted.
p <- ggtree(tr, layout = "fan", open.angle = 12, size = 0.18,
            branch.length = if (PHYLOGRAM) "branch.length" else "none",
            colour = "grey55") %<+% tipdf +
  geom_tippoint(aes(colour = Individual), size = 1.4, stroke = 0) +
  scale_colour_manual(values = cols, name = "Individual",
                      guide = guide_legend(override.aes = list(size = 3), ncol = 2, order = 1))

# geom_tile's `width` is in x data units, not a fraction, so it has to track the
# layout: a cladogram's x axis is node depth (0..~25), a phylogram's is
# substitutions (0..1.35). Scale it off the built plot instead of hardcoding.
ring_w <- 0.030 * max(p$data$x, na.rm = TRUE)

# ring 1: functional vs pseudogene
p <- p + new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, fill = GeneClass),
             width = ring_w, offset = 0.055, colour = NA) +
  scale_fill_manual(values = CLS_COL, name = "V gene",
                    guide = guide_legend(order = 2, nrow = 1))

# ring 2: does this exact sequence also occur in another bird?
p <- p + new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, fill = Sharing),
             width = ring_w, offset = 0.022, colour = NA) +
  scale_fill_manual(values = c(shared = "#2166ac", `individual-specific` = "#f0f0f0"),
                    name = "Sequence", guide = guide_legend(order = 3))

# geom_fruit layers fed from a subset must not reuse the column names already
# attached to the tree by %<+%, or ggtree rebuilds the layer data and the extra
# aesthetic goes missing. Hand each one a two-column frame with its own names.
# (RSS used to get its own diamond ring here; the gene-class ring carries it now.)

# D-proximal V elements: a star plus the bird's id, the one set of tips a
# reader is meant to be able to find by eye
# The D-proximal elements sit close together on the tree, so per-tip text would
# pile up; the star marks them here and the panel below names them.
dp <- data.frame(label = tipdf$label[tipdf$IsDProximal])
if (nrow(dp)) {
  p <- p + geom_fruit(data = dp, geom = geom_point, mapping = aes(y = label),
                      size = 2.6, shape = 8, stroke = 0.7,
                      colour = "#c51b7d", offset = 0.032, pwidth = 0.015)
}

p_tree <- p +
  ggtitle(sprintf("%s: IGH V genes of %d individuals",
                  SPECIES_T, nlevels(meta$Individual)),
          subtitle = sprintf(
            paste("%d V genes | inner ring: productive with RSS (black), productive without (grey), pseudogene (pale)",
                  "\nouter ring: sequence identical in another bird (red) | star: most D-proximal V gene"),
            length(tr$tip.label))) +
  theme(legend.position = "right",
        legend.box = "vertical",
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8, colour = "grey30"))

ggsave(file.path(FIG_DIR, sprintf("%s%s_tree.svg", LABEL, SUF)), p_tree,
       width = 11, height = 9.5, device = svglite::svglite)
ggsave(file.path(FIG_DIR, sprintf("%s%s_tree.png", LABEL, SUF)), p_tree,
       width = 11, height = 9.5, dpi = 400)

# ── D-proximal sub-tree ───────────────────────────────────────────────────────
# The reviewer's specific question -- is the functional V element next to the D
# cluster conserved? -- is a nine-tip question, so it gets its own readable panel
# cut from the same ML tree.

if (nrow(dp) > 2) {
  sub <- keep.tip(tr, dp$label)
  sub <- ladderize(sub, right = FALSE)
  subdf <- as.data.frame(meta[TipLabel %in% dp$label,
    .(label = TipLabel, Individual,
      tiplab = sprintf("%s  %s%s  (V-D gap %.1f kb)", Individual,
                       ifelse(Productive, "functional", "pseudogene"),
                       ifelse(HasRSS, ", RSS", ""), VDGapBp / 1000))])

  p_dprox <- ggtree(sub, size = 0.5) %<+% subdf +
    geom_tippoint(aes(colour = Individual), size = 3) +
    geom_tiplab(aes(label = tiplab), size = 3, offset = 0.05) +
    scale_colour_manual(values = cols, guide = "none") +
    # the tip labels are long; widen the panel itself rather than relying on a
    # right margin with clip = "off", which still cut them off
    hexpand(0.95) +
    ggtitle("The most D-proximal V gene of each individual",
            subtitle = sprintf("pruned from the same tree | median pairwise identity %s",
                               if (exists("pid")) sprintf("%.1f%%", 100 * (1 - median(pid))) else "n/a")) +
    theme_tree2() +
    theme(plot.margin = margin(6, 10, 6, 6),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8, colour = "grey30"))

  ggsave(file.path(FIG_DIR, sprintf("%s%s_dproximal.svg", LABEL, SUF)), p_dprox,
         width = 9, height = 4.5, device = svglite::svglite)
  ggsave(file.path(FIG_DIR, sprintf("%s%s_dproximal.png", LABEL, SUF)), p_dprox,
         width = 9, height = 4.5, dpi = 400)
}

# Companion panel: the same statistic per individual, so the figure legend can
# say how strong the within-individual signal is without a reader squinting at
# colours.
p_nnbar <- ggplot(per_ind, aes(x = reorder(Individual, nn_same), y = nn_same,
                               fill = Individual)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = mean(perm_nn), linetype = "dashed", colour = "grey30") +
  annotate("text", x = 0.8, y = mean(perm_nn), vjust = -0.6, hjust = 0, size = 2.8,
           colour = "grey30", label = "permutation null") +
  scale_fill_manual(values = cols, guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Fraction of V genes whose nearest relative\nis from the same individual",
       title = "Within-individual clustering",
       subtitle = sprintf("observed %.3f vs null %.3f, p = %.4f",
                          obs_nn, mean(perm_nn), p_nn)) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey30"))

ggsave(file.path(FIG_DIR, sprintf("%s%s_nn_clustering.svg", LABEL, SUF)), p_nnbar,
       width = 6, height = 4.2, device = svglite::svglite)
ggsave(file.path(FIG_DIR, sprintf("%s%s_nn_clustering.png", LABEL, SUF)), p_nnbar,
       width = 6, height = 4.2, dpi = 400)



# ── Composite multi-panel figure ──────────────────────────────────────────────
# One figure carrying the whole reply to the reviewer:
#   A  the pooled tree -- how the elements relate, and that they do not sort by bird
#   B  the V element at the D/J-proximal end, aligned base by base across birds
#   C  V element counts and locus span per bird
#   D  the sharing spectrum of this species set against the other scrub-jays
#   E  the headline measures for all three species side by side
#
# A-C describe DATASET; D-E place it against the species listed in COMPARE.
#
# There are no J segment annotations in this dataset (gene_list.csv is V only, D
# sits in IGHD.csv), but IGH runs V-D-J, so the V element nearest the D cluster
# is also the one nearest J. The D cluster is the anchor; the label says D/J.

if (COMPOSITE) {

# ---- A: the tree, with a compact legend for the composite ----
# Tips stay coloured by bird, but the 13-15 key legend was most of the panel's
# white space and no reader matches a 1 pt dot to a sample number anyway. Only
# the two rings keep a key, on one row directly under the tree.
pA <- p_tree +
  labs(title = NULL, subtitle = NULL) +
  guides(colour = "none") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.5, 0.035),
        legend.justification.inside = c(0.5, 0),
        legend.direction = "horizontal", legend.box = "vertical",
        legend.box.just = "left",
        legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(0.5, "mm"),
        legend.title = element_text(size = 12),
        legend.text  = element_text(size = 11),
        legend.key.size = unit(4.6, "mm"),
        plot.title.position = "panel",
        # plot.margin is deliberately zero: patchwork ignores it for this plot
        # anyway (0 and -65 pt render pixel for pixel the same), and the disc's
        # size and position are set where the composite is assembled -- see the
        # note on the null axis slot there.
        plot.margin = margin(0, 0, 0, 0))

# ---- B: the D/J-proximal V element aligned across individuals ----
cmp_aln <- read.dna(alnfile, format = "fasta", as.matrix = TRUE)
rownames(cmp_aln) <- sub("\\s.*$", "", rownames(cmp_aln))
cmp_sub <- keep.tip(tr, dprox$TipLabel)
cmp_sub <- ladderize(cmp_sub, right = FALSE)
cmp_ord <- cmp_sub$tip.label                      # tree order, top to bottom
cmp_m   <- toupper(as.character(cmp_aln[cmp_ord, , drop = FALSE]))
cmp_m   <- cmp_m[, apply(cmp_m, 2, function(x) !all(x == "-")), drop = FALSE]

# Consensus = commonest non-gap base; everything matching it is drawn flat grey
# so that the eye lands on the differences rather than on the sequence.
cmp_cons <- apply(cmp_m, 2, function(x) {
  xx <- x[x != "-"]
  if (!length(xx)) "-" else names(sort(table(xx), decreasing = TRUE))[1]
})
cmp_nvar <- sum(apply(cmp_m, 2, function(x) length(unique(x)) > 1))
cmp_ind  <- as.character(meta$Individual[match(cmp_ord, meta$TipLabel)])

dfB <- data.table(
  bird = factor(rep(cmp_ind, times = ncol(cmp_m)), levels = rev(cmp_ind)),
  col  = rep(seq_len(ncol(cmp_m)), each = nrow(cmp_m)),
  base = as.vector(cmp_m))
dfB[, cons := cmp_cons[col]]
dfB[, state := fifelse(base == "-", "gap",
               fifelse(base == cons, "same as consensus", base))]
dfB[!state %in% c("same as consensus", "gap", "A", "C", "G", "T"), state := "other"]

base_cols <- c("same as consensus" = "grey88", gap = "white", other = "grey50",
               A = "#2E7D32", C = "#1565C0", G = "#E8A33D", T = "#C62828")

pB <- ggplot(dfB, aes(col, bird, fill = state)) +
  geom_tile() +
  # One rule per boundary so the birds can be counted. It has to be a drawn line
  # rather than a gap between tiles: several birds are all gap (white) at one end
  # of the alignment, and a gap-separated row would simply vanish there.
  geom_hline(yintercept = seq_len(length(cmp_ord) - 1) + 0.5,
             colour = "grey55", linewidth = 0.25) +
  scale_fill_manual(values = base_cols, name = NULL,
                    breaks = c("same as consensus", "A", "C", "G", "T"),
                    guide = guide_legend(nrow = 1)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = sprintf("alignment position (%d columns, %d variable)",
                   ncol(cmp_m), cmp_nvar), y = NULL,
       title = sprintf("B  %s: the D/J-proximal V gene, aligned across birds", SPECIES_T),
       subtitle = sprintf("one per bird, %d of %d%s\nmedian pairwise identity %.1f%%",
                          length(cmp_ord), nlevels(meta$Individual),
                          if (length(cmp_ord) < nlevels(meta$Individual))
                            " (the rest have D on a sister contig)" else "",
                          100 * (1 - median(pid)))) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 11),
        legend.position = "bottom", legend.key.size = unit(4.6, "mm"),
        legend.text = element_text(size = 11),
        legend.spacing.x = unit(2, "mm"),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, colour = "grey30"))

# ---- E: counts and span per bird (every bird in the panel) ----
cnt  <- meta[, .(total = .N, span_kb = (max(Pos) - min(Pos)) / 1000,
                 anchored = !all(is.na(DProxRank))), by = Individual]
cntl <- meta[, .N, by = .(Individual, GeneClass)]
setnames(cntl, "N", "n")
# Same order as panel B, so a row means the same bird in both: B is in the order
# of the D-proximal gene tree, not alphabetical. Any bird B has no element for
# (none at present) is parked at the bottom rather than dropped.
bl <- rev(c(cmp_ind, setdiff(levels(meta$Individual), cmp_ind)))
cntl[, bird := factor(as.character(Individual), levels = bl)]
cnt[,  bird := factor(as.character(Individual), levels = bl)]

pE <- ggplot(cntl, aes(n, bird, fill = GeneClass)) +
  geom_col(width = 0.7) +
  geom_text(data = cnt, aes(x = total, y = bird, label = sprintf("%.0f kb", span_kb)),
            hjust = -0.12, size = 3.4, colour = "grey30", inherit.aes = FALSE) +
  scale_fill_manual(values = CLS_COL, name = NULL,
                    guide = guide_legend(nrow = 1)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = "V genes", y = "individuals",
       title = sprintf("C  %s: repertoire size and locus span", SPECIES_T),
       subtitle = "label = span from first to last V gene") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12, angle = 90, margin = margin(r = 1)),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.key.size = unit(4.6, "mm"),
        legend.text = element_text(size = 11),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, colour = "grey30"))

# ---- D: the same measures across the other scrub-jays ----
# Everything here comes from the metadata TSVs, so a species only needs
# population_v_tree.py to have been run -- no tree required.
read_pop <- function(key) {
  ds <- DATASETS[[key]]
  f  <- file.path(ds$dir, paste0(ds$label, "_metadata.tsv"))
  if (!file.exists(f)) return(NULL)
  m <- fread(f, colClasses = c(Individual = "character"))
  m[, Species := ds$species][]
}
cmp_pop <- Filter(Negate(is.null), setNames(lapply(COMPARE, read_pop), COMPARE))

if (length(cmp_pop) > 1) {

  cmp_stats <- rbindlist(lapply(cmp_pop, function(m) {
    nb    <- uniqueN(m$Individual)
    spans <- m[, (max(Pos) - min(Pos)) / 1000, by = Individual]$V1
    data.table(
      Species  = m$Species[1],
      birds    = nb,
      elements = nrow(m),
      shared   = 100 * mean(m$SharedAcrossIndiv),
      widest   = 100 * max(m$NIndivWithSeq) / nb,
      distinct = 100 * uniqueN(m$SeqGroup) / nrow(m),
      spanfold = max(spans) / min(spans))
  }))
  setorder(cmp_stats, shared)
  sp_lv  <- cmp_stats$Species
  # One hue, ordered: cmp_stats is sorted on `shared`, so the ramp runs light to
  # dark with the amount of sharing and the panel reads as a gradient.
  sp_col <- setNames(c("#9ECAE1", "#4292C6", "#08519C")[seq_along(sp_lv)], sp_lv)

  # D: the headline numbers side by side.
  mt <- melt(cmp_stats, id.vars = c("Species", "birds", "elements"),
             measure.vars = c("shared", "widest", "distinct"),
             variable.name = "metric", value.name = "value")
  mt[, metric := factor(metric, levels = c("shared", "widest", "distinct"),
      labels = c("V genes identical in another bird (%)",
                 "most widely shared sequence (% of birds)",
                 "distinct sequences (% of genes)"))]
  mt[, Short := factor(sub(" scrub-jay$", "", Species), levels = rev(sub(" scrub-jay$", "", sp_lv)))]
  mt[, Species := factor(Species, levels = rev(sp_lv))]
  mt[, lab := sprintf("%.0f%%", value)]

  pMet <- ggplot(mt, aes(value, Short, fill = Species)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = lab), hjust = -0.15, size = 4, colour = "grey20") +
    scale_fill_manual(values = sp_col, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
    facet_wrap(~ metric, scales = "free_x", ncol = 3) +
    labs(x = NULL, y = NULL,
         title = "D  The same three measures in all three scrub-jays",
         subtitle = sprintf("%s",
           paste(sprintf("%s n=%d birds, %d V genes",
                         cmp_stats$Species, cmp_stats$birds, cmp_stats$elements),
                 collapse = "  |  "))) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 12),
          axis.text.x = element_text(size = 10),
          strip.text = element_text(size = 12, face = "bold"),
          panel.spacing.x = unit(6, "mm"),
          plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 10, colour = "grey30"))
}

pA_t <- pA + labs(title = sprintf("A  %s: pooled V gene tree of all individuals", SPECIES_T),
                  subtitle = sprintf("%d V genes | tip colour = bird | inner ring: V gene class, outer ring: shared sequence\nnearest relative from the same bird %.3f vs null %.3f, p = %.2f",
                                     length(tr$tip.label), obs_nn, mean(perm_nn), p_nn)) +
  theme(plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, colour = "grey30"))

# A = tree, B = alignment, C = counts, D = cross-species measures. A-C are this
# species; D sets it against the others. No overall title -- it goes in the
# figure caption.
#
# The layout is nested rather than one grid on purpose. In a single grid
# patchwork reserves column 1's left gutter for the widest y axis in it, which
# is panel D's species names, and that blank strip beside the round fan was the
# figure's worst white space. Nesting puts D in its own block, so A starts at
# the left edge and D keeps its labels.
right <- pB / pE + plot_layout(heights = c(2.85, 1.6))
# A ggplot gtable keeps a null-width slot for the y axis on the LEFT of the panel
# and a hard zero on the right. The fan layout implies a fixed aspect, which sets
# respect = TRUE, so the panel is sized by whichever dimension is shorter -- here
# the height -- and every pixel of leftover width drains into that single null
# slot, putting the disc ~260 px right of its cell's centre. plot.margin does not
# touch it (patchwork ignores it for this plot: zero and -65 pt render
# identically), nor does the column width, nor hexpand (geom_fruit fixes the x
# scale itself). Mirroring the left slot on the right splits the leftover evenly,
# which centres the disc at no cost in width.
# ggplotGrob() measures every string with the CURRENT device's font metrics, so
# the composite has to be assembled with the output device already open -- built
# on the default device the legend labels come out the wrong width and the keys
# overlap them. Hence a builder called once per device rather than one object
# handed to ggsave().
build_composite <- function() {
  gA <- ggplotGrob(pA_t)
  gA$widths[8] <- gA$widths[6] + unit(37, "pt")  # trims the last ~75 px of right bias
  top <- wrap_plots(wrap_elements(full = gA), right, widths = c(4.6, 4))
  # With only one population built there is nothing to compare against.
  if (!exists("pMet")) top else wrap_plots(top, pMet, ncol = 1, heights = c(4.7, 1.05))
}

svglite::svglite(file.path(FIG_DIR, sprintf("%s%s_composite.svg", LABEL, SUF)),
                 width = 18, height = 13)
grid::grid.draw(build_composite()); invisible(dev.off())

ragg::agg_png(file.path(FIG_DIR, sprintf("%s%s_composite.png", LABEL, SUF)),
              width = 18, height = 13, units = "in", res = 300, background = "white")
grid::grid.draw(build_composite()); invisible(dev.off())
}

cat("figures written to", FIG_DIR, "\n")
