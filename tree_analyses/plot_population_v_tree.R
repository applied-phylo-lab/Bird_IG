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
#   black diamond  a downstream RSS heptamer was found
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

# ---- edit these ----
REPO_DIR  <- "/home/kav67/Bird_IG"
TREE_DIR  <- "/local/storage/kav67/within_species_updated/Songbirds/Woodhouse_scrub_jay/population_v_tree"
LABEL     <- "Woodhouse_scrub_jay_IGH"
SPECIES_T <- "Woodhouse's scrub-jay"       # figure title
N_PERM    <- 1000                          # permutation replicates
SEED      <- 1
# --------------------

FIG_DIR <- file.path(REPO_DIR, "figures", "population_v_tree")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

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
meta <- fread(metafile)

# Gene trees have no outgroup, so midpoint-root: it makes the figure readable
# and does not affect any statistic below (all of them are distance-based).
tr <- phytools::midpoint.root(tr)
tr <- ladderize(tr, right = FALSE)

missing <- setdiff(tr$tip.label, meta$TipLabel)
if (length(missing)) stop(length(missing), " tips not in the metadata, e.g. ",
                          paste(head(missing, 3), collapse = ", "))
meta <- meta[match(tr$tip.label, TipLabel)]
meta[, Individual := factor(Individual, levels = sort(unique(Individual)))]
meta[, GeneClass  := ifelse(Productive, "functional", "pseudogene")]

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

# branch.length = "none": with 852 tips the ring annotations are the point, and
# a phylogram puts every ring outside the LONGEST root-to-tip path (1.35 vs a
# median of 0.72), leaving a wide empty annulus. Divergence is reported in the
# statistics and kept with branch lengths in the D-proximal panel below.
p <- ggtree(tr, layout = "fan", open.angle = 12, size = 0.18,
            branch.length = "none", colour = "grey55") %<+% tipdf +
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
  scale_fill_manual(values = c(functional = "#111111", pseudogene = "#d9d9d9"),
                    name = "V element", guide = guide_legend(order = 2))

# ring 2: does this exact sequence also occur in another bird?
p <- p + new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, fill = Sharing),
             width = ring_w, offset = 0.022, colour = NA) +
  scale_fill_manual(values = c(shared = "#c7522a", `individual-specific` = "#f0f0f0"),
                    name = "Sequence", guide = guide_legend(order = 3))

# geom_fruit layers fed from a subset must not reuse the column names already
# attached to the tree by %<+%, or ggtree rebuilds the layer data and the extra
# aesthetic goes missing. Hand each one a two-column frame with its own names.
rss <- data.frame(label = tipdf$label[tipdf$HasRSS])
if (nrow(rss)) {
  p <- p + geom_fruit(data = rss, geom = geom_point,
                      mapping = aes(y = label), size = 1.5,
                      shape = 18, colour = "#000000",
                      offset = 0.030, pwidth = 0.012)
}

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
  ggtitle(sprintf("%s: IGH V elements of %d individuals",
                  SPECIES_T, nlevels(meta$Individual)),
          subtitle = sprintf(
            paste("%d V elements | inner ring: functional (black) vs pseudogene (grey)",
                  "| outer ring: sequence identical in another bird (red)",
                  "\ndiamond: RSS heptamer found | star: most D-proximal V element"),
            length(tr$tip.label))) +
  theme(legend.position = "right",
        legend.box = "vertical",
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8, colour = "grey30"))

ggsave(file.path(FIG_DIR, sprintf("%s_tree.svg", LABEL)), p_tree,
       width = 11, height = 9.5, device = svglite::svglite)
ggsave(file.path(FIG_DIR, sprintf("%s_tree.png", LABEL)), p_tree,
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
    ggtitle("The most D-proximal V element of each individual",
            subtitle = sprintf("pruned from the same tree | median pairwise identity %s",
                               if (exists("pid")) sprintf("%.1f%%", 100 * (1 - median(pid))) else "n/a")) +
    theme_tree2() +
    theme(plot.margin = margin(6, 10, 6, 6),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8, colour = "grey30"))

  ggsave(file.path(FIG_DIR, sprintf("%s_dproximal.svg", LABEL)), p_dprox,
         width = 9, height = 4.5, device = svglite::svglite)
  ggsave(file.path(FIG_DIR, sprintf("%s_dproximal.png", LABEL)), p_dprox,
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
  labs(x = NULL, y = "Fraction of V elements whose nearest relative\nis from the same individual",
       title = "Within-individual clustering",
       subtitle = sprintf("observed %.3f vs null %.3f, p = %.4f",
                          obs_nn, mean(perm_nn), p_nn)) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey30"))

ggsave(file.path(FIG_DIR, sprintf("%s_nn_clustering.svg", LABEL)), p_nnbar,
       width = 6, height = 4.2, device = svglite::svglite)
ggsave(file.path(FIG_DIR, sprintf("%s_nn_clustering.png", LABEL)), p_nnbar,
       width = 6, height = 4.2, dpi = 400)

cat("figures written to", FIG_DIR, "\n")
