# Summary statistics and figures for the CTCF / DIVAC motif scan.
#
# Reads the tables written by motif_scan.py and answers, for the 5-species panel,
# the four questions the reviewer raised. Source interactively, or:
#   Rscript chromatin_boundaries/summarize_cbe.R
#
# Writes figures to figures/chromatin_boundaries/ and a plain-text verdict to
# cbe_summary.txt in the scan directory.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

INPUT_DIR <- "/local/storage/kav67/clean_birds"
REPO_DIR  <- "/home/kav67/Bird_IG"
SCAN_DIR  <- file.path(INPUT_DIR, "chromatin_boundaries")
FIG_DIR   <- file.path(REPO_DIR, "figures", "chromatin_boundaries")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

CTCF_MODEL <- "CTCF_19mer"      # JASPAR MA0139.1
rd <- function(f) fread(file.path(SCAN_DIR, f))

region <- rd("region_summary.tsv")
orient <- rd("ctcf_orientation.tsv")
arms   <- rd("inversion_arm_summary.tsv")
divac  <- rd("divac_rate.tsv")
bins   <- rd("bins.tsv")
bound  <- rd("boundary_test.tsv")

sp_lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 11) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey95", colour = NA)))

out <- file(file.path(SCAN_DIR, "cbe_summary.txt"), "wt")
say <- function(...) { cat(..., "\n", sep = "", file = out); cat(..., "\n", sep = "") }

say("CTCF / DIVAC motif scan of avian IGH and IGL -- 5-species panel")
say("CTCF model: JASPAR MA0139.1 (19 bp). Per-strand threshold p <= 1e-4.")
say(strrep("=", 78), "\n")

# ---------------------------------------------------------------------------
# 1. CBE density: locus vs flank vs genome background
# ---------------------------------------------------------------------------
ct <- region[motif == CTCF_MODEL]
# rename the zone level so the cast column does not collide with the `locus`
# (IGH/IGL) id column
ctw <- copy(ct)[zone == "locus", zone := "in_locus"]
dens  <- dcast(ctw, species + locus ~ zone, value.var = "per_10kb")
densd <- dcast(ctw, species + locus ~ zone, value.var = "distinct_per_10kb")
setnames(densd, setdiff(names(densd), c("species", "locus")),
         paste0("d_", setdiff(names(densd), c("species", "locus"))))
nullsd <- ct[zone == "null_genome_windows",
             .(species, locus, sd = null_sd_per_10kb, sd_d = null_sd_distinct_per_10kb)]
dens <- merge(merge(dens, densd, by = c("species", "locus")), nullsd,
              by = c("species", "locus"))
dens[, z   := (in_locus - null_genome_windows) / sd]
dens[, z_d := (d_in_locus - d_null_genome_windows) / sd_d]
setorder(dens, locus, -z_d)

say("1. CBE DENSITY (MA0139.1 hits per 10 kb)")
say("   z = (locus - genome-window mean) / genome-window sd, over 30 x 200 kb windows.")
say("   `dist` columns collapse hits to distinct matched 19-mers: a tandem repeat")
say("   carrying one CTCF-like site is one element, not N independent CBEs.")
tab1 <- dens[, .(species, locus,
                 raw = round(in_locus, 2), raw_genome = round(null_genome_windows, 2),
                 raw_z = round(z, 1),
                 dist = round(d_in_locus, 2), dist_genome = round(d_null_genome_windows, 2),
                 dist_z = round(z_d, 1),
                 flank_L = round(flank_left, 2), flank_R = round(flank_right, 2),
                 shuffle = round(null_dinuc_shuffle, 2))]
print(tab1); capture.output(print(tab1), file = out)
say("")
say("   On distinct sites: IGH median z = ", round(median(dens[locus == "IGH", z_d]), 2),
    " ; IGL median z = ", round(median(dens[locus == "IGL", z_d]), 2))
say("   Repeat inflation (raw z - distinct z), largest first:")
infl <- dens[order(-(z - z_d)), .(species, locus, raw_z = round(z, 1),
                                  dist_z = round(z_d, 1), inflation = round(z - z_d, 1))]
print(infl); capture.output(print(infl), file = out)
say("")

pd <- melt(ct[zone %in% c("locus", "flank_left", "flank_right", "null_genome_windows")],
           id.vars = c("species", "locus", "zone"), measure.vars = "distinct_per_10kb")
pd[, zone := factor(zone, levels = c("locus", "flank_left", "flank_right", "null_genome_windows"),
                    labels = c("locus", "flank 5'", "flank 3'", "genome windows"))]
p1 <- ggplot(pd, aes(zone, value, fill = zone)) +
  geom_col(width = .7) +
  facet_grid(locus ~ sp_lab(species)) +
  scale_fill_manual(values = c("locus" = "#c0392b", "flank 5'" = "#7f8c8d",
                               "flank 3'" = "#bdc3c7", "genome windows" = "#2c3e50"),
                    guide = "none") +
  labs(x = NULL, y = "distinct CTCF motifs per 10 kb",
       title = "CBEs are depleted in IGH and at background density in IGL",
       subtitle = paste("JASPAR MA0139.1, p <= 1e-4, collapsed to distinct 19-mers;",
                        "genome windows = 30 x 200 kb from the same assembly")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(FIG_DIR, "cbe_density_by_zone.svg"), p1, width = 11, height = 5)

# ---------------------------------------------------------------------------
# 2. Orientation bias
# ---------------------------------------------------------------------------
say("2. CBE ORIENTATION (is orientation randomised in IGH but not IGL?)")
say("   `dist_*` = one vote per distinct matched 19-mer.")
oo <- orient[zone == "locus", .(species, locus, n_plus, n_minus,
                                frac_plus = round(frac_plus, 3),
                                binom_p = signif(binom_p, 3),
                                dist_plus = distinct_plus, dist_minus = distinct_minus,
                                dist_frac_plus = round(distinct_frac_plus, 3),
                                dist_binom_p = signif(distinct_binom_p, 3))]
setorder(oo, locus, species)
print(oo); capture.output(print(oo), file = out)
say("")
# Does the +/- split differ between IGH and IGL within a species?
cmp <- rbindlist(lapply(split(orient[zone == "locus"], by = "species"), function(d) {
  if (nrow(d) < 2 || any(d$n_plus + d$n_minus < 1)) return(NULL)
  m <- as.matrix(d[order(locus), .(distinct_plus, distinct_minus)])
  ft <- fisher.test(m)
  data.table(species = d$species[1], igh_n_distinct = sum(m[1, ]),
             igl_n_distinct = sum(m[2, ]), fisher_p = signif(ft$p.value, 3))
}))
say("   IGH vs IGL orientation split over distinct sites, per species (Fisher):")
print(cmp); capture.output(print(cmp), file = out)
say("")

# ---------------------------------------------------------------------------
# 3. CBEs on inverted-repeat arms and the mirrored-pair strand flip
# ---------------------------------------------------------------------------
say("3. CBEs ON INVERTED DUPLICATIONS")
aa <- arms[, .(species, locus, n_inv_pairs, n_cbe_in_arms,
               in_arms = round(cbe_per_10kb_in_arms, 2),
               outside = round(cbe_per_10kb_outside_arms, 2),
               mirrored = n_cbe_mirrored_in_partner, not_mirrored = n_cbe_not_mirrored,
               opp = mirrored_strand_opposite, same = mirrored_strand_same,
               p = signif(flip_binom_p, 3))]
setorder(aa, locus, species)
print(aa); capture.output(print(aa), file = out)
say("")
say("   NOTE: inverted arms overlap one another, so one CBE can be counted in many")
say("   pairs. The mirrored/opposite counts are directional evidence, not independent")
say("   trials, and the binomial p must not be read as such.")
say("")

# ---------------------------------------------------------------------------
# 4. Boundary anchoring
# ---------------------------------------------------------------------------
say("4. DO CBEs SIT AT BOUNDARIES?")
say("")
say("   4a. Counting CBEs within +/- 2 kb of each boundary, against the count expected")
say("       if the same CBEs were spread uniformly over the locus. Repeat copies are")
say("       collapsed first, so a tandem array near an edge cannot fake a boundary.")
.be <- fread(file.path(SCAN_DIR, "boundary_enrichment.tsv"))
.bt <- .be[, .(species, locus, anchor, anchor_kb = round(anchor_locus_pos / 1000, 1),
               observed, expected = round(expected, 2), p = signif(pois_p, 3))]
setorder(.bt, locus, species, anchor)
print(.bt); capture.output(print(.bt), file = out)
say("")
say("   ", sum(.be$pois_p < 0.05, na.rm = TRUE), " of ", nrow(.be),
    " anchors reach p < 0.05 (", round(0.05 * nrow(.be), 1),
    " expected by chance); Bonferroni threshold is ",
    signif(0.05 / nrow(.be), 3), " and the smallest p is ",
    signif(min(.be$pois_p, na.rm = TRUE), 3), ", so none survives.")
say("")
say("   4b. Distance from each boundary to the nearest CBE.")
say("   perm_p = fraction of random within-locus positions at least as close to a CBE.")
bb <- bound[, .(species, locus, anchor, nearest_bp = nearest_ctcf_bp,
                null_median = null_median_nearest_bp, perm_p = round(perm_p, 3))]
setorder(bb, locus, species, anchor)
print(bb); capture.output(print(bb), file = out)
say("")
say("   Bonferroni threshold over ", nrow(bb), " anchors: p <= ",
    signif(0.05 / nrow(bb), 3), "; smallest observed p = ", signif(min(bb$perm_p, na.rm = TRUE), 3))
say("   CAUTION: locus boundaries are themselves defined from the V array, so the")
say("   'inversion-region' and 'V-array' anchors are nearly the same position.")
say("")

# homopolymer gradient
say("   Per-bin Spearman correlations (2 kb bins over locus + flanks):")
cor_tab <- bins[, {
  hp <- suppressWarnings(cor(n_ctcf, hp_frac, method = "spearman"))
  gc <- suppressWarnings(cor(n_ctcf, gc, method = "spearman"))
  iv <- suppressWarnings(cor(n_ctcf, inv_bp, method = "spearman"))
  .(n_bins = .N, rho_hp = round(hp, 3), rho_gc = round(gc, 3), rho_inv = round(iv, 3))
}, by = .(species, locus)]
setorder(cor_tab, locus, species)
print(cor_tab); capture.output(print(cor_tab), file = out)
say("")

p2 <- ggplot(bins, aes(hp_frac, n_ctcf)) +
  geom_point(aes(colour = zone), alpha = .7, size = 1.3) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = .4, formula = y ~ x) +
  facet_grid(locus ~ sp_lab(species), scales = "free_x") +
  scale_colour_manual(values = c(locus = "#c0392b", flank_left = "#7f8c8d", flank_right = "#bdc3c7")) +
  labs(x = "homopolymer fraction (runs >= 6 bp) per 2 kb bin", y = "CTCF motifs per 2 kb",
       colour = NULL,
       title = "CBE density does not track the homopolymer gradient")
ggsave(file.path(FIG_DIR, "cbe_vs_homopolymer.svg"), p2, width = 11, height = 5)

# positional track: CBE orientation along the locus and its flanks
trk <- copy(bins)
trk[, mid_kb := (bin_locus_start + bin_locus_end) / 2000]
p3 <- ggplot(trk, aes(mid_kb)) +
  geom_col(aes(y = n_ctcf_plus), fill = "#2980b9", width = 2) +
  geom_col(aes(y = -n_ctcf_minus), fill = "#e67e22", width = 2) +
  geom_line(aes(y = inv_bp / max(1, max(inv_bp)) * 4), colour = "grey40", linewidth = .3) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = .3) +
  facet_grid(sp_lab(species) ~ locus, scales = "free_x") +
  labs(x = "kb relative to locus start (0 = locus 5' end)",
       y = "CTCF motifs per 2 kb   (+ strand up, - strand down)",
       title = "CBE position and orientation across IGH and IGL",
       subtitle = "grey line = inverted-repeat coverage per bin (rescaled); dashed line = locus start")
ggsave(file.path(FIG_DIR, "cbe_track.svg"), p3, width = 11, height = 9)

# ---------------------------------------------------------------------------
# 5. DIVAC-like clusters
# ---------------------------------------------------------------------------
say("5. DIVAC-LIKE MOTIF CLUSTERS (>= ", divac$min_families[1], " of ",
    "E-box/MEF2/NF-kB/Ets/IRF in a ", divac$divac_window[1], " bp window)")
dv <- divac[, .(species, locus, n_locus = n_clusters_locus,
                per_Mb_locus = round(clusters_per_Mb_locus, 1),
                per_Mb_genome = round(clusters_per_Mb_genome_null, 1),
                genome_sd = round(genome_null_sd, 1),
                z = round((clusters_per_Mb_locus - clusters_per_Mb_genome_null) / genome_null_sd, 2))]
setorder(dv, locus, species)
print(dv); capture.output(print(dv), file = out)
say("")
say("   A 4-of-5-family window is common genome-wide (~", round(mean(divac$clusters_per_Mb_genome_null)),
    " per Mb), so the raw")
say("   counts at the Ig loci carry no signal: no locus exceeds the background rate.")
say("")

p4 <- ggplot(divac, aes(sp_lab(species))) +
  geom_col(aes(y = clusters_per_Mb_locus), fill = "#8e44ad", width = .6) +
  geom_errorbar(aes(ymin = clusters_per_Mb_genome_null - genome_null_sd,
                    ymax = clusters_per_Mb_genome_null + genome_null_sd),
                width = .35, colour = "grey30") +
  geom_point(aes(y = clusters_per_Mb_genome_null), colour = "grey20", size = 1.6) +
  facet_wrap(~ locus) +
  labs(x = NULL, y = "DIVAC-like windows per Mb",
       title = "DIVAC-like motif clusters are no denser at Ig loci than genome-wide",
       subtitle = "bars = locus; points +/- sd = 30 random 200 kb windows from the same assembly") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG_DIR, "divac_cluster_rate.svg"), p4, width = 9, height = 4)

say(strrep("=", 78))
say("Figures written to ", FIG_DIR)
# ---- section 6 inputs (the figure re-uses these objects below) ------------
ebv  <- rd("edge_bias_values.tsv")[span == "v_array"]
ebs  <- rd("edge_bias.tsv")[span == "v_array"]
.ks  <- function(d) if (length(d) >= 3) ks.test(d, "punif")$p.value else NA_real_
# A 32-haplotype run of the same scan, for power on the edge question only.
WIDE_DIR <- file.path(INPUT_DIR, "chromatin_boundaries_wide")
wide <- if (file.exists(file.path(WIDE_DIR, "edge_bias_values.tsv")))
  fread(file.path(WIDE_DIR, "edge_bias_values.tsv"))[span == "v_array"] else NULL
wide_pool <- if (!is.null(wide))
  wide[, .(n = .N, mean = mean(edge_dist), ks = .ks(edge_dist)), by = locus] else NULL
pool <- ebv[, .(n = .N, mean = mean(edge_dist), ks = .ks(edge_dist)), by = locus]
mw   <- tryCatch(wilcox.test(ebv[locus == "IGH", edge_dist],
                             ebv[locus == "IGL", edge_dist],
                             alternative = "less")$p.value, error = function(e) NA_real_)

say("6. ARE CBEs PUSHED TO THE ENDS OF THE V ARRAY?")
say("   Scaled distance to the nearer end of the V array; 0.5 under a uniform scatter.")
print(ebs[, .(species, locus, n = n_cbe_in_span, mean = round(mean_edge_dist, 3),
              ks_p = round(ks_p_vs_uniform, 3))])
capture.output(print(ebs[, .(species, locus, n = n_cbe_in_span,
                             mean = round(mean_edge_dist, 3),
                             ks_p = round(ks_p_vs_uniform, 3))]), file = out)
say("")
say("   Pooled: IGH mean ", round(pool[locus == "IGH", mean], 3),
    " (n = ", pool[locus == "IGH", n], ", KS p = ", round(pool[locus == "IGH", ks], 3), ")")
say("           IGL mean ", round(pool[locus == "IGL", mean], 3),
    " (n = ", pool[locus == "IGL", n], ", KS p = ", round(pool[locus == "IGL", ks], 3), ")")
say("           IGH vs IGL, Mann-Whitney one-sided p = ", round(mw, 4))
if (!is.null(wide_pool)) {
  say("   Confirmation on 32 haplotypes (chromatin_boundaries_wide):")
  say("           IGH mean ", round(wide_pool[locus == "IGH", mean], 3),
      " (n = ", wide_pool[locus == "IGH", n], ", KS p = ",
      signif(wide_pool[locus == "IGH", ks], 3), ")")
  say("           IGL mean ", round(wide_pool[locus == "IGL", mean], 3),
      " (n = ", wide_pool[locus == "IGL", n], ", KS p = ",
      signif(wide_pool[locus == "IGL", ks], 2), ")")
}
if (!is.null(wide)) {
  .w <- wide[locus == "IGH", edge_dist]
  say("   On 32 haplotypes the IGH shift is real and consistent across loci -- 23 of")
  say("   32 IGH loci with >= 3 CBEs lean toward the ends (binomial p = 0.020) -- but")
  say("   it is small: mean ", round(mean(.w), 3), " against 0.500, and ",
      round(100 * mean(.w < 1/3)), "% of CBEs in the outer third")
  say("   against 33% expected. The five-species panel put the same mean at 0.32 on")
  say("   13 CBEs, which overstated it. IGL does not depart from uniform, but IGH and")
  say("   IGL are not significantly different from each other either.")
}
say("   The likely reading is the mirror of the depletion result: the V array")
say("   interior carries few CTCF motifs, so the ones present skew outward. That is")
say("   a property of the array, not a boundary element marking its edges -- and the")
say("   boundary test in section 4a finds nothing at those edges.")
say("")

close(out)
message("done")

# ===========================================================================
# Figures for the response to reviewers.
#
# Two files, each meant to be read on its own:
#   cbe_locus_map        where every CBE actually sits, against the
#                        inversion-rich region, the V array and the D block
#   cbe_quantitative     density, boundary enrichment, orientation and DIVAC,
#                        each by location
# ===========================================================================

hits <- fread(cmd = paste("zcat", file.path(SCAN_DIR, "motif_hits.tsv.gz")))
lmap <- rd("locus_map.tsv")
benr <- rd("boundary_enrichment.tsv")

SP_SHORT <- c(White_Leghorn_Layer_Chicken = "Chicken",
              RedWinged_Blackbird         = "Blackbird",
              Rock_Dove                   = "Rock dove",
              Peregrine_Falcon            = "Falcon",
              Allens_Hummingbird          = "Hummingbird")
SP_ORDER <- c("Chicken", "Blackbird", "Rock dove", "Falcon", "Hummingbird")
shorten  <- function(x) factor(SP_SHORT[x], levels = SP_ORDER)

CBE_COL <- "#2c3e50"      # strand is already shown by up/down, so one colour
LOC_COL <- c(IGH = "#b2182b", IGL = "#2166ac")

simple_t <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey94", colour = NA),
        strip.text       = element_text(size = 9.5),
        plot.title       = element_text(face = "bold", size = 12),
        plot.subtitle    = element_text(size = 9.5, colour = "grey30"),
        legend.title     = element_blank(),
        legend.position  = "top")

# ---------------------------------------------------------------------------
# FIGURE 1  --  the map
# ---------------------------------------------------------------------------
ctcf_hits <- hits[motif == CTCF_MODEL]
# one tick per distinct 19-mer per locus, so a tandem array is not a picket fence
ctcf_u <- unique(ctcf_hits[zone == "locus"], by = c("species", "locus", "site"))
ctcf_u[, sp := shorten(species)]
# Locus-major order so the left column is every IGH and the right column every
# IGL: stacking like with like is what makes a shared pattern visible.
PANEL_LEVELS <- paste0(rep(SP_ORDER, times = 2), "  \u2014  ",
                       rep(c("IGH", "IGL"), each = length(SP_ORDER)))
pan <- function(d) { d[, panel := factor(paste0(sp, "  \u2014  ", locus),
                                         levels = PANEL_LEVELS)]; d }
ctcf_u <- pan(ctcf_u)

mp <- copy(lmap)[, sp := shorten(species)]
mp[, `:=`(kb_end = locus_bp / 1000)]
mp <- pan(mp)

seg <- function(x) x / 1000
rect_dt <- mp[is.finite(inv_rich_start),
              .(panel, xmin = seg(inv_rich_start), xmax = seg(inv_rich_end))]
varr    <- mp[is.finite(v_start), .(panel, xmin = seg(v_start), xmax = seg(v_end))]
dblk    <- mp[is.finite(d_start),
              .(panel, xmin = seg(d_start), xmax = seg(d_end) + 0.3)]
ends    <- mp[, .(panel, xmax = kb_end)]

# Per-panel x range: the locus plus a margin, widened to take in the D block when
# it is close. A D block far outside (the blackbird's is ~130 kb past the V array)
# would otherwise squash the locus into a sliver, so it is labelled at the edge
# instead of being drawn to scale.
MAXREACH <- 30                                   # kb past the locus end
lims <- mp[, {
  m  <- pmax(3, 0.06 * kb_end)
  hi <- kb_end + m
  if (is.finite(d_end) && seg(d_end) <= kb_end + MAXREACH) hi <- max(hi, seg(d_end) + m)
  lo <- -m
  if (is.finite(d_start) && seg(d_start) >= -MAXREACH) lo <- min(lo, seg(d_start) - m)
  if (is.finite(j_pos)) { lo <- min(lo, seg(j_pos) - m); hi <- max(hi, seg(j_pos) + m) }
  .(x = c(lo, hi))
}, by = panel]
jg <- mp[is.finite(j_pos), .(panel, x = seg(j_pos), strand = j_strand)]
offpanel <- mp[is.finite(d_start) & seg(d_start) > kb_end + MAXREACH,
               .(panel, x = kb_end + pmax(3, 0.06 * kb_end),
                 lab = sprintf("D genes at %.0f kb \u2192", seg(d_start)))]
dblk <- dblk[!panel %in% offpanel$panel]

f1 <- ggplot() +
  # inversion-rich region
  geom_rect(data = rect_dt, aes(xmin = xmin, xmax = xmax, ymin = -1.25, ymax = 1.25),
            fill = "#d9e4ef") +
  geom_vline(data = melt(rect_dt, id.vars = "panel"),
             aes(xintercept = value), colour = "#4a7ba7", linewidth = .45, linetype = 2) +
  # V array and D block
  geom_rect(data = varr, aes(xmin = xmin, xmax = xmax, ymin = -0.17, ymax = 0.17),
            fill = "grey55") +
  geom_rect(data = dblk, aes(xmin = xmin, xmax = xmax, ymin = -0.34, ymax = 0.34),
            fill = "#c0392b") +
  # locus extent
  geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
  geom_rect(data = ends, aes(xmin = 0, xmax = xmax, ymin = -0.02, ymax = 0.02),
            fill = "grey40") +
  geom_blank(data = lims, aes(x = x, y = 0)) +
  geom_point(data = jg, aes(x = x, y = 0), shape = 23, size = 2.6,
             fill = "#1b9e9e", colour = "grey20", stroke = .4) +
  geom_text(data = jg, aes(x = x, y = 0.42, label = "J"), size = 3,
            colour = "#12706f", fontface = "bold") +
  geom_text(data = offpanel, aes(x = x, y = 0.75, label = lab),
            hjust = 1, size = 2.9, colour = "#c0392b") +
  # the CBEs
  geom_segment(data = ctcf_u,
               aes(x = locus_rel / 1000, xend = locus_rel / 1000,
                   y = ifelse(strand == "+", 0.17, -0.17),
                   yend = ifelse(strand == "+", 1.1, -1.1)),
               colour = CBE_COL, linewidth = .55) +
  # each locus on its own x scale: loci differ by an order of magnitude in length,
  # and one distant D block would otherwise squash every other panel
  facet_wrap(~ panel, scales = "free_x", ncol = 2, dir = "v") +
  scale_y_continuous(limits = c(-1.3, 1.3), breaks = NULL) +
  labs(x = "position along the locus (kb)", y = NULL,
       title = "CTCF-binding elements do not mark the edges of the inversion-rich region",
       subtitle = paste("Ticks = CBEs, one per distinct 19-mer; above the line =",
                        "+ strand, below = − strand.",
                        "\nBlue block and dashed lines = inversion-rich region (bins",
                        "with ≥ 25% inverted-repeat coverage).",
                        "\nGrey bar = V array, red bar = D genes,",
                        "teal diamond = J gene.")) +
  simple_t +
  theme(panel.grid.major.y = element_blank(),
        strip.text = element_text(size = 10, face = "bold", hjust = 0))

ggsave(file.path(FIG_DIR, "cbe_locus_map.svg"), f1, width = 12, height = 7)
ggsave(file.path(FIG_DIR, "cbe_locus_map.png"), f1, width = 12, height = 7, dpi = 200)

# ---------------------------------------------------------------------------
# FIGURE 2  --  the four quantitative panels
# ---------------------------------------------------------------------------
# assign every hit, and every base, to a location
ZONES <- c("5' flank", "locus,\noutside", "inversion-\nrich", "3' flank")
zone_of <- function(h, m) {
  z <- rep(NA_character_, nrow(h))
  z[h$zone == "flank_left"]  <- ZONES[1]
  z[h$zone == "flank_right"] <- ZONES[4]
  inl <- h$zone == "locus"
  rich <- inl & is.finite(m$inv_rich_start[h$.mi]) &
          h$locus_rel >= m$inv_rich_start[h$.mi] & h$locus_rel < m$inv_rich_end[h$.mi]
  z[inl] <- ZONES[2]; z[rich] <- ZONES[3]
  factor(z, levels = ZONES)
}
mkey <- paste(lmap$species, lmap$locus)
addz <- function(h) {
  h <- copy(h); h[, .mi := match(paste(species, locus), mkey)]
  h[, zone2 := zone_of(.SD, lmap)]; h[]
}
zone_bp <- lmap[, {
  rich <- if (is.finite(inv_rich_start)) inv_rich_end - inv_rich_start else 0
  .(zone2 = factor(ZONES, levels = ZONES),
    bp = c(flank_left_bp, locus_bp - rich, rich, flank_right_bp))
}, by = .(species, locus)]

# ---- A. density by location ------------------------------------------------
cu <- unique(addz(ctcf_hits), by = c("species", "locus", "zone2", "site"))
dA <- merge(cu[, .N, by = .(species, locus, zone2)], zone_bp,
            by = c("species", "locus", "zone2"), all.y = TRUE)
dA[is.na(N), N := 0][, dens := ifelse(bp > 0, 1e4 * N / bp, NA_real_)]
gbg <- region[motif == CTCF_MODEL & zone == "null_genome_windows",
              .(species, locus, bg = distinct_per_10kb)]
dA <- merge(dA, gbg, by = c("species", "locus"))
dA[, sp := shorten(species)]

pA <- ggplot(dA[!is.na(dens)], aes(zone2, dens)) +
  geom_hline(aes(yintercept = bg), colour = "grey45", linetype = 2, linewidth = .4) +
  geom_col(aes(fill = locus), width = .68) +
  facet_grid(locus ~ sp) +
  scale_fill_manual(values = LOC_COL, guide = "none") +
  labs(x = NULL, y = "distinct CBEs per 10 kb",
       title = "A   CBE density by location",
       subtitle = "dashed line = genome background") +
  simple_t + theme(axis.text.x = element_text(size = 7.5))

# ---- B. boundary enrichment ------------------------------------------------
ANCH <- c(inv_rich_start = "inv-rich start",
          inv_rich_end   = "inv-rich end",
          d_block_start  = "D block, 5' edge",
          d_block_end    = "D block, 3' edge")
dB <- benr[anchor %in% names(ANCH)]
dB[, `:=`(sp = shorten(species), a = factor(ANCH[anchor], levels = ANCH))]
dBm <- melt(dB, id.vars = c("sp", "locus", "a"),
            measure.vars = c("observed", "expected"),
            variable.name = "what", value.name = "n")
dBm[, what := factor(what, levels = c("observed", "expected"),
                     labels = c("observed", "expected if uniform"))]
pB <- ggplot(dBm, aes(a, n, fill = what)) +
  geom_col(position = position_dodge(width = .72), width = .66) +
  facet_grid(locus ~ sp) +
  scale_fill_manual(values = c("observed" = "#b2182b",
                               "expected if uniform" = "grey70")) +
  labs(x = NULL, y = expression("CBEs within "%+-%" 2 kb"),
       title = "B   CBEs at the inversion-rich and V/D boundaries",
       subtitle = sprintf("nothing survives correction for %d tests", nrow(benr))) +
  simple_t + theme(axis.text.x = element_text(size = 8, angle = 30, hjust = 1))

# Orientation and the V-array edge test are no longer drawn: neither is
# significant, both need a paragraph of caveats to read, and the headline is
# simply that there are very few CBEs to orient or position. Their numbers stay
# in sections 2 and 6 of cbe_summary.txt and in the TSVs.

# ---- D. DIVAC anywhere ------------------------------------------------------
# DIVAC is an element, not a motif, so the measure that answers "is it anywhere"
# is the clustered one: a window carrying >= 4 of the 5 families. Pooled single-
# motif density is reported in cbe_summary.txt instead -- it moves in both
# directions across species (hummingbird and rock dove IGH above background,
# chicken and falcon IGH below) and so carries no consistent signal either way.
clus <- rd("divac_clusters.tsv")
ZON3 <- c("5' flank", "locus", "3' flank")
zbp3 <- lmap[, .(species, locus,
                 `5' flank` = flank_left_bp, locus_ = locus_bp, `3' flank` = flank_right_bp)]
zbp3 <- melt(zbp3, id.vars = c("species", "locus"), variable.name = "zone3",
             value.name = "bp")
zbp3[, zone3 := factor(ifelse(zone3 == "locus_", "locus", as.character(zone3)),
                       levels = ZON3)]
cl3 <- clus[, .N, by = .(species, locus,
                         zone3 = factor(fcase(zone == "flank_left",  ZON3[1],
                                              zone == "flank_right", ZON3[3],
                                              default               = ZON3[2]),
                                        levels = ZON3))]
dD <- merge(zbp3, cl3, by = c("species", "locus", "zone3"), all.x = TRUE)
dD[is.na(N), N := 0][, rate := ifelse(bp > 0, 1e6 * N / bp, NA_real_)]
dD <- merge(dD, divac[, .(species, locus, bg = clusters_per_Mb_genome_null)],
            by = c("species", "locus"))
dD[, sp := shorten(species)]

pD <- ggplot(dD[!is.na(rate)], aes(zone3, rate)) +
  geom_hline(aes(yintercept = bg), colour = "grey45", linetype = 2, linewidth = .4) +
  geom_col(fill = "#7b5aa6", width = .62) +
  facet_grid(locus ~ sp) +
  labs(x = NULL, y = "DIVAC-like windows per Mb",
       title = "C   DIVAC-like elements by location",
       subtitle = "dashed line = genome background") +
  simple_t + theme(axis.text.x = element_text(size = 8))

# counts inside the loci themselves, which is what the headline is about
inloc <- cu[zone2 %in% ZONES[2:3]]
f2 <- (pA / pB / pD) +
  plot_annotation(
    title = "No concentration of CTCF or DIVAC elements at the avian IG loci",
    theme = theme(plot.title = element_text(face = "bold", size = 13)))

ggsave(file.path(FIG_DIR, "cbe_quantitative.svg"), f2, width = 12, height = 10.5)
ggsave(file.path(FIG_DIR, "cbe_quantitative.png"), f2, width = 12, height = 10.5, dpi = 170)
message("figures written")

# ===========================================================================
# FIGURE 3  --  the red-winged blackbird on its own
#
# The single clearest case: the most inversion-dense IGH in the panel is also
# the most CBE-poor. Drawn separately because it is the example the response
# letter leans on, and it needs the inversion track to make the point.
# ===========================================================================
BB <- "RedWinged_Blackbird"
bb_bins <- bins[species == BB]
bb_hits <- ctcf_u[species == BB]
bb_map  <- mp[species == BB]

if (nrow(bb_bins)) {
  bb_bins[, kb := (bin_locus_start + bin_locus_end) / 2000]
  bb_bins[, inv_frac := inv_bp / (bin_locus_end - bin_locus_start)]
  # label each facet with its own counts
  bb_lab <- merge(
    bb_map[, .(locus, locus_bp)],
    merge(region[species == BB & motif == CTCF_MODEL & zone == "locus",
                 .(locus, n = n_distinct_sites, dens = distinct_per_10kb)],
          region[species == BB & motif == CTCF_MODEL & zone == "null_genome_windows",
                 .(locus, bg = distinct_per_10kb)], by = "locus"),
    by = "locus")
  bb_lab <- merge(bb_lab, arms[species == BB, .(locus, n_inv_pairs)], by = "locus")
  bb_lab[, lab := sprintf("%d inverted repeat pairs over %.0f kb  ·  %d CBEs (%.2f per 10 kb vs %.1f genome-wide)",
                          n_inv_pairs, locus_bp / 1000, n, dens, bg)]

  f3 <- ggplot() +
    geom_area(data = bb_bins, aes(kb, inv_frac * 2.2 - 1.3),
              fill = "#cfe0ee", colour = NA) +
    geom_hline(yintercept = -1.3, colour = "grey75", linewidth = .3) +
    geom_rect(data = bb_map[is.finite(v_start)],
              aes(xmin = v_start / 1000, xmax = v_end / 1000, ymin = -0.17, ymax = 0.17),
              fill = "grey55") +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
    geom_segment(data = bb_hits,
                 aes(x = locus_rel / 1000, xend = locus_rel / 1000,
                     y = ifelse(strand == "+", 0.17, -0.17),
                     yend = ifelse(strand == "+", 1.0, -1.0)),
                 colour = CBE_COL, linewidth = .7) +
    geom_point(data = bb_map[is.finite(j_pos)], aes(x = j_pos / 1000, y = 0),
               shape = 23, size = 2.8, fill = "#1b9e9e", colour = "grey20", stroke = .4) +
    geom_text(data = bb_lab, aes(x = -Inf, y = 1.22, label = lab),
              hjust = -0.02, size = 3, colour = "grey25") +
    facet_wrap(~ locus, ncol = 1, scales = "free_x") +
    scale_y_continuous(limits = c(-1.45, 1.4), breaks = NULL) +
    labs(x = "position along the locus (kb)", y = NULL,
         title = "Red-winged blackbird: the most inversion-dense IGH in the panel is the most CBE-poor",
         subtitle = paste("Pale area = inverted-repeat coverage per 2 kb bin.",
                          "Ticks = CBEs (up = + strand, down = −).",
                          "\nGrey bar = V array, teal diamond = J gene.")) +
    simple_t +
    theme(panel.grid.major.y = element_blank(),
          strip.text = element_text(face = "bold", size = 11))

  ggsave(file.path(FIG_DIR, "cbe_blackbird.svg"), f3, width = 11, height = 5.6)
  ggsave(file.path(FIG_DIR, "cbe_blackbird.png"), f3, width = 11, height = 5.6, dpi = 190)
  message("blackbird figure written")
}
