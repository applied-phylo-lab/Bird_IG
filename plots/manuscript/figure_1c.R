# Figure 1C -- distributions of locus length, V gene count, strand bias,
# inversion length and inversion coverage, beside the phylolm scatter.
#
# Run data_prep/build_iroki_annotation.R first; it writes the input table.
# Figures are exported by hand for the manuscript -- the ggsave call at the bottom
# is for unattended reproduction, not final artwork.

library(data.table)
library(dplyr)
library(ggplot2)
library(ape)
library(phylolm)
library(patchwork)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# ---- switches for the phylolm panel -----------------------------------------
# Covariates to add to the panel's model alongside num_inversions. Empty =
# the published figure (NumV ~ num_inversions). Raised in review: does the
# inversion slope survive controlling for how much sequence there was to find
# inversions in, and for how well the locus is assembled?
#
#   locus_frac_main  fraction of the haplotype's IGH V genes on the contig this
#                    panel actually analyses (summary_features.csv). NOTE this
#                    variable is bimodal, not continuous: 85% of haplotypes sit
#                    at exactly 1.0 and the rest between 0.34 and 0.79, so as a
#                    covariate it behaves as a dummy for the split loci and its
#                    coefficient carries a very wide interval. Prefer
#                    COMPLETE_LOCI_ONLY below for a cleaner answer.
#   locus_length     log length of the extracted IGH locus (total_seq_length).
#                    The covariate that actually moves beta.
#   contig_length    log length of the carrying contig (EndPos / RelEnd). Costs
#                    one file read per haplotype, so it is only read if asked for.
#   igh_num_contigs  how many contigs the IGH locus spans.
#   igh_assigned     IGH on a named chromosome (1) or an unplaced contig (0).
#
# The full model comparison lives in plots/fig1f_covariate_check.R; this switch
# exists so the figure itself can be redrawn with a covariate in the model.
PHYLO_COVARIATES <- character(0)   # c("locus_frac_main") to model it instead -- see the note below

# Instead of (or as well as) a covariate, drop the species whose IGH locus is not
# fully on the analysed contig. A cleaner control than locus_frac_main because it
# removes the partial measurements rather than modelling them.
COMPLETE_LOCI_ONLY <- TRUE

.allowed_cov <- c("locus_frac_main", "locus_length", "contig_length",
                  "igh_num_contigs", "igh_assigned")
if (!all(PHYLO_COVARIATES %in% .allowed_cov))
  stop("PHYLO_COVARIATES must be among: ", paste(.allowed_cov, collapse = ", "))

# Figure name records the choice, the way mindir_tree.R records its aggregation,
# so a covariate run never silently overwrites the published panel.
.fig_tag <- paste0(
  if (length(PHYLO_COVARIATES)) paste0("_cov-", paste(PHYLO_COVARIATES, collapse = "-")) else "",
  if (COMPLETE_LOCI_ONLY) "_completeloci" else "")

# Six-bar table from data_prep/build_iroki_annotation.R. The five-bar
# iroki_annotation.tsv has no strand column, so the strand panel needs this one.
annotation_iroki <- fread(file.path(INPUT_DIR,
                                    sprintf("annotation_iroki_strand%s.tsv", TABLE_SUFFIX)))

colnames(annotation_iroki) <- c("name", "locus_length", "V_number", "strand",
                                "inversion_length", "inversion_number",
                                "fraction_inversions",
                                "bar1_color", "bar2_color", "bar3_color",
                                "bar4_color", "bar5_color", "bar6_color")

# iroki draws bars leftwards so the builder negates every height; flip them back.
annotation_iroki$locus_length        <- annotation_iroki$locus_length * -1
annotation_iroki$V_number            <- annotation_iroki$V_number * -1
annotation_iroki$strand              <- annotation_iroki$strand * -1
annotation_iroki$inversion_length    <- annotation_iroki$inversion_length * -1
annotation_iroki$inversion_number    <- annotation_iroki$inversion_number * -1
annotation_iroki$fraction_inversions <- annotation_iroki$fraction_inversions * -1 * 100


# Create plots

p_locus <- ggplot(annotation_iroki, aes(x = locus_length / 1e6)) +
  geom_histogram(bins = 60, fill = "grey") +
  #geom_vline(
  #  xintercept = mean(annotation_iroki$locus_length, na.rm = TRUE) / 1e6,
  #  linetype = "dashed",
  #  size = 0.5
  #) +
  scale_x_continuous(
    breaks = seq(0.5, 2.5, by = 0.5),
  ) +
  labs(
    x = "Locus length (Mbp)",
    y = "Count"
  ) +
  theme_classic()


p_strand <- ggplot(annotation_iroki, aes(x = strand)) +
  geom_histogram(bins = 50, fill = "grey") +
  #geom_vline(xintercept = mean(annotation_iroki$strand, na.rm = TRUE),
  #           linetype = "dashed", size = 0.5) +
  scale_x_continuous(breaks = c(25, 50, 75, 100)) +
  labs(
       x = "Genes on positive strand (%)",
       y = "") +
  theme_classic()


# Function to make histogram with mean line
p_inv_len <-ggplot(annotation_iroki, aes(x = inversion_length)) +
    geom_histogram(bins = 40, fill = "#87b4dc") +
    #geom_vline(xintercept = mean_val, linetype = "dashed", size = 0.5) +
    labs(
      x = "Avg. Inversion Length (bp)",
      y = "Count") +
    theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10))


p_frac_inv <- ggplot(annotation_iroki, aes(x = fraction_inversions)) +
  geom_histogram(bins = 40, fill = "#87b4dc") +
  #geom_vline(xintercept = mean(annotation_iroki$fraction_inversions, na.rm = TRUE),
  #           linetype = "dashed", size = 0.5) +
  scale_x_continuous(
    breaks = c(25, 50, 75, 100)
  ) +coord_cartesian(xlim = c(75, 101))+
  labs(
       x = "V genes in inversion region (%)",
       y = "Count"
       ) +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10))




p_scatter <- ggplot(annotation_iroki, 
                    aes(x = V_number, y = inversion_number)) +
  geom_point(size = 2, alpha = 0.7) +
  labs(title = "V_number vs Inversion_number",
       x = "V_number",
       y = "Inversion_number") +
  theme_classic()


# ---- phylolm panel ----------------------------------------------------------
# p_phylo used to arrive as a global left behind by plots/phylolm_tree.R, so this
# script only worked if that one had been sourced first, in the same session.
# Built here instead so the figure stands alone.
vgp  <- fread(VGP_TABLE)
inv  <- fread(file.path(INPUT_DIR, "inversion_stats.tsv"))
tree <- read.tree(TREE_FILE)
setnames(inv, c("haplotype", "contig"), c("Haplotype", "Contig"))

# NUMV_COL (from _dataset.R) picks the raw call count or the de-mirrored one. It
# is aliased into NumV here, once, so the rest of the panel -- the model formula,
# the axis labels, the reported beta -- is untouched by the choice. The raw count
# counts both halves of every mirrored V gene pair, so it is roughly double the
# real count and unevenly so (kept fraction 0.07-0.80 per haplotype), which is
# why this is not just a change of intercept on the log scale.
if (!NUMV_COL %in% names(vgp)) {
  stop(VGP_TABLE, " has no column '", NUMV_COL, "'")
}
if (!identical(NUMV_COL, "NumV")) vgp[, NumV := get(NUMV_COL)]

per_hap <- vgp %>%
  group_by(LatinName, Haplotype) %>% slice_max(NumV, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  inner_join(inv, by = c("Haplotype", "Contig"))

# Covariate columns, attached per haplotype before the per-species averaging so
# they are measured on the same contig as the V genes and inversions.
if (any(c("locus_frac_main") %in% PHYLO_COVARIATES) || COMPLETE_LOCI_ONLY) {
  .sf <- fread(file.path(INPUT_DIR, "summary_features.csv")) %>%
    filter(Locus == "IGH") %>%
    group_by(Order, Species, Haplotype) %>%
    summarise(.tot = sum(.data[[NUMV_COL]], na.rm = TRUE),
              .main = max(.data[[NUMV_COL]], na.rm = TRUE),
              .groups = "drop") %>%
    mutate(locus_frac_main = ifelse(.tot > 0, .main / .tot, NA_real_)) %>%
    select(Order, Species, Haplotype, locus_frac_main)
  per_hap <- left_join(per_hap, .sf, by = c("Order", "Species", "Haplotype"))
}
if (any(c("igh_num_contigs", "igh_assigned") %in% PHYLO_COVARIATES)) {
  .chrom <- fread(file.path(INPUT_DIR, "ig_chromosome_assignment.tsv"),
                  select = c("Haplotype", "IGH_assignment", "IGH_NumContigs")) %>%
    mutate(igh_num_contigs = IGH_NumContigs,
           igh_assigned = as.numeric(IGH_assignment == "chromosome")) %>%
    select(Haplotype, igh_num_contigs, igh_assigned)
  per_hap <- left_join(per_hap, .chrom, by = "Haplotype")
}
if ("contig_length" %in% PHYLO_COVARIATES) {
  # EndPos is absolute on the contig, RelEnd the same point as a fraction of it.
  .contig_len <- function(order, species, haplotype, contig) {
    p <- file.path(INPUT_DIR, order, species, haplotype, "refined_ig_loci", "summary.csv")
    if (!file.exists(p)) return(NA_real_)
    d <- tryCatch(fread(p), error = function(e) NULL)
    if (is.null(d)) return(NA_real_)
    r <- d[d$Contig == contig & d$Locus == "IGH", ]
    if (nrow(r) == 0 || is.na(r$RelEnd[1]) || r$RelEnd[1] == 0) return(NA_real_)
    as.numeric(r$EndPos[1]) / as.numeric(r$RelEnd[1])
  }
  per_hap <- per_hap %>% rowwise() %>%
    mutate(.contig_bp = .contig_len(Order, Species, Haplotype, Contig)) %>% ungroup()
}

if (COMPLETE_LOCI_ONLY) {
  .before <- nrow(per_hap)
  per_hap <- per_hap %>% filter(!is.na(locus_frac_main), locus_frac_main >= 1)
  message(sprintf("[figure_1c] COMPLETE_LOCI_ONLY: %d of %d haplotypes kept",
                  nrow(per_hap), .before))
}

trait <- per_hap %>%
  group_by(LatinName) %>%
  summarise(NumV            = log(mean(NumV)),
            num_inversions  = log(mean(num_inversions)),
            locus_length    = log(mean(total_seq_length)),
            contig_length   = if (".contig_bp" %in% names(per_hap))
                                log(mean(.contig_bp, na.rm = TRUE)) else NA_real_,
            locus_frac_main = if ("locus_frac_main" %in% names(per_hap))
                                mean(locus_frac_main, na.rm = TRUE) else NA_real_,
            igh_num_contigs = if ("igh_num_contigs" %in% names(per_hap))
                                mean(igh_num_contigs, na.rm = TRUE) else NA_real_,
            igh_assigned    = if ("igh_assigned" %in% names(per_hap))
                                mean(igh_assigned, na.rm = TRUE) else NA_real_,
            .groups = "drop") %>%
  mutate(across(all_of(.allowed_cov), ~ ifelse(is.finite(.x), .x, NA_real_)))

tsp   <- gsub('"', "", tree$tip.label)
trait <- trait[match(tsp, gsub(" ", "_", trait$LatinName)), ]
keep  <- !(is.na(trait$NumV) | is.na(trait$num_inversions))
# A covariate with missing values would otherwise shrink the panel silently.
for (v in PHYLO_COVARIATES) keep <- keep & !is.na(trait[[v]])
trait$tip <- tree$tip.label
trait <- as.data.frame(trait)[keep, ]
rownames(trait) <- trait$tip
phy   <- drop.tip(tree, tree$tip.label[!keep])
trait <- trait[phy$tip.label, ]

.form <- as.formula(paste("NumV ~ num_inversions",
                          paste(c("", PHYLO_COVARIATES), collapse = " + ")))
model <- phylolm(.form, data = trait, phy = phy, model = "lambda")
co    <- summary(model)$coefficients
.star <- function(p) if (p < 0.001) "***" else if (p < 0.01) "**" else
                     if (p < 0.05) "*" else "ns"

# The annotation keeps beta/lambda/R2 in the published layout and adds one line
# per covariate, so the panel states what was controlled for rather than hiding
# it in a caption.
label_text <- sprintf("\u03b2  = %.3f%s\n\u03bb  = %.5f\nR\u00b2 = %.3f",
                      co["num_inversions", "Estimate"],
                      .star(co["num_inversions", "p.value"]),
                      model$optpar, summary(model)$r.squared)
for (v in PHYLO_COVARIATES)
  label_text <- paste0(label_text,
                       sprintf("\n\u03b2[%s] = %.3f%s", v, co[v, "Estimate"],
                               .star(co[v, "p.value"])))

# With a covariate in the model the raw intercept is the fit at covariate = 0,
# which for locus_frac_main (values near 1) is far off the data and would draw a
# line nowhere near the points. Evaluate the line at each covariate's mean, i.e.
# plot the partial relationship the slope actually refers to.
.intercept <- coef(model)[["(Intercept)"]] +
  sum(vapply(PHYLO_COVARIATES,
             function(v) coef(model)[[v]] * mean(trait[[v]]), numeric(1)))

p_phylo <- ggplot(trait, aes(x = num_inversions, y = NumV)) +
  geom_point(size = 2, alpha = 0.9, color = "#87b4dc") +
  geom_abline(intercept = .intercept, slope = coef(model)[["num_inversions"]],
              linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = -Inf, y = Inf, label = label_text,
           hjust = -0.2, vjust = 1.4, size = 4) +
  labs(x = "# Inversions (log)", y = "# V genes (log)") +
  theme_classic() +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 10))

message(sprintf("[figure_1c] phylolm on %d species (%s)%s", nrow(trait), DATASET,
                if (nchar(.fig_tag)) paste0(" [", .fig_tag, "]") else ""))
message(sprintf("[figure_1c] %s", paste(deparse(.form), collapse = " ")))
for (v in rownames(co))
  message(sprintf("[figure_1c]   %-16s beta = %+.3f +/- %.3f  p = %.3g",
                  v, co[v, "Estimate"], co[v, "StdErr"], co[v, "p.value"]))

# ---- assembled figure -------------------------------------------------------
# Three panels side by side: average inversion length, V genes in inversion region,
# and the phylolm scatter. This is the last of the layout lines the original
# script tried (`p_inv_len | p_frac_inv | p_phylo`). p_locus (locus length) and
# p_strand (genes on the positive strand) are still built above and print to the
# viewer, but are not part of this figure.
figure_1c <- p_inv_len | p_frac_inv | p_phylo
figure_1c

save_fig(sprintf("Figure1C%s.svg", .fig_tag), figure_1c)

cat(sprintf("mean fraction of genes in inversions: %.3f\n",
            mean(annotation_iroki$fraction_inversions, na.rm = TRUE)))
cat(sprintf("mean inversion length: %.1f bp\n",
            mean(annotation_iroki$inversion_length, na.rm = TRUE)))
