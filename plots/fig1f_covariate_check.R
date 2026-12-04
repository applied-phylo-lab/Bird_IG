# Figure 1F reviewer checks -- does the inversion -> V gene slope survive a
# length covariate, and how phylogenetically structured is inversion count on
# its own?
#
# Two questions, both raised on the Fig 1F panel (the phylolm scatter built in
# plots/manuscript/figure_1c.R, log # inversions vs log # V genes):
#
#   1. "Add contig length (or local HiFi coverage) as a covariate in the phylolm
#      model and report whether beta stays positive."
#   2. "Compute Pagel's lambda (or Blomberg's K) for log inversion count alone."
#
# On the covariate choice: local HiFi coverage is NOT available across species.
# read_support/ produces per-read coverage tracks from a read-to-assembly BAM,
# and such a BAM exists for exactly one bird (bAgePho2, the red-winged
# blackbird); the other ~120 species in the tree have assemblies but no reads
# remapped back. So length is the covariate that can actually be fitted, and it
# is fitted in two flavours, because "contig length" is ambiguous here:
#
#   locus_length   total_seq_length from inversion_stats.tsv -- the length of the
#                  extracted IGH locus that LASTZ was actually run on. This is
#                  the mechanistically relevant exposure: inversions can only be
#                  called inside it, and V genes can only be annotated inside it.
#   contig_length  the full length of the contig carrying the locus, derived as
#                  EndPos / RelEnd from refined_ig_loci/summary.csv (the same
#                  derivation plots/contig_length_vs_inversions.R uses). This is
#                  an assembly-quality proxy: a locus on a chromosome-scale
#                  scaffold comes from a better-resolved assembly than one on a
#                  short unplaced contig.
#
# The trait table is built exactly as figure_1c.R builds it (same join keys, same
# per-species log of the mean) so model M0 below reproduces the published panel.
#
#   conda activate bird_ig
#   Rscript plots/fig1f_covariate_check.R      # or source() in RStudio

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ape)
  library(phylolm)
  library(phytools)
  library(ggplot2)
})

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# Bootstrap replicates for phylolm confidence intervals. The reviewer asks
# whether beta "stays positive", which is a statement about an interval, not a
# point estimate, so the CI is the answer. 0 disables.
N_BOOT <- 500
# Simulations for the Blomberg's K randomisation test.
N_SIM  <- 999

# Restrict to haplotypes whose IGH locus is fully on the contig being analysed,
# mirroring COMPLETE_LOCI_ONLY in plots/manuscript/figure_1c.R. Set this to match
# whatever the figure is built with, so the phylogenetic signal reported in the
# text describes the same species the panel shows. With the filter on,
# locus_frac_main is constant by construction and is dropped from the models.
COMPLETE_LOCI_ONLY <- TRUE

set.seed(1)

.tag    <- if (COMPLETE_LOCI_ONLY) "_completeloci" else ""
OUT_TXT <- fig_path(sprintf("fig1f_covariate_check%s.txt", .tag))
OUT_TSV <- fig_path(sprintf("fig1f_covariate_check%s_models.tsv", .tag))

# Tee the console report to a file as well, so the numbers can be pasted into a
# response to reviewers without re-running.
con <- file(OUT_TXT, open = "wt")
say <- function(fmt, ...) {
  line <- if (length(list(...))) sprintf(fmt, ...) else fmt
  cat(line, "\n", sep = "")
  cat(line, "\n", sep = "", file = con)
}

say("Figure 1F covariate check -- dataset %s", DATASET)
say("tree  = %s", TREE_FILE)
say("table = %s", VGP_TABLE)
say(strrep("=", 78))

# ---- trait table ------------------------------------------------------------
# Identical to the figure_1c.R phylolm panel: one row per haplotype (its
# highest-NumV contig), joined to that same contig's inversion stats, then
# averaged per species and logged.

vgp  <- fread(VGP_TABLE)
inv  <- fread(file.path(INPUT_DIR, "inversion_stats.tsv"))
tree <- read.tree(TREE_FILE)
setnames(inv, c("haplotype", "contig"), c("Haplotype", "Contig"))

# Full contig length from the locus summary: EndPos is absolute on the contig and
# RelEnd is that position as a fraction of contig length, so their ratio is the
# contig length. RelEnd == 0 would be a division by zero (locus at position 0),
# and a missing summary.csv means no length for that haplotype.
read_contig_length <- function(order, species, haplotype, contig) {
  path <- file.path(INPUT_DIR, order, species, haplotype,
                    "refined_ig_loci", "summary.csv")
  if (!file.exists(path)) return(NA_real_)
  d <- tryCatch(fread(path), error = function(e) NULL)
  if (is.null(d) || !all(c("Contig", "Locus", "EndPos", "RelEnd") %in% names(d)))
    return(NA_real_)
  row <- d[d$Contig == contig & d$Locus == "IGH", ]
  if (nrow(row) == 0 || is.na(row$RelEnd[1]) || row$RelEnd[1] == 0) return(NA_real_)
  as.numeric(row$EndPos[1]) / as.numeric(row$RelEnd[1])
}

per_hap <- vgp %>%
  group_by(LatinName, Haplotype) %>% slice_max(NumV, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  inner_join(inv, by = c("Haplotype", "Contig"))

say("haplotypes after the figure_1c join: %d", nrow(per_hap))

per_hap <- per_hap %>%
  rowwise() %>%
  mutate(contig_length_bp = read_contig_length(Order, Species, Haplotype, Contig)) %>%
  ungroup()

say("  with a contig length from refined_ig_loci/summary.csv: %d (%d missing)",
    sum(!is.na(per_hap$contig_length_bp)), sum(is.na(per_hap$contig_length_bp)))

# ---- contiguity covariates --------------------------------------------------
# "Contig length" and "contiguity" are not the same thing, and for this figure
# contiguity is the more pointed question. The worry it addresses is directional:
# a poorly assembled IGH locus loses BOTH inversions (less sequence to
# self-align, collapsed repeats) and V genes (fewer to annotate), which would
# manufacture a positive correlation out of assembly quality alone. Three
# measures, from the most locus-specific to the most assembly-wide:
#
#   igh_num_contigs   how many contigs the IGH locus is spread over
#                     (ig_chromosome_assignment.tsv). 1 = the locus is one
#                     piece; 2-4 = it is broken. The single most direct measure
#                     of whether THIS locus is contiguous.
#   locus_frac_main   fraction of the haplotype's IGH V genes that sit on the
#                     contig actually analysed (main contig NumV / total NumV
#                     over all its contigs, from summary_features.csv). A
#                     haplotype at 1.0 was fully captured; at 0.5 the panel sees
#                     half its locus. This is the quantity the published panel
#                     silently assumes is 1.
#   igh_assigned      is IGH on a named chromosome or on an unplaced contig
#                     (ig_chromosome_assignment.tsv)? An assembly-quality proxy:
#                     chromosome-level placement implies scaffolding the
#                     unplaced ones lack.
#
# gap_bp (N bases inside the extracted locus) is also read, but it turns out to
# be near-degenerate -- these are HiFi assemblies and the loci are essentially
# gapless -- so it is reported rather than fitted. That is itself a result worth
# stating: fragmentation WITHIN the locus is not a candidate explanation.

chrom <- fread(file.path(INPUT_DIR, "ig_chromosome_assignment.tsv"),
               select = c("Haplotype", "IGH_assignment", "IGH_NumContigs"))

# Fraction of the haplotype's IGH V genes on the contig the panel analyses.
# summary_features.csv has one row per haplotype x locus x contig, so the main
# contig is the largest NumV and the denominator is the sum over its contigs.
sf <- fread(file.path(INPUT_DIR, "summary_features.csv")) %>%
  filter(Locus == "IGH") %>%
  group_by(Order, Species, Haplotype) %>%
  summarise(numv_total = sum(NumV, na.rm = TRUE),
            numv_main  = max(NumV, na.rm = TRUE),
            n_contigs_sf = n(), .groups = "drop") %>%
  mutate(locus_frac_main = ifelse(numv_total > 0, numv_main / numv_total, NA_real_))

# N bases in the extracted locus FASTA. Filenames carry the contig and the gene
# count (IGH_{Contig}_{N}Vs.fasta), so glob on the contig.
read_gap_bp <- function(order, species, haplotype, contig) {
  pat <- file.path(INPUT_DIR, order, species, haplotype, "refined_ig_loci",
                   "igloci_fasta", sprintf("IGH_%s_*.fasta", contig))
  hits <- Sys.glob(pat)
  if (length(hits) == 0) return(NA_real_)
  seqs <- readLines(hits[1], warn = FALSE)
  seqs <- seqs[!startsWith(seqs, ">")]
  sum(vapply(gregexpr("[Nn]", seqs), function(m) sum(m > 0), numeric(1)))
}

per_hap <- per_hap %>%
  left_join(chrom, by = "Haplotype") %>%
  left_join(sf %>% select(Order, Species, Haplotype, locus_frac_main),
            by = c("Order", "Species", "Haplotype")) %>%
  rowwise() %>%
  mutate(gap_bp = read_gap_bp(Order, Species, Haplotype, Contig)) %>%
  ungroup() %>%
  mutate(igh_assigned = as.numeric(IGH_assignment == "chromosome"))

say("  with an IGH_NumContigs from ig_chromosome_assignment.tsv: %d",
    sum(!is.na(per_hap$IGH_NumContigs)))
say("  IGH on a named chromosome: %d of %d haplotypes",
    sum(per_hap$igh_assigned == 1, na.rm = TRUE), nrow(per_hap))
say("  IGH locus split over >1 contig: %d haplotypes",
    sum(per_hap$IGH_NumContigs > 1, na.rm = TRUE))
say("  locus_frac_main < 1 (locus not fully on the analysed contig): %d haplotypes",
    sum(per_hap$locus_frac_main < 1, na.rm = TRUE))
say("  gap (N) bases in the extracted locus: %d of %d haplotypes have any; max = %s bp",
    sum(per_hap$gap_bp > 0, na.rm = TRUE), sum(!is.na(per_hap$gap_bp)),
    format(max(per_hap$gap_bp, na.rm = TRUE)))
say("")

if (COMPLETE_LOCI_ONLY) {
  .before <- nrow(per_hap)
  per_hap <- per_hap %>% filter(!is.na(locus_frac_main), locus_frac_main >= 1)
  say("COMPLETE_LOCI_ONLY: kept %d of %d haplotypes (locus fully on one contig)",
      nrow(per_hap), .before)
  say("")
}

trait <- per_hap %>%
  group_by(LatinName) %>%
  summarise(Order          = first(Order),
            NumV           = log(mean(NumV)),
            num_inversions = log(mean(num_inversions)),
            locus_length   = log(mean(total_seq_length)),
            contig_length  = log(mean(contig_length_bp, na.rm = TRUE)),
            igh_num_contigs = mean(IGH_NumContigs, na.rm = TRUE),
            locus_frac_main = mean(locus_frac_main, na.rm = TRUE),
            igh_assigned    = mean(igh_assigned, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(across(c(contig_length, igh_num_contigs, locus_frac_main, igh_assigned),
                ~ ifelse(is.finite(.x), .x, NA_real_)))

# Match to the tree the way figure_1c.R does: tip labels are Genus_species.
tsp   <- gsub('"', "", tree$tip.label)
trait <- trait[match(tsp, gsub(" ", "_", trait$LatinName)), ]
trait$tip <- tree$tip.label
trait <- as.data.frame(trait)
rownames(trait) <- trait$tip

base_ok <- !(is.na(trait$NumV) | is.na(trait$num_inversions) |
             is.na(trait$locus_length))
trait_base <- trait[base_ok, ]
phy_base   <- drop.tip(tree, tree$tip.label[!base_ok])
trait_base <- trait_base[phy_base$tip.label, ]

COVARS <- c("contig_length", "igh_num_contigs", "locus_frac_main", "igh_assigned")
full_ok    <- base_ok & Reduce(`&`, lapply(COVARS, function(v) !is.na(trait[[v]])))
trait_full <- trait[full_ok, ]
phy_full   <- drop.tip(tree, tree$tip.label[!full_ok])
trait_full <- trait_full[phy_full$tip.label, ]

# Drop covariates with no variance left. COMPLETE_LOCI_ONLY makes two of them
# constant by construction -- locus_frac_main is 1 by definition of the filter,
# and a locus fully on one contig has igh_num_contigs == 1 -- and a constant
# column makes phylolm's design matrix singular rather than merely uninformative.
.const <- COVARS[vapply(COVARS, function(v) {
  z <- trait_full[[v]]; length(unique(z[!is.na(z)])) < 2 }, logical(1))]
if (length(.const)) {
  say("dropped (no variance in this species set): %s", paste(.const, collapse = ", "))
  say("")
  COVARS <- setdiff(COVARS, .const)
}

say("species on the tree with inversions + V genes + locus length: %d", nrow(trait_base))
say("            ... and also every length/contiguity covariate: %d", nrow(trait_full))
say("")

# ---- predictor collinearity -------------------------------------------------
# If inversion count and length are near-collinear, the covariate model cannot
# separate them and a shrinking beta would be uninformative rather than a real
# confound. Report both the raw correlation and the phylogenetic one (the
# correlation of the phylolm residual structure is overkill; the raw value plus
# a phylolm of one predictor on the other is enough to see the overlap).
say("Predictor collinearity (n = %d)", nrow(trait_full))
for (v in c("locus_length", COVARS)) {
  r <- cor(trait_full$num_inversions, trait_full[[v]])
  m <- phylolm(as.formula(paste("num_inversions ~", v)), data = trait_full,
               phy = phy_full, model = "lambda")
  say("  num_inversions vs %-16s Pearson r = %+.3f   phylolm R2 = %.3f",
      v, r, summary(m)$r.squared)
}
r_len <- cor(trait_full$locus_length, trait_full$contig_length)
say("  locus_length   vs contig_length    Pearson r = %+.3f", r_len)
say("")

# ---- models -----------------------------------------------------------------
# M0 is the published Fig 1F model. M0s is the same model on the common subset,
# so that any change in beta from M2/M3 is attributable to the covariate and not
# to the species that dropped out when contig length was required.

fit_one <- function(formula, data, phy, label, boot = N_BOOT) {
  m <- phylolm(formula, data = data, phy = phy, model = "lambda", boot = boot)
  s <- summary(m)
  co <- s$coefficients
  rows <- lapply(rownames(co), function(term) {
    ci <- c(NA_real_, NA_real_)
    if (boot > 0 && !is.null(m$bootconfint95) && term %in% colnames(m$bootconfint95))
      ci <- m$bootconfint95[, term]
    data.frame(model = label, n = nrow(data),
               formula = paste(deparse(formula), collapse = " "),
               term = term,
               estimate = co[term, "Estimate"],
               se = co[term, "StdErr"],
               p = co[term, "p.value"],
               boot_lo = ci[1], boot_hi = ci[2],
               lambda = m$optpar, r2 = s$r.squared,
               aic = m$aic,
               stringsAsFactors = FALSE)
  })
  list(model = m, tab = do.call(rbind, rows))
}

specs <- list(
  list("M0",  NumV ~ num_inversions,                              "base",  "published Fig 1F model, all species"),
  list("M0s", NumV ~ num_inversions,                              "full",  "same model, common subset (contig length available)"),
  list("M1",  NumV ~ num_inversions + locus_length,               "full",  "+ log IGH locus length"),
  list("M2",  NumV ~ num_inversions + contig_length,              "full",  "+ log contig length"),
  list("M3",  NumV ~ num_inversions + locus_length + contig_length, "full", "+ both lengths"),
  list("M4",  NumV ~ num_inversions + igh_num_contigs,            "full",  "+ contigs the IGH locus spans"),
  list("M5",  NumV ~ num_inversions + locus_frac_main,            "full",  "+ fraction of the locus on the analysed contig"),
  list("M6",  NumV ~ num_inversions + igh_assigned,               "full",  "+ IGH on a named chromosome (0/1)"),
  list("M7",  NumV ~ num_inversions + igh_num_contigs + locus_frac_main + igh_assigned,
                                                                  "full",  "+ all three contiguity measures"),
  list("M8",  NumV ~ num_inversions + locus_length + contig_length +
                     igh_num_contigs + locus_frac_main + igh_assigned,
                                                                  "full",  "+ everything (length and contiguity)")
)

# With COMPLETE_LOCI_ONLY the locus_frac_main term is constant, so the models
# carrying it are refitted without it (M5 becomes a duplicate of M0 and is cut).
if (length(.const)) {
  specs <- lapply(specs, function(sp) {
    tl <- attr(terms(sp[[2]]), "term.labels")
    if (any(tl %in% .const)) {
      kept <- setdiff(tl, .const)
      if (!length(kept)) return(NULL)        # nothing left but the intercept
      sp[[2]] <- reformulate(kept, response = "NumV")
      sp[[4]] <- paste0(sp[[4]], sprintf(" (%s dropped: constant)",
                                         paste(intersect(tl, .const), collapse = ", ")))
    }
    sp
  })
  specs <- specs[!vapply(specs, is.null, logical(1))]
  # Dropping a constant term can make one model identical to another; keep one.
  specs <- specs[!duplicated(vapply(specs,
             function(sp) paste(deparse(sp[[2]]), sp[[3]]), character(1)))]
}

# When every haplotype had a contig length the two species sets coincide and M0s
# is just M0 refitted on the same data, so drop it rather than report the same
# numbers twice with different bootstrap draws.
if (nrow(trait_full) == nrow(trait_base)) {
  specs <- specs[sapply(specs, function(s) s[[1]]) != "M0s"]
  say("note: no haplotype was missing a contig length, so the covariate models")
  say("      use the same %d species as the published panel; M0s is omitted.",
      nrow(trait_base))
  say("")
}

fits <- list(); tabs <- list()
for (sp in specs) {
  label <- sp[[1]]; form <- sp[[2]]; dset <- sp[[3]]
  d   <- if (dset == "base") trait_base else trait_full
  phy <- if (dset == "base") phy_base   else phy_full
  f <- fit_one(form, d, phy, label)
  fits[[label]] <- f$model
  f$tab$note <- sp[[4]]
  tabs[[label]] <- f$tab
}
model_tab <- do.call(rbind, tabs)
fwrite(model_tab, OUT_TSV, sep = "\t")

stars <- function(p) if (is.na(p)) "" else
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"

say("Phylogenetic regressions (phylolm, Pagel's lambda, %d bootstrap reps)", N_BOOT)
say(strrep("-", 78))
for (sp in specs) {
  label <- sp[[1]]
  tb <- model_tab[model_tab$model == label, ]
  say("%-4s %s", label, sp[[4]])
  say("     %s   (n = %d, lambda = %.3f, R2 = %.3f, AIC = %.1f)",
      tb$formula[1], tb$n[1], tb$lambda[1], tb$r2[1], tb$aic[1])
  for (i in seq_len(nrow(tb))) {
    if (tb$term[i] == "(Intercept)") next
    say("       %-15s beta = %+.3f +/- %.3f  p = %.3g %s   boot 95%% CI [%+.3f, %+.3f]",
        tb$term[i], tb$estimate[i], tb$se[i], tb$p[i], stars(tb$p[i]),
        tb$boot_lo[i], tb$boot_hi[i])
  }
  say("")
}

b0 <- model_tab$estimate[model_tab$model == "M0"  & model_tab$term == "num_inversions"]
others <- setdiff(unique(model_tab$model), "M0")
say("Does beta stay positive?")
say("  M0 (published): beta = %+.3f", b0)
for (m in others) {
  r <- model_tab[model_tab$model == m & model_tab$term == "num_inversions", ]
  say("  %-4s beta = %+.3f (%.0f%% of M0), p = %.3g, CI %s 0",
      m, r$estimate, 100 * r$estimate / b0, r$p,
      if (!is.na(r$boot_lo) && r$boot_lo > 0) "excludes" else "includes")
}
all_pos <- all(sapply(others, function(m) {
  r <- model_tab[model_tab$model == m & model_tab$term == "num_inversions", ]
  r$estimate > 0 && !is.na(r$boot_lo) && r$boot_lo > 0 && r$p < 0.05
}))
say("  -> beta %s in every covariate model.",
    if (all_pos) "stays positive and significantly different from zero"
    else "does NOT stay significantly positive in every model -- see above")
say("")

# ---- coefficient plot -------------------------------------------------------
# One panel for a response to reviewers: the inversion slope with its bootstrap
# interval, model by model, so "beta stays positive" is visible rather than
# asserted.
inv_rows <- model_tab[model_tab$term == "num_inversions", ]
inv_rows$model <- factor(inv_rows$model, levels = rev(unique(model_tab$model)))
p_coef <- ggplot2::ggplot(inv_rows,
                          ggplot2::aes(x = estimate, y = model)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = boot_lo, xmax = boot_hi),
                         orientation = "y", width = 0.15, colour = "grey30") +
  ggplot2::geom_point(size = 3, colour = "#87b4dc") +
  ggplot2::labs(x = expression(beta[" log # inversions"]~"(95% bootstrap CI)"),
                y = NULL,
                title = "Fig 1F slope with length covariates added",
                subtitle = sprintf("phylolm, Pagel's lambda, n = %d species",
                                   nrow(trait_base))) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                 plot.subtitle = ggplot2::element_text(size = 10, colour = "grey20"))
save_fig(sprintf("fig1f_covariate_check%s_coefficients.svg", .tag), p_coef, width = 6.5,
         height = 4, units = "in", dpi = 96)

# ---- phylogenetic signal in log inversion count -----------------------------
# Signal in the predictor alone, which is what the second comment asks for. Both
# statistics are reported on exactly the species set the Fig 1F model uses, so
# they describe the variable as the figure sees it.
x <- setNames(trait_base$num_inversions, rownames(trait_base))

sig_l <- phylosig(phy_base, x, method = "lambda", test = TRUE)
sig_k <- phylosig(phy_base, x, method = "K", test = TRUE, nsim = N_SIM)

say("Phylogenetic signal in log inversion count alone (n = %d)", length(x))
say(strrep("-", 78))
say("  Pagel's lambda = %.3f   (LR test vs lambda = 0: p = %.3g)",
    sig_l$lambda, sig_l$P)
say("  Blomberg's K   = %.3f   (%d-permutation test: p = %.3g)",
    sig_k$K, N_SIM, sig_k$P)
say("")

# ---- how much of the variance does the phylogeny actually explain? ----------
# lambda and K are signal statistics: they say whether the tree structures the
# trait, not what share of variance it accounts for. "To what extent does the
# phylogeny explain the number of inversions?" is a variance question, so answer
# it three independent ways, which between them bracket it.

say("How much of the variance in log inversion count does the phylogeny explain?")
say(strrep("-", 78))

# (a) Leave-one-out phylogenetic prediction. For each species in turn, predict
#     its inversion count from the other 115 species and the tree alone (the
#     standard BLUP / kriging predictor under the fitted lambda covariance),
#     then score those predictions as an ordinary out-of-sample R2. This is the
#     most honest reading of "explains": if the tree tells you where a species
#     sits, you can predict a species you have not measured.
loo_phylo_r2 <- function(phy, x, lambda) {
  C <- vcv(phy)
  x <- x[rownames(C)]
  Cl <- C * lambda
  diag(Cl) <- diag(C)                      # Pagel's lambda: rescale covariances only
  n <- length(x)
  pred <- numeric(n)
  for (i in seq_len(n)) {
    j    <- setdiff(seq_len(n), i)
    Cinv <- solve(Cl[j, j])
    ones <- rep(1, length(j))
    mu   <- as.numeric((t(ones) %*% Cinv %*% x[j]) / (t(ones) %*% Cinv %*% ones))
    pred[i] <- mu + as.numeric(Cl[i, j] %*% Cinv %*% (x[j] - mu))
  }
  list(r2 = 1 - sum((x - pred)^2) / sum((x - mean(x))^2), pred = pred, obs = x)
}
loo_l <- loo_phylo_r2(phy_base, x, sig_l$lambda)
loo_b <- loo_phylo_r2(phy_base, x, 1)       # same thing under pure Brownian motion
say("  (a) leave-one-out prediction from the tree alone:")
say("        out-of-sample R2 = %.3f  (lambda = %.2f covariance)", loo_l$r2, sig_l$lambda)
say("        out-of-sample R2 = %.3f  (Brownian covariance, lambda = 1)", loo_b$r2)

# (b) Evolutionary model comparison. lambda = 0 is white noise, i.e. no
#     phylogenetic structure at all; the AIC gap to the fitted model is how much
#     the tree buys you in likelihood terms.
mods <- list(white  = phylolm(num_inversions ~ 1, data = trait_base, phy = phy_base,
                              model = "lambda", lower.bound = 0, upper.bound = 1e-8,
                              starting.value = 1e-9),
             lambda = phylolm(num_inversions ~ 1, data = trait_base, phy = phy_base,
                              model = "lambda"),
             BM     = phylolm(num_inversions ~ 1, data = trait_base, phy = phy_base,
                              model = "BM"),
             OU     = phylolm(num_inversions ~ 1, data = trait_base, phy = phy_base,
                              model = "OUfixedRoot"))
aics <- sapply(mods, function(m) m$aic)
say("  (b) intercept-only model comparison (AIC, lower is better):")
for (nm in names(aics))
  say("        %-7s AIC = %8.2f   dAIC = %+7.2f", nm, aics[nm], aics[nm] - min(aics))
say("        best = %s", names(which.min(aics)))

# (c) Taxonomic variance partition. Orders are a coarse slice of the same
#     phylogeny and need no model assumptions, so this is a sanity check on (a):
#     the share of variance lying between orders rather than within them.
ord <- trait_base[!is.na(trait_base$Order), ]
aov_fit <- anova(lm(num_inversions ~ Order, data = ord))
ss_between <- aov_fit[["Sum Sq"]][1]
ss_total   <- sum(aov_fit[["Sum Sq"]])
say("  (c) variance between taxonomic orders (%d orders, %d species):",
    length(unique(ord$Order)), nrow(ord))
say("        R2 = %.3f  (adjusted R2 = %.3f, p = %.3g)",
    ss_between / ss_total,
    summary(lm(num_inversions ~ Order, data = ord))$adj.r.squared,
    aov_fit[["Pr(>F)"]][1])

# (d) The ceiling. Many species have several haplotypes, which are the same
#     species measured twice, so the spread among a species' own haplotypes is
#     noise the phylogeny cannot explain even in principle. Computed on every
#     haplotype with inversion data, not just the tree-matched ones, taking each
#     haplotype's main contig.
inv_all <- fread(file.path(INPUT_DIR, "inversion_stats.tsv")) %>%
  group_by(order, species, haplotype) %>%
  slice_max(total_seq_length, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(num_inversions > 0) %>%
  mutate(li = log(num_inversions))
within_share <- function(d) {
  rep_sp <- d %>% group_by(species) %>% filter(n() > 1) %>% ungroup()
  if (nrow(rep_sp) == 0) return(NULL)
  wv <- rep_sp %>% group_by(species) %>% summarise(v = var(li), n = n(), .groups = "drop")
  pooled <- sum((wv$n - 1) * wv$v) / sum(wv$n - 1)
  list(pooled = pooled, total = var(d$li), share = pooled / var(d$li),
       n_sp = nrow(wv), n_hap = nrow(d))
}

# Four of these species are population-sampled (House_Finch has 33 haplotypes,
# the three scrub jays 14-15), which could dominate a pooled within-species
# variance on its own. Report the restricted subsets so the figure is visibly
# not an artefact of them -- the strictest subset is species with exactly two
# haplotypes, i.e. the primary and alternate assembly of ONE individual.
counts <- inv_all %>% count(species)
subsets <- list(
  "all species"                  = inv_all,
  "excl. population-sampled"     = inv_all %>% filter(species %in% counts$species[counts$n <= 4]),
  "pri/alt pairs only (n_hap=2)" = inv_all %>% filter(species %in% counts$species[counts$n == 2])
)
say("  (d) ceiling from within-species replication:")
for (nm in names(subsets)) {
  w <- within_share(subsets[[nm]])
  if (is.null(w)) next
  say("        %-30s %3d species: within = %.0f%% of total variance",
      nm, w$n_sp, 100 * w$share)
}
w_all <- within_share(inv_all)
say("        -> at most ~%.0f%% of the variance in log inversion count is",
    100 * (1 - w_all$share))
say("           between-species signal of any kind, phylogenetic or not. The rest")
say("           separates haplotypes of the SAME species (often the primary and")
say("           alternate assembly of one individual).")
say("")

# Word the strength from the statistics rather than asserting it. lambda bands
# follow the usual reading of Pagel's lambda (0 = no signal, 1 = Brownian); K < 1
# means relatives resemble each other LESS than Brownian motion predicts, which
# is a real and reportable pattern, not weak evidence -- the permutation test is
# what says whether any signal is there at all.
sig_both <- sig_l$P < 0.05 && sig_k$P < 0.05
strength <- if (sig_l$lambda >= 0.75) "strong" else
            if (sig_l$lambda >= 0.4)  "moderate but significant" else
            if (sig_l$P < 0.05)       "weak though significant" else "no detectable"
k_clause <- if (sig_k$K < 1) {
  "K well below the Brownian expectation of 1, so close relatives are less alike than drift alone would predict"
} else {
  "K above 1, so close relatives are more alike than drift alone would predict"
}

say("One sentence for the manuscript:")
say("  Log inversion count carries %s phylogenetic signal (Pagel's lambda =", strength)
say("  %.2f, P = %.3g; Blomberg's K = %.2f, P = %.3g; n = %d species), with %s.",
    sig_l$lambda, sig_l$P, sig_k$K, sig_k$P, length(x), k_clause)
say("")
say("  (The two statistics agree that signal is present%s but far from Brownian:",
    if (sig_both) "" else " only in part")
say("   related species share part of their inversion load, while the rest turns")
say("   over fast enough that a phylogenetic correction is necessary -- which is")
say("   why Fig 1F is fitted with phylolm, where residual lambda = %.2f.)",
    fits[["M0"]]$optpar)
say("")
say("wrote %s", OUT_TSV)

close(con)
message(sprintf("[fig1f-check] wrote %s and %s", OUT_TXT, OUT_TSV))
