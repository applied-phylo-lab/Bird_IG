# Figure 1A/B -- IGH and IGL locus length and strand bias, birds vs other
# vertebrates.
#
# The input is built outside this repo, by match_names_VGP.R operating on
# /local/storage/kav67/IG_annotation_VGP2026/, and is not produced by the
# pipeline; it is read here as a fixed input.
#
# Figures are exported by hand for the manuscript -- the save_fig calls at the
# bottom are for unattended reproduction, not final artwork.

library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# Locus colours, matching rss_position_oriented.R and mind_dir_p below.
IGH_BLUE  <- "#87b4dc"
IGL_GREEN <- "#638E6E"
OTHER_GREY <- "grey"

# Legend key for the bird/non-bird fill. "Birds" is drawn as a square split on the
# diagonal -- green for IGL, blue for IGH -- so one key says that both coloured
# panels are birds; everything else keeps a plain grey square.
draw_key_bird <- function(data, params, size) {
  fill <- as.character(data$fill)[1]
  if (is.na(fill) || tolower(fill) %in% c("grey", "gray", "#bebebe")) {
    return(grid::rectGrob(gp = grid::gpar(fill = fill, col = NA)))
  }
  grid::grobTree(
    grid::polygonGrob(c(0, 0, 1), c(0, 1, 1), gp = grid::gpar(fill = IGL_GREEN, col = NA)),
    grid::polygonGrob(c(0, 1, 1), c(0, 0, 1), gp = grid::gpar(fill = IGH_BLUE,  col = NA))
  )
}

all_species_data <- fread(file.path(INPUT_DIR, "all_species_stats_pruned_12052025.csv"))
all_species_data$bird<-FALSE
all_species_data[all_species_data$VertClass=="birds",]$bird<-TRUE
all_species_data<-all_species_data[all_species_data$IGH_AnnotationLevel<2,]
all_species_data<-all_species_data[all_species_data$VertClass %in% c("reptiles","mammals","birds"),]

# ---- bird MinDir comes from this repo, not from the fixed input --------------
# The input's bird IGH_MinDir carries the gene caller's strand mirroring: nearly
# every IGH V gene is called twice, once per strand, which pins a majority-strand
# fraction against its own 0.5 floor. In this file the near-floor values occur in
# bird IGH and nowhere else -- bird IGL, mammals and reptiles all sit near 1.0 --
# which is exactly where the mirroring is (IGH 62.7% of positions, IGL 1.8%). So
# the published contrast between birds and other vertebrates is at least partly
# an artefact of the bird annotation.
#
# The mammal and reptile rows stay as they are: they are the comparison, they are
# not mirrored, and nothing in this repo could recompute them. Only the bird rows
# are replaced, with the de-mirrored per-species MinDir that the MinDir butterfly
# figure draws (species_mindir() in plots/_dataset.R is the shared aggregation, so
# the two figures cannot disagree).
#
# Bird species we have no de-mirrored value for are dropped rather than left on
# the old numbers: a panel mixing corrected and uncorrected birds would be worse
# than one with fewer birds in it. See docs/demirrored_reproduction.md.
if (DEMIRRORED) {
  .bm <- species_mindir()
  .key <- tolower(gsub(" ", "_", all_species_data$LatinName))
  .idx <- match(.key, .bm$LatinName)
  .is_bird <- all_species_data$VertClass == "birds"

  .n_bird  <- sum(.is_bird)
  .matched <- .is_bird & !is.na(.idx)
  all_species_data$IGH_MinDir[.matched] <- .bm$IGH_MinDir[.idx[.matched]]
  all_species_data$IGL_MinDir[.matched] <- .bm$IGL_MinDir[.idx[.matched]]

  .drop <- .is_bird & is.na(.idx)
  if (any(.drop)) {
    message(sprintf("[fig1ab] dropping %d bird species with no de-mirrored MinDir: %s",
                    sum(.drop),
                    paste(head(all_species_data$LatinName[.drop], 6), collapse = ", ")))
  }
  all_species_data <- all_species_data[!.drop, ]
  message(sprintf("[fig1ab] bird MinDir replaced for %d of %d birds (de-mirrored); %d mammals/reptiles untouched",
                  sum(.matched), .n_bird, sum(!.is_bird[!.drop])))
  message(sprintf("[fig1ab] bird IGH_MinDir median %.3f, IGL_MinDir median %.3f",
                  median(all_species_data$IGH_MinDir[all_species_data$VertClass == "birds"], na.rm = TRUE),
                  median(all_species_data$IGL_MinDir[all_species_data$VertClass == "birds"], na.rm = TRUE)))
}

ggplot(all_species_data, aes(x = IGH_TotalLength / 1e6)) +
  geom_histogram(bins = 100) +
  labs(
    x = "Locus length (Mbp)",
    y = "Count"
  ) +
  theme_classic()

locus_l_comp_hist<-ggplot(all_species_data, aes(x = IGH_TotalLength / 1e6, fill = bird)) +
  geom_histogram(bins = 40, alpha = 0.8, position = "stack") +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  scale_x_log10() +
  labs(
    x = "Locus length (Mbp, log scale)",
    y = "Count"
  ) +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.position = "none")

locus_l_comp<-ggplot(all_species_data, aes(x = IGH_TotalLength / 1e6, fill = bird)) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Bird Species", "FALSE" = "Other Species"),
    name = NULL
  ) +
  scale_x_log10() +
  labs(x = "Locus length (Mbp, log scale)", y = "Density") +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.position = "none")

locus_strand_comp<-ggplot(all_species_data, aes(x = IGH_MinDir, fill = bird)) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Bird Species", "FALSE" = "Other Species"),
    name = NULL
  ) +
  labs(x = "Fractions of V genes sharing the same orientation", y = "Density") +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.text = element_text(size = 10))

locus_strand_comp_hist<-ggplot(all_species_data, aes(x = IGH_MinDir, fill = bird)) +
  geom_histogram(
    position = "stack",
    alpha = 0.8,
    bins = 40
  ) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  labs(
    x = "Fractions of V genes sharing the same orientation",
    y = "Count"
  ) +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.position = "none")


locus_l_comp|locus_strand_comp
locus_l_comp_hist|locus_strand_comp_hist

mean(all_species_data[all_species_data$bird==TRUE,]$IGH_TotalLength)
mean(all_species_data[all_species_data$bird==FALSE,]$IGH_TotalLength)

IGL_strand<-ggplot(all_species_data, aes(x = IGL_MinDir, fill = bird)) +
  geom_histogram(
    position = "identity",
    alpha = 0.8,
    bins = 40
  ) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  labs(
    x = "Fractions of V genes sharing the same orientation",
    y = "Count"
  ) +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.text = element_text(size = 10))



IGL_length<-ggplot(all_species_data, aes(x = IGL_TotalLength / 1e6, fill = bird)) +
  geom_histogram(bins = 40, alpha = 0.8, position = "identity") +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  scale_x_log10() +
  labs(
    x = "Locus length (Mbp, log scale)",
    y = "Count"
  ) +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 10),
        legend.position = "none")


IGL_length+IGL_strand

bird_only<-all_species_data[all_species_data$VertClass=="birds",]

plot_data <- bird_only %>%
  select(IGH_MinDir, IGL_MinDir) %>%
  pivot_longer(cols = everything(),
               names_to = "Locus",
               values_to = "MinDir")

# Plot
mind_dir_p<-ggplot(plot_data, aes(x = MinDir, fill = Locus)) +
  geom_histogram(alpha = 0.7, position = "identity", bins = 30) +
  scale_fill_manual(values = c("IGH_MinDir" = "#87b4dc",
                               "IGL_MinDir" = "#638E6E"),
                    labels = c("IGH", "IGL")) +
  # Same quantity as Figure 1B's x axis (MinDir), so it is labelled the same
  # way. "Fraction of genes located on the same strand" was the odd one out.
  labs(x = "Fractions of V genes sharing the same orientation", y = "Count",
       fill = "Locus") +
  theme_classic()+
  theme(axis.title = element_text(size = 14),
                       axis.text = element_text(size = 10),
                       legend.position = "none")


plot_data <- bird_only %>%
  mutate(IGH_ContigLength = (IGH_TotalLength / IGH_LocusFraction) ,
         IGL_ContigLength = (IGL_TotalLength / IGL_LocusFraction) ) %>%
  select(IGH_ContigLength, IGL_ContigLength) %>%
  pivot_longer(cols = everything(),
               names_to = "Locus",
               values_to = "ContigLength") %>%
  filter(!is.infinite(ContigLength), !is.nan(ContigLength), ContigLength > 0)

# Plot
contig_length_p<-ggplot(plot_data, aes(x = ContigLength, fill = Locus)) +
  geom_histogram(alpha = 0.7, position = "identity", bins = 40) +
  scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x)))+
  scale_fill_manual(values = c("IGH_ContigLength" = "#87b4dc",
                               "IGL_ContigLength" = "#638E6E"),
                    labels = c("IGH", "IGL")) +
  labs(x = "Contig Length (bp)", y = "Count", fill = "Locus") +
  theme_classic()+
  theme(
    legend.position = "none",
    strip.text      = element_text(face = "bold"),
    axis.title      = element_text(size = 14),
    axis.text       = element_text(size = 10)
  )

igh_contig_all <- all_species_data %>%
  mutate(ContigLength = IGH_TotalLength / IGH_LocusFraction) %>%
  filter(!is.infinite(ContigLength), !is.nan(ContigLength), ContigLength > 0)

igh_contig_length_p <- ggplot(igh_contig_all, aes(x = ContigLength, fill = bird)) +
  geom_histogram(alpha = 0.7, position = "stack", bins = 40) +
  scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  labs(x = "IGH Contig Length (bp, log scale)", y = "Count") +
  theme_classic() +
  theme(axis.title = element_text(size = 14),
        axis.text  = element_text(size = 10),
        legend.position = "none")

igl_contig_all <- all_species_data %>%
  mutate(ContigLength = IGL_TotalLength / IGL_LocusFraction) %>%
  filter(!is.infinite(ContigLength), !is.nan(ContigLength), ContigLength > 0)

igl_contig_length_p <- ggplot(igl_contig_all, aes(x = ContigLength, fill = bird)) +
  geom_histogram(alpha = 0.7, position = "stack", bins = 40) +
  scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_fill_manual(
    values = c("TRUE" = "#87b4dc", "FALSE" = "grey"),
    labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
    name = NULL
  ) +
  labs(x = "IGL Contig Length (bp, log scale)", y = "Count") +
  theme_classic() +
  theme(axis.title = element_text(size = 14),
        axis.text  = element_text(size = 10),
        legend.text = element_text(size = 10))

figure_1ab      <- locus_l_comp | locus_strand_comp
figure_1ab_hist <- locus_l_comp_hist | locus_strand_comp_hist
figure_contig   <- igh_contig_length_p | igl_contig_length_p

figure_1ab
figure_1ab_hist
figure_contig

# IGL_length + IGL_strand, and contig_length_p + mind_dir_p, were both assembled
# as bare expressions and never saved -- hence figures/manuscript_Sept/
# IGL_histograms.svg and IGH_IGL_contig_strand.svg had no counterpart in v1/v2.
# Both objects are built above; these are the same composites, at the same
# 1103 x 354 pt canvas as the hand-exported versions.
# Panel tags: the IGL and contig/strand composites carry A/B, Figure 1AB does
# not -- Figure 1's tags are set in the manuscript layout, so adding them here
# would double them.
# The defaults are what the IGL composites have always used; only the
# contig/strand figure passes anything else, so nothing already approved moves.
#
# `family` needs the font installed on the machine doing the rendering --
# save_fig() draws SVGs through cairo, which resolves the family through
# fontconfig and writes the glyphs as outlines. Roboto is not part of a base
# install: `fc-list | grep -i roboto` should find it, and without it cairo
# falls back silently rather than erroring.
tag_panels <- function(p, size = 16, family = NULL, face = "bold") {
  p + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = size, family = family, face = face))
}

figure_igl_hist          <- tag_panels(IGL_length + IGL_strand)

# Both panels here are coloured by locus and say the same thing with it, so the
# key is drawn once, above panel A, rather than twice or not at all. The title
# would only repeat what "IGH" and "IGL" already say. Patchwork aligns the
# panels, so B keeps the height A gives up to the legend.
legend_over_a <- theme(legend.position  = "top",
                       legend.direction = "horizontal",
                       legend.title     = element_blank(),
                       legend.text      = element_text(size = 15),
                       legend.margin    = margin(0, 0, 3, 0),
                       legend.key.size  = unit(20, "pt"))

figure_igh_igl_contig_sd <- tag_panels(
  (contig_length_p + legend_over_a) + mind_dir_p,
  size = 20, family = "Roboto", face = "plain")

# ---- IGL in its own colour ---------------------------------------------------
# Rebuilt rather than patched. Adding a scale to a finished plot only triggers
# "Scale for fill is already present", and key_glyph cannot be set on an existing
# layer -- adding a second geom_histogram to change it silently double-plots.

bird_fill <- function(colour, key = NULL) {
  list(
    scale_fill_manual(values = c("TRUE" = colour, "FALSE" = OTHER_GREY),
                      labels = c("TRUE" = "Birds", "FALSE" = "Mammals and Reptiles"),
                      name = NULL),
    theme_classic(),
    theme(axis.title = element_text(size = 14),
          axis.text  = element_text(size = 10),
          legend.text = element_text(size = 10))
  )
}

IGL_length_green <- ggplot(all_species_data, aes(x = IGL_TotalLength / 1e6, fill = bird)) +
  geom_histogram(bins = 40, alpha = 0.8, position = "identity") +
  bird_fill(IGL_GREEN) + scale_x_log10() +
  labs(x = "Locus length (Mbp, log scale)", y = "Count") +
  theme(legend.position = "none")

IGL_strand_green <- ggplot(all_species_data, aes(x = IGL_MinDir, fill = bird)) +
  geom_histogram(position = "identity", alpha = 0.8, bins = 40) +
  bird_fill(IGL_GREEN) +
  labs(x = "Fractions of V genes sharing the same orientation", y = "Count")

figure_igl_hist_green <- tag_panels(IGL_length_green + IGL_strand_green)

# Contig length: IGH in blue, IGL in green. Only the IGL panel carries the legend,
# and its "Birds" key is the split green/blue square, saying that both coloured
# panels are birds while everything else is grey.
igh_contig_blue <- ggplot(igh_contig_all, aes(x = ContigLength, fill = bird)) +
  geom_histogram(bins = 40, alpha = 0.8, position = "identity") +
  scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  bird_fill(IGH_BLUE) +
  labs(x = "IGH Contig Length (bp, log scale)", y = "Count") +
  theme(legend.position = "none")

igl_contig_green <- ggplot(igl_contig_all, aes(x = ContigLength, fill = bird)) +
  geom_histogram(bins = 40, alpha = 0.8, position = "identity",
                 key_glyph = draw_key_bird) +
  scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  bird_fill(IGL_GREEN) +
  labs(x = "IGL Contig Length (bp, log scale)", y = "Count")

figure_contig_green <- igh_contig_blue | igl_contig_green

figure_igl_hist
figure_igh_igl_contig_sd

# Only the histogram version is saved, at the narrower canvas.
# figure_1ab is the density version (locus_l_comp and locus_strand_comp both use
# geom_density); it is still built above and prints to the viewer, but nothing in
# the pipeline writes it. figures/manuscript_Sept/Figure1AB_resized.svg is
# 735 x 354 pt, i.e. 980 x 472 px at 96 dpi.
save_fig("Figure1AB_resized.svg",     figure_1ab_hist, width = 980)
save_fig("Figure1_contig_len.svg",    figure_contig)
save_fig("IGL_histograms.svg",         figure_igl_hist)
save_fig("IGH_IGL_contig_strand.svg",  figure_igh_igl_contig_sd)
save_fig("IGL_histograms_green.svg",   figure_igl_hist_green)
save_fig("Figure1_contig_len_green.svg", figure_contig_green)

cat(sprintf("IGH contig length, birds:      %.0f bp\n",
            mean(igh_contig_all[igh_contig_all$bird == TRUE, ]$ContigLength)))
cat(sprintf("IGH contig length, non-birds:  %.0f bp\n",
            mean(igh_contig_all[igh_contig_all$bird == FALSE, ]$ContigLength)))
cat(sprintf("IGL contig length, birds:      %.0f bp\n",
            mean(igl_contig_all[igl_contig_all$bird == TRUE, ]$ContigLength)))
cat(sprintf("IGL contig length, non-birds:  %.0f bp\n",
            mean(igl_contig_all[igl_contig_all$bird == FALSE, ]$ContigLength)))

