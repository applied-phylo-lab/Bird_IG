# Hairpin figure -- sequence identity at the center of diagonal inversions
# compared with the whole alignment and a random window of the same size.
#
# Figures are exported by hand for the manuscript -- the save_fig calls are for
# unattended reproduction, not final artwork.
#
# Labels and fills are deliberately the same as panel C of the fold-back figure
# (repeat_alignment/plot_repeat_alignment.R), which redraws the 15 bp version of
# this comparison beside one worked example. The two go to the same reader, so
# "center 15 bp" has to mean the same thing and look the same in both. If one
# changes, change the other: HAIRPIN_COLS there is this HP_COLS.

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)

source(file.path("/home/kav67/Bird_IG", "plots", "_dataset.R"))

# Output of hairpin.py
palindromes <- fread(file.path(INPUT_DIR, "palindromes.tsv"))

# A cool monochrome, deliberately OFF the viridis identity ramp the dot plots
# and the arm schematics use: the y axis is where a reader takes the percent
# identity from, and a fill that sat on that ramp invited being read as a
# value. Was the flat #a6cee3 / #1f78b4 / #999999 palette.
HP_COLS <- c(random = "#A7BCCF",   # a random window: light slate
             center = "#6E8CA6",   # the putative hairpin tip: the same, deeper
             whole  = "#E2E2E2")   # the whole inversion: the neutral reference

# One label per column of palindromes.tsv, in the wording the fold-back figure
# uses: two lines, lower case, the window width spelled out.
win_label <- function(kind, bp)
  ifelse(kind == "whole", "whole\ninversion",
         sprintf("%s\n%d bp", kind, bp))

#' Long-format identities for the window widths asked for, in plotting order.
#'
#' Each width contributes its random window then its center window; the whole
#' inversion is the single reference and goes last. `kind` is what the fill
#' reads -- random, center or whole -- so colour says which comparison a
#' violin is and never which width.
hairpin_long <- function(df, widths) {
  cols <- c(sprintf("RandomIdentity%dbp", widths),
            sprintf("MiddleIdentity%dbp", widths), "WholeIdentity")
  kinds <- c(rep("random", length(widths)), rep("center", length(widths)),
             "whole")
  bps <- c(widths, widths, NA_integer_)
  # the order the violins stand in: random then center for each width, with
  # the whole inversion at the right
  ord <- c(as.vector(rbind(seq_along(widths),
                           seq_along(widths) + length(widths))),
           length(cols))

  out <- rbindlist(lapply(seq_along(cols), function(i)
    data.table(region = win_label(kinds[i], bps[i]),
               kind   = kinds[i],
               identity = suppressWarnings(as.numeric(df[[cols[i]]])))))
  out <- out[!is.na(identity)]
  out[, region := factor(region, levels = win_label(kinds[ord], bps[ord]))]
  out[, kind := factor(kind, levels = c("random", "center", "whole"))]
  out[]
}

#' The violins, drawn exactly as panel C of the fold-back figure draws them.
#'
#' Full-opacity fills (they are already set at the lightness the rest of the
#' figure uses), a thin grey violin outline, a narrow boxplot inside, and an
#' axis in percent with no label above it -- the figure legend says what the
#' comparison is.
hairpin_violins <- function(d, base_size = 14) {
  ggplot(d, aes(x = region, y = identity, fill = kind)) +
    geom_violin(trim = FALSE, alpha = 1, colour = "grey45", linewidth = 0.3) +
    geom_boxplot(width = 0.2, colour = "grey20", alpha = 0.7,
                 outlier.shape = NA, linewidth = 0.3) +
    scale_fill_manual(values = HP_COLS, guide = "none") +
    scale_y_continuous(breaks = seq(0, 100, 20),
                       labels = function(v) paste0(v, "%"),
                       expand = expansion(mult = c(0.04, 0.06))) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = base_size) +
    theme(axis.text = element_text(colour = "grey25"),
          axis.title = element_blank())
}

# Every window width hairpin.py scores, to show the result does not depend on
# the assumed loop length.
p_hairpin_all <- hairpin_violins(hairpin_long(palindromes, c(10, 20, 50)))

# The manuscript version: the 15 bp window alone, which is the one panel C of
# the fold-back figure redraws.
p_hairpin <- hairpin_violins(hairpin_long(palindromes, 15))

p_hairpin_all
p_hairpin

# Not the wide 1472x472 default: these are violin panels, and the hand-exported
# figures/hairpin.svg is 639 x 466 pt -- close to square. Sizes kept in inches.
save_fig("hairpin_all_windows.svg", p_hairpin_all,
         width = 9, height = 5, units = "in", dpi = FIG_DPI)
save_fig("hairpin.svg",             p_hairpin,
         width = 7, height = 5, units = "in", dpi = FIG_DPI)
