# plots/manuscript/

The six scripts that produce manuscript figures. Everything else in `plots/` is
exploratory.

| Script | Saves |
|--------|-------|
| `Figure1AB.R` | `Figure1AB_resized.svg`, `Figure1_contig_len{,_green}.svg`, `IGL_histograms{,_green}.svg`, `IGH_IGL_contig_strand.svg` |
| `figure_1c.R` | `Figure1C.svg` — avg inversion length \| genes in inversion region \| phylolm scatter |
| `mindir_tree.R` | `mindir_tree_current_weighted.svg` — the butterfly |
| `manhattan_plot.R` | `manhattan_inversions_bHaeMex1{,_IGL}.svg`, `manhattan_covered_fraction_bHaeMex1.svg`, `manhattan_inversions_bPasDom1{,_marked}.svg`, `manhattan_covered_fraction_bPasDom1.svg`, `manhattan_inversions_bBucCla1{,_marked,_hp}.svg`, `manhattan_covered_fraction_bBucCla1.svg`, `hp_vs_inversions_bBucCla1.svg` |
| `hairpin_identity.R` | `hairpin.svg`, `hairpin_all_windows.svg` |
| `rss_position_oriented.R` | `IGH_IGL_RSS_pos_oriented.svg` |
| `rss_correlation.R` | **nothing** — builds `p_combined_simple`, the left panel of the figure above, and is sourced by it |

17 figures per dataset version; a clean run of all six exits 0 for both v1 and v2.
The revision uses **v2** (`DATASET <- "v2"` in `plots/_dataset.R`); `figures/v2/`
holds a complete set, including both manhattan panels.

Plus the PatchWorkPlot dot plots, chiefly `{INPUT_DIR}/patchworkplot/plots_fig1c/`
(house finch, tawny owl, European golden plover, chicken, ostrich).

Several panels are built but deliberately not saved — the two-panel `mindir_tree`
view, `p_locus`/`p_strand` from Figure 1C, and the other RSS panels. They print to
the viewer and can be exported by hand; the pipeline just doesn't write figures
nobody uses.

## The manhattan panel: house finch, house sparrow, common goldeneye

The submitted panel used the house finch (`bHaeMex1.pri`), whose IGH locus sits
on an **unplaced contig** (`JAPYKC010000061.1`), so it has no position on a
chromosome axis. No house finch haplotype has IGH assigned -- all 34 carry it on
an unplaced contig -- so the replacement had to be another species. The house
sparrow (`bPasDom1_pri`, GCA_036417665.1) has IGH on chromosome 36 and the
highest inversion load of any IGH-assigned species: 3,312 inversions over
357.7 kb with 655 V genes, against the house finch's 859 over 108.0 kb.

A second replacement panel uses the **common goldeneye** (`bBucCla1_pri`,
GCA_964059595.1, DToL), IGH on chromosome 33 -- a different order
(Anseriformes), so the result is not a songbird peculiarity. Its self-alignment
took ~27 min for 538 contigs.

All three panels are built; none is deleted. Rebuilding the sparrow inputs:

```bash
conda activate snakemake
python manhattan_plot_inversion_coverage/self_align_inversions.py \
  -i '/local/storage/dhardesty/assemblies/#Birds/Songbirds/House_Sparrow/GCA_036417665.1_bPasDom1.hap1_genomic.fna' \
  -o $INPUT_DIR/Songbirds/House_Sparrow/bPasDom1_pri/self_align_contigs/ -c 12
python manhattan_plot_inversion_coverage/sliding_window2.py \
  --bed $INPUT_DIR/Songbirds/House_Sparrow/bPasDom1_pri/self_align_contigs/all_inversions.bed \
  -w 357659 \
  --out $INPUT_DIR/Songbirds/House_Sparrow/bPasDom1_pri/self_align_contigs/window_summary_deduplicated.tsv
```

The **trailing slash on `-o` is required**: `self_align_inversions.py` writes with
string concatenation but reads back with `os.path.join`, so without it the
combined BED comes out empty and says nothing. Step 1 took ~95 min on 12 cores
(chromosome W alone accounted for most of it); step 2 takes 8 seconds, so
re-windowing at other sizes is free once the BED exists.

`-w 357659` is the IGH locus length. `sliding_window2.py` counts only inversions
with **both** ends inside a window, so counts scale faster than linearly with
window size and a locus has to be judged against windows of its own size. The
house finch's 108,520 was the same idea -- it is the end coordinate of that
locus, making window 1 of its contig exactly the locus. The two panels' y-axes
are therefore not comparable to each other.

Locus coordinates for the markers come from each haplotype's
`refined_ig_loci/summary.csv`, **not** from the `*_IGH.bed` / `*_IGL.bed` files,
which are indexed within the extracted locus sequence (starting at 10,000, the
upstream flank) rather than along the chromosome.

On this background the sparrow IGH window is the genome maximum -- 2,796
inversions, rank 1 of 3,647 windows, `covered_fraction` 0.877 -- and IGL holds
none. The same holds in every species measured so far, each at its own locus
length:

| species | window | windows | IGH window | rank | `covered_fraction` |
|---------|-------:|--------:|-----------:|-----:|------:|
| house finch `bHaeMex1` | 108,520 | 10,489 | 860 | 1 | 0.818 |
| house sparrow `bPasDom1` | 357,659 | 3,647 | 2,796 | 1 | 0.877 |
| common goldeneye `bBucCla1` | 83,825 | 13,645 | 489 | 1 | 0.539 |

Because each panel uses its own window size, **the y-axes are not comparable
between panels** -- compare the rank or `covered_fraction`, not the counts. A
shared window is worse, not better: at a common 83,825 bp the sparrow drops from
rank 1 to rank 5, purely because a window that small cannot contain its
long-range inversions (both ends must be inside). The script header still describes the figure as showing the loci against a
genome-wide background; it no longer claims they are unremarkable, because at
matched window size they are not.

`{INPUT_DIR}/ig_chromosome_assignment{,_by_species,_by_contig}.tsv` record which
haplotypes and species have IGH/IGL on an assigned chromosome, if another swap
is ever needed.

### Homopolymer richness (goldeneye only)

`/local/storage/kav67/goldeneye/bBucCla1.pri.hp10kb.bed` gives the homopolymer
fraction of every 10 kb bin. Its bins are keyed by **RefSeq** accession (`NC_*`)
while the window summaries use **GenBank** (`OZ*`), so the join runs through the
assembly report, which carries both; all 538 sequences map 1:1. Each 83,825 bp
window takes the mean of the ~8.4 bins whose midpoint falls inside it, and all
13,645 windows end up with a value.

Two figures come out of it: `manhattan_inversions_bBucCla1_hp.svg` (the same
panel coloured by homopolymer fraction) and `hp_vs_inversions_bBucCla1.svg`
(inversion count against homopolymer fraction, per window).

**There is no window-level relationship.** Spearman rho = 0.015 (p = 0.08),
Pearson r = 0.034 (p = 7e-05, significant only because n = 13,645); mean
homopolymer fraction is flat across inversion-count bins (0.292-0.310). The
IGH window is mildly rich -- 0.308, the 94th percentile -- which is weak next to
its being rank 1 of 13,645 on inversion count. Windows are not independent, so
read the effect size, not the p-value.

**The signal is at chromosome level.** Mean homopolymer fraction per chromosome
(>= 10 windows): 33 = 0.372, 30 = 0.336, 34 = 0.328, 31 = 0.322, 28 = 0.305,
against a median of 0.293. The five richest are all microchromosomes and
chromosome 33 -- the one carrying IGH -- is the richest in the genome. So
homopolymer richness tracks microchromosome status, and IGH sitting on a
homopolymer-rich chromosome follows from which chromosome it is on.

Two deliberate choices in these figures, both because the homopolymer axis is
very unevenly populated (5-95% of windows fall in 0.283-0.309; the maximum is
0.461):

- the colour scale is clamped to the 1st-99th percentile with `oob = squish`,
  or a handful of outliers eat the whole ramp and every ordinary window comes
  out the same colour;
- the scatter uses **equal-count deciles** (1,364-1,365 windows each) with the
  mean and its standard error, not a loess. A loess chases the sparse ends and
  draws a U-shape the data do not support.

The ramp is viridis `mako`, reversed, trimmed to 0.1-0.95: single-hue enough to
stay readable, perceptually uniform, and monotonic in lightness so it survives
greyscale printing.

### Marking the IGH chromosome

`manhattan_alt()` takes `highlight_chrom` (default `NULL`, which leaves the
finch and sparrow panels exactly as they were). The goldeneye panels pass
`highlight_chrom = "33"`: that chromosome's points go **black** and the
alternating bands step back from `grey25`/`grey65` to `grey55`/`grey78`, so the
emphasis reads without introducing a hue. It also takes `colour_by` to colour
points by a continuous column instead of the bands -- one function rather than a
near-duplicate per panel.

## Switches

- **`plots/_dataset.R`** — `DATASET <- "v1"` or `"v2"`, which resolves the tree,
  the VGP table and the output directory (`figures/v1/` or `figures/v2/`).
  Currently **`"v2"`** (the revision). Only `figure_1c.R`, `mindir_tree.R`,
  `rss_correlation.R` and `rss_position_oriented.R` read the tree or table, so
  only their numbers change; `Figure1AB.R`, `manhattan_plot.R` and
  `hairpin_identity.R` source it for `save_fig()` alone and their content is
  identical across versions.
- **`mindir_tree.R`** — `GENE_LIST` (`current` / `legacy`) and `AGGREGATION`
  (`weighted` / `mean` / `pooled` / `min_genes`). **`current` + `weighted` is what
  the pipeline runs**; the rest stay available for comparison and the choice is
  recorded in the output filename.

`weighted` matters because MinDir is a per-contig strand fraction and a contig
carrying one gene scores 1.0 by construction (40 of 904 contigs). Weighting by
gene count stops those outvoting real loci, and cuts the worst legacy-vs-current
discrepancy from 0.33 to 0.07 — which makes the choice of gene list close to
cosmetic.

## Saving figures

Figures are exported **by hand** from the RStudio viewer for the manuscript —
better control over font size and framing. Every script still ends with
`save_fig()` so the set reproduces unattended; treat that output as a correctness
check, not as final artwork.

`save_fig()` defaults to **1472 × 472 px at 96 dpi**, matching the hand-exported
figures. Exceptions set their own size: `Figure1AB_resized.svg` (980 px wide), the
hairpin violins, and the `mindir_tree` butterfly (9 × 12 in).

Two rendering notes, both the result of chasing visual bugs:

- SVGs go through the **cairo** device, the same one RStudio's Export → SVG uses.
  It bakes text into glyph outlines (so text isn't selectable), but `svglite`
  writes a single `font-family` with no fallback, and any viewer lacking that font
  falls back to serif — which made the figures look like Times New Roman.
- Colour bars need `guide_colourbar(raster = FALSE)`. Cairo renders a rasterised
  bar through `<filter>`/`<feImage>`/`<mask>`, which many viewers show as a
  checkerboard.

The butterfly's mirrored axis can't be relabelled through `axis.params$text` —
`ggtreeExtra:::build_axis` only honours that field when the axis has a single
break — so `mirror_axis_labels()` rewrites the tick layer afterwards.

## Gene lists

`rss_correlation.R` reads `gene_list-igl_h3_n7.csv`. The `igl_hN_nM` suffix
records the IGL RSS calling thresholds (heptamer ≤ N, nonamer ≤ M mismatches),
and that choice dominates the figure: IGL RSS detection differs 2.3-fold between
`h3_n7` (32.3%) and `gene_list.csv` (14.0%). IGH is unaffected. `h3_n7` is the
surviving member of the same family as the original `h2_n6`, which no longer
exists on disk.

`gene_list.csv` also carries 25,150 TRA/TRB/TRG/TRD rows, which nothing in this
script filtered — they silently became six loci instead of two. It now filters to
IGH/IGL on load.

`rss_position_oriented.R` reads `gene_list.csv` but filters to IGH/IGL at every
use, so it never had the TCR problem. Its IGL RSS calls come from the stricter
thresholds and so won't match `rss_correlation.R`.

## Cross-script dependency

`rss_position_oriented.R` draws two composite panels using `p_combined_simple`
from `rss_correlation.R`, and skips them with a message if it hasn't been sourced.
The manuscript figure itself doesn't need it.

## Reviewer checks on the Fig 1F phylolm panel

`plots/fig1f_covariate_check.R` (in `plots/`, not here — it saves statistics, not
a manuscript figure) answers two review comments on the inversions-vs-V-genes
panel built above: whether the slope survives a length covariate, and how much
phylogenetic signal log inversion count carries on its own. It rebuilds the trait
table with the same join keys and per-species logging as the panel, so its
baseline model reproduces the published β exactly.

Local HiFi coverage, the reviewer's other suggested covariate, cannot be fitted
across species: `read_support/` needs a read-to-assembly BAM and one exists for
a single bird (`bAgePho2`). The script fits two lengths instead — the IGH locus
length LASTZ was run on (`total_seq_length`) and the full contig length
(`EndPos / RelEnd`, as in `plots/contig_length_vs_inversions.R`).

Writes `fig1f_covariate_check.txt`, `fig1f_covariate_check_models.tsv` and
`fig1f_covariate_check_coefficients.svg` into `figures/{DATASET}/`. Runs clean on
both v1 and v2; the conclusions are the same for each.

Three further covariates cover **contiguity** rather than length, which is the
sharper version of the same worry (a badly assembled locus loses inversions *and*
V genes, which would manufacture the correlation): `IGH_NumContigs` and the
chromosome-vs-unplaced flag from `ig_chromosome_assignment.tsv`, and
`locus_frac_main`, the fraction of a haplotype's IGH V genes on the contig the
panel actually analyses (from `summary_features.csv`). Gap content inside the
extracted locus is read from `refined_ig_loci/igloci_fasta/` and reported but not
fitted — the loci are effectively gapless (≤600 bp of N), so fragmentation
*within* the locus is not a candidate explanation.

The script also answers "how much does the phylogeny explain inversion count?",
which λ and K do not: leave-one-out prediction from the tree alone, intercept-only
model comparison (white/λ/BM/OU), between-order variance, and the ceiling set by
within-species haplotype replication.
