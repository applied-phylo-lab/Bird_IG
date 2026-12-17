# plots/manuscript/

The six scripts that produce manuscript figures. Everything else in `plots/` is
exploratory.

| Script | Saves |
|--------|-------|
| `Figure1AB.R` | `Figure1AB_resized.svg`, `Figure1_contig_len{,_green}.svg`, `IGL_histograms{,_green}.svg`, `IGH_IGL_contig_strand.svg` |
| `figure_1c.R` | `Figure1C{_cov-<covariates>}{_completeloci}.svg` — avg inversion length \| V genes in inversion region \| phylolm scatter |
| `mindir_tree.R` | `mindir_tree_{current,legacy,demirrored,legacy_demirrored}_weighted.svg` — the butterfly; the `*demirrored` settings remove the IGH strand mirroring, see below |
| `manhattan_plot.R` | `manhattan_inversions_bHaeMex1{,_IGL}.svg`, `manhattan_covered_fraction_bHaeMex1.svg`, `manhattan_inversions_bPasDom1{,_marked}.svg`, `manhattan_covered_fraction_bPasDom1.svg`, `manhattan_inversions_bBucCla1{,_marked,_hp}.svg`, `manhattan_covered_fraction_bBucCla1.svg`, `hp_vs_inversions_bBucCla1.svg`, `chrom_size_hp_bBucCla1.svg`, `chrom_hp_inversions_bBucCla1.svg` |
| `hairpin_identity.R` | `hairpin.svg` (the 15 bp comparison), `hairpin_all_windows.svg` (10 / 20 / 50 bp as well) — labels and `HP_COLS` are deliberately identical to panel C of `repeat_alignment/plot_repeat_alignment.R`'s fold-back figure, which redraws the 15 bp version; change one and change the other |
| `rss_position_oriented.R` | `IGH_IGL_RSS_pos_oriented.svg` |
| `species_tree.R` | `species_tree_{informal,taxonomic}.svg` — the 121-tip species tree alone, hanging downwards on a 1472 x 500 canvas, dotted leaders aligning the tips on a common baseline, the five Figure 1C species picked out with a shaded box over the terminal branch and a leader in the same colour. `informal` labels the 13 VGP-table groups of 2+ species (Songbirds, Waterfowl, …), `taxonomic` the 14 Linnaean orders of 2+ species (Passeriformes, Galliformes, …); labels stack onto further rows where the words collide |
| `rss_correlation.R` | **nothing** — builds `p_combined_simple`, the left panel of the figure above, and is sourced by it |

17 figures per dataset version; a clean run of all six exits 0 for both v1 and v2.
The revision uses **v2** (`DATASET <- "v2"` in `plots/_dataset.R`);
`archive/figures_v1_v2/v2/` holds a complete rendered set, including both manhattan
panels. A fresh run still writes to `figures/{DATASET}/`, not into the archive.

**`figures/manuscript_december/`** is the December revision set: the same v2
dataset re-rendered on the de-mirrored V gene calls (`DEMIRRORED <- TRUE`, also
in `_dataset.R`). 24 figures, all six scripts exit 0. Filenames match
`archive/figures_v1_v2/v2/` one for one, so the two folders diff directly — that
diff is the record of what de-mirroring changed. Send a run somewhere other than
`figures/{DATASET}/` with the environment variable:

```bash
BIRD_IG_FIG_SUBDIR=manuscript_december Rscript plots/manuscript/figure_1c.R
```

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
(inversion count against homopolymer fraction, per window). The coloured panel
drops the vertical IGH/IGL rules the greyscale panels use -- the colour already
carries information and a black rule across it competes -- and writes each
IGH name beside its own point instead, via `label_locus_point()`. IGL is not
labelled there: its window sits in the dense band of zero-inversion windows
along the axis, where a label is only clutter. The dots are slightly larger
(1.4 against the default 0.9) so the hue is legible.

**There is no window-level relationship**, at either window size: Spearman
rho = 0.015 at 83,825 bp and -0.0015 at 10 kb, where each window is exactly one
homopolymer bin and no averaging is involved. Spearman rho = 0.015 (p = 0.08),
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
- the scatter is plain points, with no fitted line. A loess was tried and
  dropped (it chased the sparse ends into a U-shape the data do not support),
  and so was an equal-count decile summary drawn over the top: with no trend to
  show, both were decoration that implied one.

The ramp is viridis `mako`, reversed, trimmed to 0.1-0.95: single-hue enough to
stay readable, perceptually uniform, and monotonic in lightness so it survives
greyscale printing.

### Why the window is 83,825 bp and not something round

`goldeneye_panels()` takes the window size as an argument, so another size is a
second call away. A flat 10 kb was built and dropped:

| window | windows | IGH best window | rank | genome max |
|--------|--------:|----------------:|-----:|-----------:|
| 83,825 bp (IGH locus length) | 13,645 | 489 | **1** | 489 (= IGH) |
| 10,000 bp | 114,073 | 31 | 6 | 90 (chr 1) |

At 10 kb the 83,825 bp locus is spread over nine windows, and
`sliding_window2.py` counts only inversions with **both** ends inside a window,
so every inversion whose arms are more than 10 kb apart -- most of what makes
this locus distinctive -- is dropped. The peak is divided and then truncated,
and IGH falls to 6th behind a window on chromosome 1. It was worth checking
because 10 kb pairs 1:1 with the homopolymer bins, and the homopolymer result
is the same either way (Spearman rho = 0.015 at 83,825 bp, -0.0015 at 10 kb).

### Chromosome size, not micro vs macro

`chrom_size_hp_bBucCla1.svg` plots mean homopolymer fraction per chromosome
against chromosome length, one point each, shape by class, with every
chromosome under 10 Mb named. The labels are repelled but the leader lines are
switched off (`min.segment.length = Inf`) -- the lines were the thicket, not the
labels.

**These means come from the 10 kb bins directly, not from the windows**, and so
do not depend on the window size. The window summary only exists where there
are inversions, so window-based means cover a biased subset of each chromosome:
chromosome 36 would be built from 8 windows against 103 bins' worth of
sequence and come out 0.019 too low, and chromosomes 37, 38 and 39 -- the three
smallest, and the most informative for a size trend -- would vanish altogether
for carrying no inversions at all. Mean inversions per window is window-based
and kept as a separate column.

Boxplots of micro vs macro were built first and dropped, because the split
shows nothing: mean homopolymer fraction is 0.296 (macro 1-10), 0.297
(micro 11-39) and 0.296 (Z). Micro/macro is the wrong cut. Richness rises as
chromosomes get **small**, and chromosomes 11-27 are nominally micro but still
27.1 down to 6.8 Mb, so they sit with the macros at 0.29-0.305; only below
about 5 Mb does it climb. Spearman rho = **-0.633** over 40 chromosomes.

| chromosome | length | mean homopolymer fraction |
|---|---:|---:|
| 39 | 0.118 Mb | 0.390 |
| 38 | 0.217 Mb | 0.383 |
| 37 | 0.251 Mb | 0.380 |
| **33 (IGH)** | **1.98 Mb** | **0.372** |
| 36 | 1.03 Mb | 0.342 |
| 30 | 4.19 Mb | 0.336 |
| macrochromosomes and Z | 33-131 Mb | 0.293-0.297 |

Chromosome 33, which carries IGH, is the richest chromosome above 1 Mb and
fourth overall, and it also has the highest mean inversion count per window
(33.8). IGH therefore sits on a small, homopolymer-rich, inversion-dense
chromosome -- but that is a property of the chromosome, not evidence that
homopolymers drive the inversions.

Whether the two are associated depends on the scale you ask at, and the two
scales disagree in sign -- Simpson's paradox, so a single pooled number is
misleading.

**Between chromosomes: positive, but it is a chromosome-length effect.**
Inversions per Mb of whole chromosome against mean homopolymer fraction -- this
is `chrom_hp_inversions_bBucCla1.svg`, which shares its shapes and labelling
rule with the size panel:

| test | n | Spearman rho | p |
|------|--:|-------------:|--:|
| all chromosomes | 40 | +0.508 | 0.00095 |
| chromosome length partialled out | 40 | +0.573 | 0.00015 |
| microchromosomes only | 29 | +0.492 | 0.0074 |
| **micros, chromosome length partialled out** | 29 | **+0.281** | **0.14** |
| **micros under 10 Mb only** | 17 | **+0.189** | **0.47** |
| macrochromosomes + Z only | 11 | +0.836 | 0.0026 |

Counts are **deduplicated**: `all_inversions.bed` lists each inversion twice,
once per arm, and the duplication is uneven -- the raw/dedup ratio runs from 1
to 2 across chromosomes (1.505 overall, 179,942 rows for 119,593 inversions).
`sliding_window2.py` dedups before windowing, so raw counts would not be on the
same footing as the rest of the pipeline. Using raw counts instead gives +0.474
rather than +0.508; using the fraction of the chromosome covered by inversions
gives +0.515, and +0.597 with length removed. The choice of measure does not
change any conclusion.

**It does not survive within either class.** Microchromosomes are the only
group where homopolymer fraction really varies (range 0.098, against 0.0035
across all macros plus Z), and within them homopolymer fraction is almost a
pure proxy for chromosome length: rho = **-0.886** (p = 6e-07). Partial out
length and the association drops to +0.268 (p = 0.16); narrow the length range
instead, to micros under 10 Mb, and it is +0.154 (p = 0.55).

The macro-only +0.836 is not support either. Homopolymer fraction spans
0.294-0.297 there -- the ranks turn on differences of ~0.001 -- and within
macros both variables track length in the same direction (hp ~ length +0.682,
inversions per Mb ~ length +0.791, n = 11). Note that is the *opposite* sign to
the genome-wide hp/length relationship, which is a further sign the macro
numbers are not measuring what the label says.

So the whole-genome +0.508 is an aggregation of two confounded within-group
patterns, not evidence that homopolymer content and inversion density are
related. An earlier version of this file called it "robust"; the robustness
checks run then (dropping extremes, splitting by class) did not address the
length confound inside each class, and this supersedes that.

The panel says the same thing by eye: among the homopolymer-rich
microchromosomes, 34, 33 and 37 carry 1,594 / 1,148 / 450 inversions per Mb
while 36, 38 and 39 carry 10 / 32 / 0.

**Within chromosomes: flat to negative.** Of the 30 chromosomes with at least
20 windows and 10 carrying inversions, 8 reach p < 0.05 against 1.5 expected by
chance -- so there is real structure -- but the significant ones are mostly
*negative* (32: -0.485, 30: -0.363, 21: -0.212; "Unplaced" at -0.453 is not a
chromosome and is confounded by scaffold identity).

**Pooled over all windows the two cancel**: rho = +0.015 (p = 0.08, n = 13,645),
and -0.0015 at 10 kb. Conditioning makes it unstable rather than clearer --
windows with >= 1 inversion give -0.170 (p = 3e-11, n = 1,501) and windows with
>= 5 give +0.209 (p = 0.001, n = 232) -- which is selection on the outcome, not
a finding.

Earlier drafts of this file called the chromosome-level result "suggestive, not
established" and quoted a per-window chromosome mean of +0.764; the first was
too cautious and the second was inflated by window coverage (the window summary
spans only 0 to the last inversion on a sequence, so clustered inversions give
few windows and a high mean). Use inversions per Mb.

The defensible statement is that homopolymer richness is a property of short
chromosomes and does not predict which windows carry inversions. The IGH window
makes the point on its own: rank 1 of 13,645 on inversion count, but only the
94th percentile on homopolymer fraction.

**The coloured manhattan panel shows this without needing a second figure**, and
the legend can say so. On its clamped ramp (0.276-0.355, 0 = palest,
100 = darkest):

- the IGH peak sits at **41%** of the ramp, against a genome mean of 26% -- a
  mid-tone, not a dark point;
- mean colour position is flat across inversion-count bins: 26 (zero
  inversions), 28, 28, 21, 43, 32 (>100);
- **1,125 of the 1,365 darkest windows have zero inversions**;
- and chromosome 33 makes the point internally: most of its windows saturate
  the dark end, but several of those -- at 502,950, 754,425, 1,173,550,
  1,508,850 and 1,676,500 -- carry no inversions at all, while the inversion
  peak at 1,844,150 is one of the paler windows on the chromosome.

### Summarising homopolymer content per chromosome: mean, max or a quantile?

The mean is confounded with chromosome length, so the obvious alternative is
the most homopolymer-rich window on each chromosome. **It does not work, and
the reason is a ceiling.** Almost every chromosome contains at least one 10 kb
bin at around 0.50 homopolymer fraction regardless of its size -- chromosome 2
(120 Mb) peaks at 0.518, chromosome 17 at 0.500, chromosome 15 at 0.500 -- so
the maximum carries almost no information. Only 33 (0.572) and 34 (0.529)
stand out at all.

Against inversions per Mb, n = 40, with and without chromosome length removed:

| summary | rho | p | rho, length removed | p |
|---------|----:|--:|--------------------:|--:|
| mean | +0.508 | 0.001 | +0.573 | 0.0002 |
| **max** | **+0.085** | **0.60** | **+0.081** | **0.62** |
| 99th percentile | +0.276 | 0.085 | +0.352 | 0.027 |
| 95th percentile | +0.219 | 0.18 | +0.440 | 0.005 |
| fraction of bins > 0.35 | +0.269 | 0.093 | +0.352 | 0.027 |

The max is at least not a sampling artefact (rho = -0.032 against the number of
bins, so longer chromosomes do not win simply by having more chances), unlike
the quantiles, which track length almost as strongly as the mean does
(95th percentile vs bin count: rho = -0.830).

And within microchromosomes with length partialled out, none of them survives:
mean +0.281 (p = 0.14), max +0.233 (p = 0.22), 99th percentile +0.348
(p = 0.065), fraction > 0.35 +0.255 (p = 0.18). (The max and quantile rows were
computed on raw counts; deduplicating shifts them by a few hundredths and
changes nothing.)

So the choice of summary is not what is holding the chromosome-level result
back. There is nothing there to find.

### Window level, with chromosome controlled

Windows are the better unit of analysis -- a chromosome mean confounds
homopolymer content with chromosome length, as above, while a window does not.
Taking the 13,438 windows on named chromosomes (dropping unplaced scaffolds,
which are not a chromosome):

| test | rho / coefficient | p |
|------|------------------:|--:|
| pooled, chromosome ignored | rho = +0.054 | 5.6e-10 |
| ranks taken within each chromosome, then pooled | rho = +0.040 | 4.5e-06 |
| quasipoisson count model, chromosome as fixed effect | **-14.5** per unit hp | 8.3e-05 |
| microchromosome windows only, within chromosome | rho = +0.014 | 0.41 |
| chromosome 33 alone (24 windows) | rho = -0.128 | 0.55 |

**These do not agree on the sign.** The rank tests give a small positive, the
count model a clear negative (+0.01 homopolymer fraction multiplies the
expected count by 0.865). The rank tests are unreliable here because 89% of
windows hold zero inversions and are all tied, while the count model is fitting
quasipoisson to extremely overdispersed, zero-inflated data where a handful of
windows carry hundreds of counts. Both are "significant" only because n is
13,438; the rank effect explains 0.16% of the variance.

So the window-level answer is that there is no reliable relationship, which is
what the pooled figure (rho = +0.015 over all 13,645 windows including unplaced
scaffolds) says too. Note the pooled value moves from +0.015 to +0.054 simply
by dropping unplaced scaffolds -- another sign the signal is noise.

The matched-window analysis below is this idea done properly: rather than
fitting a trend to a flat, zero-inflated cloud, it asks whether IGH is still
exceptional among windows of the same homopolymer content. That test is
decisive where these are not.

### Is IGH still an outlier against homopolymer-matched windows?

Yes, and by a wide margin. Taking the windows whose homopolymer fraction is
close to the IGH window's (0.308) and asking how many of them beat its 489
inversions:

| matched set | n | windows above IGH | percentile | p |
|-------------|--:|------------------:|-----------:|--:|
| all windows (unmatched) | 13,645 | 0 | 99.99 | 7.3e-05 |
| hp within +/- 0.002 | 425 | **0** | 99.76 | 0.0023 |
| hp within +/- 0.005 | 1,313 | **0** | 99.92 | 0.00076 |
| hp within +/- 0.010 | 4,086 | **0** | 99.98 | 0.00024 |
| nearest 200 windows by hp | 200 | **0** | 99.50 | 0.005 |
| hp +/- 0.005, chromosome 33 removed | 1,311 | **0** | 100.00 | 0.00076 |
| chromosome 33 alone (all 24 windows) | 24 | **0** | 95.83 | 0.04 |

Nothing beats it in any matched set, including one that excludes its own
chromosome. In the +/- 0.005 band (hp 0.303-0.313) the median window holds 0
inversions and the 95th percentile holds 1; the runner-up has 206 against
IGH's 489.

The p-values are exact permutation values and are floored by the size of each
matched set (the best attainable at n = 425 is 1/426 = 0.0023), so the smaller
sets are not weaker evidence -- they are at their resolution limit.

This is the direct answer to "could the inversion peak just be homopolymer
content?". It is not.

### Marking the IGH chromosome

`manhattan_alt()` takes `highlight_chrom` (default `NULL`, which leaves the
finch and sparrow panels exactly as they were). The goldeneye panels pass
`highlight_chrom = "33"`: the bands alternate **black** and `grey65`, and the
named chromosome is forced to black wherever it would otherwise have landed on
the grey one. It also takes `colour_by` to colour
points by a continuous column instead of the bands -- one function rather than a
near-duplicate per panel.

## Switches

- **`plots/_dataset.R`** — `DATASET <- "v1"` or `"v2"`, which resolves the tree,
  the VGP table and the output directory (`figures/v1/` or `figures/v2/` — the
  previously rendered sets now live in `archive/figures_v1_v2/`).
  Currently **`"v2"`** (the revision). Only `figure_1c.R`, `mindir_tree.R`,
  `rss_correlation.R` and `rss_position_oriented.R` read the tree or table, so
  only their numbers change; `Figure1AB.R`, `manhattan_plot.R` and
  `hairpin_identity.R` source it for `save_fig()` alone and their content is
  identical across versions.
- **`mindir_tree.R`** — `GENE_LIST` (`current` / `legacy`), `AGGREGATION`
  (`weighted` / `mean` / `pooled` / `min_genes`) and `ORDER_LABELS`
  (`taxonomic` / `informal`). **`current` + `weighted` + `taxonomic` is what
  the pipeline runs**; the rest stay available for comparison and the choice is
  recorded in the output filename.

`weighted` matters because MinDir is a per-contig strand fraction and a contig
carrying one gene scores 1.0 by construction (40 of 904 contigs). Weighting by
gene count stops those outvoting real loci, and cuts the worst legacy-vs-current
discrepancy from 0.33 to 0.07 — which makes the choice of gene list close to
cosmetic.

`ORDER_LABELS` controls the clade names. `taxonomic` reads `TaxOrder` from
`species_annotation_summary.tsv` (Linnaean orders; covers all 123 tips, so all
28 orders are labelled). `informal` reproduces the submitted figure from the
VGP table's `Order` column — English group names that are not taxonomic orders:
`MiscBirds` lumps ~30 species across 20 orders and so goes unlabelled, and
`Songbirds` / `Suboscines` are suborders of Passeriformes. Reviewer asked for
consistent naming, so the revision uses `taxonomic`.

### The two marked clades

The figure bands the two clades where IGL loses its orientation bias, each defined by
taxonomy rather than by a hardcoded tip list, and each checked at run time to be
monophyletic **and** exclusive on the tree before it is drawn:

| clade | definition | species on tree | IGL MinDir |
|-------|-----------|-----------------|-----------|
| Galliformes | `TaxOrder == "Galliformes"` | *Lagopus muta*, *Tetrao urogallus*, *Gallus gallus* | 0.533–0.608 |
| Daedalornithes | `Family ∈ {Aegothelidae, Hemiprocnidae, Apodidae, Trochilidae}` | *Hemiprocne comata*, *Aegotheles albertisi*, *Calypte anna* | 0.625–0.778 |

The two sit either side of the Galloanserae/Neoaves split, so the losses are
independent.

**Daedalornithes, not Strisores.** Daedalornithes (Sangster 2005, *Zootaxa*
799:1–6) is the crown clade Aegothelidae + Apodiformes — owlet-nightjars,
treeswifts, swifts and hummingbirds. The other three strisorean lineages in the
dataset fall outside it and keep their bias: *Podargus strigoides* 1.000,
*Caprimulgus europaeus* 1.000, *Nyctibius grandis* 0.957. Marking "Strisores"
would therefore assert a loss in three species that do not show one. Branching
order after Chen, White & Field 2019 (*Diversity* 11:143): Caprimulgidae, then
(Steatornithidae + Nyctibiidae), then Podargidae, then Daedalornithes.
`TaxOrder` uses `Caprimulgiformes` in the broad BirdLife/AVONET sense (= the
whole of Strisores), which is why the order label reads Caprimulgiformes and
Daedalornithes is drawn as a clade nested inside it.

Eight further species in `gene_list.csv` support both marks but cannot appear:
they are in neither `IGH_VGP_table_v2.tsv` nor `species_annotation_summary.tsv`,
so they have no tree tip. Apodiformes — Common Swift 0.683, Tourmaline Sunangel
0.679, Allen's Hummingbird 0.750, Long-tailed Hermit 0.800; Galliformes —
California Quail 0.563, King Quail 0.565, Mountain Quail 0.652, IMGT chicken
0.633. They belong in the text, not the figure.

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

## figure_1c.R: covariates in the phylolm panel

`PHYLO_COVARIATES` adds terms to the panel's model (`locus_frac_main`,
`locus_length`, `contig_length`, `igh_num_contigs`, `igh_assigned`);
`COMPLETE_LOCI_ONLY` instead drops haplotypes whose IGH locus is not fully on
the analysed contig. Both record themselves in the output filename, so a
covariate run never overwrites the published `Figure1C.svg`. The regression line
is drawn at the covariates' means, not at the raw intercept, so it stays the
partial relationship β refers to.

**`locus_frac_main` is bimodal and should not be read as a continuous covariate.**
Over all 354 IGH haplotypes, 300 (84.7%) sit at exactly 1.0 and the remaining 54
fall between 0.34 and 0.79 — nothing at all between 0.80 and 1.0, because a split
locus loses roughly half its genes rather than a few percent. In the Fig 1F
species set only 9 of 127 are below 1, so as a covariate it is a dummy for nine
species: β = +0.98 ± 0.93 (p = 0.29) on v1 but −0.41 ± 0.32 (p = 0.20) on v2, a
sign flip that shows it is not estimable. `COMPLETE_LOCI_ONLY = TRUE` is the
better control and moves the inversion slope by 0.005 (0.511 → 0.506, n = 114).
It is what the script is now set to.

**The exclusion cancels v2's species gain exactly.** All 7 species v2 adds over
v1 have split IGH loci (`Melospiza melodia`, `Zosterops lateralis`,
`Lycocorax pyrrhopterus`, `Willisornis vidua`, `Falco biarmicus`,
`Trogon surrucura`, `Anser cygnoides`), so v1 and v2 reduce to the *same* 114
complete-locus species and give identical statistics (β = +0.506, p = 4.4e-26,
λ = 0.760). v2 is worth using for the full-data model (123 species) but buys
nothing once partial loci are excluded.

Note a **pre-existing** rendering fault, unrelated to these switches: `save_fig`
sends the panel through the cairo `svg()` device, which fails on the β and λ in
the annotation (`conversion failure ... in 'mbcsToSbcs'`) even in a UTF-8 locale,
so those two glyphs are dropped from the unattended SVG. The published figures
are hand-exported from RStudio, where they render, so this only affects the
reproduction check — but it does mean `figures/*/Figure1C*.svg` is missing its
Greek letters.


## The de-mirrored figure set

`DEMIRRORED <- TRUE` in `plots/_dataset.R` is the single switch. It redirects
four things at once, and `FALSE` restores the submitted behaviour exactly:

| | `FALSE` | `TRUE` |
|---|---|---|
| `GENE_LIST_FILE` | `gene_list-igl_h3_n7.csv` | `strand_mirroring_h3n7_genes.csv` |
| `NUMV_COL` | `NumV` | `NumV_demirrored` |
| `TREE_FILE` / `VGP_TABLE` | `*_v2` | `*_v2_demirrored` |
| iroki annotation | `annotation_iroki_strand_v2.tsv` | `..._v2_demirrored.tsv` |

The two gene lists are **de-mirrored twins of each other**, not different lists:
`scan_strand_mirroring.py` built the second from the first. That matters, because
the `igl_h3_n7` suffix records the IGL RSS calling thresholds and IGL RSS
detection differs 2.3-fold from `gene_list.csv` — keeping the lineage fixed means
`DEMIRRORED` changes one thing only. `mindir_tree.R`'s own `GENE_LIST` switch
keeps the pair selectable by hand (`legacy` ↔ `legacy_demirrored`).

### What moved

| | submitted (v2) | de-mirrored |
|---|---|---|
| phylolm `NumV ~ num_inversions` | β 0.506 ± 0.036, R² 0.632, n=114 | **β 0.534 ± 0.034, R² 0.692, n=112** |
| Figure 1C %-on-+-strand bar | 49.3% ± 5.6 (14–65) | 45.6% ± 11.7 (6–83) |
| IGH MinDir, per species | median 0.515 | median 0.560 |
| IGL MinDir, per species | median 1.000 | median 1.000 |

**The headline result survives.** β barely moves and R² improves — de-mirroring
removes noise from the response, it does not remove the relationship. Both fits
above are `COMPLETE_LOCI_ONLY = TRUE`, which is why n is 114 rather than 123.

The strand bar is the clearest single illustration of the artefact: before
de-mirroring it has almost no variance, because counting both halves of every
mirrored pair forces every species towards 50%.

### Figure 1B now uses our own bird MinDir

`Figure1AB.R` reads `all_species_stats_pruned_12052025.csv`, a fixed
cross-vertebrate input this repo cannot regenerate. Its bird IGH MinDir carries
the mirroring: in that file the near-floor values occur in **bird IGH and nowhere
else** (birds IGH mean 0.616; bird IGL 0.959, mammals 0.978, reptiles 0.958),
which is exactly where the mirroring is.

So the bird rows are now replaced in-script with `species_mindir()`, the shared
aggregation in `_dataset.R` that the MinDir butterfly also uses — the two figures
cannot disagree. **Mammals and reptiles are left exactly as they were**: they are
the comparison, they are not mirrored, and nothing here could recompute them.

116 of 131 birds match; the other 15 are **dropped**, not left on the old numbers,
since a panel mixing corrected and uncorrected birds would be worse than one with
fewer birds. Bird IGH MinDir median lands at 0.568 against ~1.000 for mammals and
reptiles, so the contrast holds — narrower than the submitted 0.588 vs 1.000, but
the same claim.

### Axis wording and panel tags

The MinDir axis in Figure 1B and in the IGL composite reads **"Fractions of V
genes sharing the same orientation"**. The old wording, "Fraction of genes
located on the same strand", survives in one place on purpose: `mind_dir_p`, the
bird-only IGH-vs-IGL panel in `IGH_IGL_contig_strand.svg`, which is a different
figure and was not part of the relabelling.

`IGL_histograms{,_green}.svg` carry **A/B** tags, applied by `tag_panels()`.
`Figure1AB_resized.svg` deliberately does not: Figure 1's tags are set in the
manuscript layout, so tagging here would double them up.

## MinDir and the IGH strand mirroring

`mindir_tree.R` grew two more `GENE_LIST` settings, **`demirrored`** and
**`legacy_demirrored`**, reading the de-mirrored twins of `gene_list.csv` and
`gene_list-igl_h3_n7.csv` from `repeat_alignment/scan_strand_mirroring.py`.
`legacy_demirrored` is the revision default: same calls and same RSS thresholds
as the manuscript figure, mirrors collapsed and nothing else changed.

The gene caller writes nearly every IGH V gene **twice, once per strand**:
62.7% of IGH gene positions are built from two overlapping calls, and every
single one of those carries one `+` and one `-`. MinDir is a majority-strand
fraction, so counting both halves of every gene holds it against its own 0.5
floor. The de-mirrored table keeps one call per gene, choosing the orientation
that is homologous to the locus's certain V genes — a DNA-level test, so
truncated and frameshifted **pseudogene** donors still count.

What changes, per species, weighted aggregation, v2:

| | current | de-mirrored |
| --- | --- | --- |
| **IGH** median (range) | 0.515 (0.500–0.776) | 0.555 (0.500–1.000) |
| **IGL** median (range) | 1.000 (0.533–1.000) | 1.000 (0.517–1.000) |

**IGL barely moves** — it is only 1.8% mirrored, and the TR loci not at all, so
the mirroring is an IGH problem. The clade marks survive: Daedalornithes IGL
MinDir 0.587–0.818 against Great Potoo 1.000 and Tawny Frogmouth 1.000, so the
"IGL orientation bias lost" claim reads the same as before.

**IGH moves a lot**, and the honest reading is that bird IGH V genes really are
close to an even orientation split while IGL is strongly biased — which the
current figure cannot show, because the mirroring pins IGH near 0.5 whatever
the truth is.

Two caveats before this goes in the manuscript:

- De-mirroring costs genes: a median of 32 IGH genes kept per species from 64
  calls, and 12 species drop below 10 genes, where a majority-strand fraction
  is noise. Filter or weight before reading the extremes — one species scores
  1.000 off a single gene.
- The orientation test is a heuristic (k-mer homology to motif-seeded V genes),
  not a validated caller. It agrees with an independent check — genes paired
  across an inverted repeat must read opposite ways, and 19 of 19 do — but it
  has no ground truth behind it.
