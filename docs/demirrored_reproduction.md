# Reproducing the manuscript against the de-mirrored V gene calls

The IGH V gene caller writes nearly every gene **twice**, once per strand, as two
overlapping calls offset by ~105–200 bp. `repeat_alignment/scan_strand_mirroring.py`
collapses each such pair to the one call that is real V sequence as stored, and
corrects the strand of lone calls that were stored reverse-complemented. See
[repeat_alignment/README.md](../repeat_alignment/README.md) for the method, the
validation and the parameter sweep.

This document is the reproduction plan: **what must be re-run, what must not be,
and what it changed.**

> **Status, 2026-12-08.** Done, except the per-haplotype V gene trees, which are
> deliberately skipped. The December figure set is in
> `figures/manuscript_december/` (24 figures, all six manuscript scripts exit 0).
> `DEMIRRORED <- TRUE` in `plots/_dataset.R` is the single switch.

Scale of the change, IGH, the 127 manuscript species:

| | |
|---|---:|
| V calls in `gene_list.csv` | 13,183 |
| merged positions | 8,327 |
| genes after de-mirroring | 6,534 |
| **kept fraction** | **49.6%** |

Per haplotype the kept fraction is **median 0.512 but ranges 0.071–0.801 (sd 0.111)**.
That spread is the whole reason this is not a cosmetic change: the inflation is *not*
a constant factor, so it does not cancel out of a log-scale regression.

---

## Inputs that already exist

Produced by the `--all-sources` scan; they cover **all 411 haplotypes and all six
loci**, not just the manuscript set.

| File (under `INPUT_DIR`) | What it is |
|---|---|
| `strand_mirroring_all_genes.csv` | de-mirrored **drop-in replacement for `gene_list.csv`** — same columns plus `StrandSource` |
| `strand_mirroring_all.tsv` | per haplotype × locus × contig diagnostics, incl. `mindir_calls` / `mindir_genes` |
| `strand_mirroring_all_species.tsv` | the same rolled up per haplotype |
| `{Order}/{Species}/{Hap}/combined_genes_IGH_demirrored.txt` | de-mirrored sibling of `combined_genes_IGH_clean.txt` — **355 files** |

`combined_genes_IGL_demirrored.txt` has **not** been generated. IGL is only 1.8%
mirrored, so it matters much less, but run it for symmetry:

```bash
conda activate snakemake
python repeat_alignment/scan_strand_mirroring.py -i /local/storage/kav67/clean_birds \
  --locus IGL --clean-files -c 12
```

---

## Two traps before you run anything

### 1. Do not overwrite `NumV`

`workflow/rules/align.smk` builds the locus FASTA path from `NumV`:

```
{locus}_{contig}_{numv}Vs.fasta        # e.g. IGH_CM059948.1_169Vs.fasta
```

`find_locus_fasta()` reads that number out of `summary_features.csv`. The files on
disk were named by the *upstream* extraction, so the moment you rewrite `NumV`
every stage-2 job loses its input and Snakemake dies on a missing file — it will not
even re-run, it will just fail. `alignment/self_alignment_bed.py:70` has the same
dependency with no fallback (`inversions/hairpin.py` does glob as a fallback).

**So: add `NumV_demirrored` as a new column and point only the statistics at it.
Never replace `NumV` in place.**

### 2. `NumV` *is* the mirrored call count

`create_summary_tables_clean.R` takes `NumV` straight from
`ig_contig_list.csv`'s `Number of Genes (before filtering)`. That number is identical
to the `gene_list.csv` row count in **125 of 127** haplotypes (13,179 vs 13,183 total).
So every `NumV`-based statistic in the manuscript is computed on roughly **twice** the
real gene count, unevenly inflated. `NumV` is an upstream input, not a pipeline
output, so de-mirroring does not propagate to it on its own.

---

## What does NOT need re-running

Nothing in stages 2–3 reads gene strand or gene identity, so none of it moves:

- **Self-alignments** (`{contig}_{locus}.tsv`) — LASTZ aligns the locus FASTA, not
  the gene calls.
- **`inversion_stats.tsv`, `inversion_details.tsv`, `palindromes.tsv`** — derived
  from the alignments alone.
- **`plots/manuscript/manhattan_plot.R`** (9 figures) — inversion windows.
- **`plots/manuscript/hairpin_identity.R`** — palindrome identity.
- **`sex_check/`**, **`within_species_inversions/`**.
- **`read_support/`** — the inversion and read tracks do not move, but the
  **V gene track does**: `extract_read_support.py` reads
  `{Contig}_{Locus}_strand.bed`, so until the de-mirrored BED exists the
  bottom row of `closeread_combined_*` draws every IGH gene twice. It now
  prefers `*_strand_demirrored.bed` where that exists. Re-run
  `self_alignment_bed.py --demirrored --beds-only` for the haplotype, then
  `extract_read_support.py`; coverage, inversions, alignment and summary come
  back byte-identical.
- **`chromatin_boundaries/`** — the CTCF/DIVAC scan itself is motif-on-sequence; V
  strand enters only as an overlay annotation. Re-run only if you redraw that overlay.

Do not re-run LASTZ or IQ-TREE "to be safe" — they are the expensive stages and the
inputs they read have not changed.

---

## What DOES need re-running

### A. Already done

```r
# plots/manuscript/mindir_tree.R
GENE_LIST <- "demirrored"
```
→ `archive/figures_v1_v2/v2/mindir_tree_demirrored_weighted.svg`

`mindir_calls` reproduces the published `mindir_tree.R` exactly (max |diff| = 0 over
127 species), so the comparison is apples to apples. IGH per-species median MinDir
**0.515 → 0.555** (range 0.500–1.000); IGL **1.000 → 1.000**, essentially unchanged.
The Daedalornithes IGL claim survives.

### B. One-line source switch — done for the figures

Each of these reads `gene_list.csv`; point it at `strand_mirroring_all_genes.csv`.

| Script | Status | Why it moves |
|---|---|---|
| `plots/manuscript/rss_position_oriented.R` | **done** | orients every RSS position against the majority V strand |
| `plots/manuscript/rss_correlation.R` | **done** | the "Strand consistency of RSS genes" block computes `main_strand` |
| `plots/manuscript/mindir_tree.R` | **done** | `GENE_LIST <- "legacy_demirrored"` |
| `plots/manuscript/Figure1AB.R` | **done** | bird rows now use `species_mindir()`; see below |
| `plots/manuscript/figure_1c.R` | **done** | `NUMV_COL` plus the de-mirrored iroki table |
| `tree_analyses/tree_distance_rss.R` | not done | tip labels carry `Strand`; `GENE_LIST` hardcoded at line 15. Depends on the stage-5 trees, which are skipped |
| `tree_analyses/population_v_tree.py` | not done | `--gene-list` flag already exists, so just pass it |
| `tree_analyses/plot_trees_svg.py` | not done | colours tips by strand; depends on the skipped trees |
| `annotation_tables/build_summary_tables.py` | **done** | `--genes` points `load_gene_counts()` and `v_gene_table` at a de-mirrored list; see section F |

The five figure scripts share one switch rather than five paths: `DEMIRRORED` in
`plots/_dataset.R` sets `GENE_LIST_FILE`, `NUMV_COL`, `TREE_FILE`/`VGP_TABLE` and
`TABLE_SUFFIX` together, and `FALSE` restores the submitted behaviour exactly.

**The two gene lists have to stay in the same lineage.** Every manuscript figure
reads `gene_list-igl_h3_n7.csv`, whose suffix records the IGL RSS calling
thresholds, and IGL RSS detection differs 2.3-fold from `gene_list.csv`. So the
de-mirroring was run on that file too, giving `strand_mirroring_h3n7_genes.csv`,
and `DEMIRRORED` swaps between the twins:

```bash
conda activate snakemake
python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
  -g $INPUT_DIR/gene_list-igl_h3_n7.csv --locus all --all-sources --write-genes \
  -o $INPUT_DIR/strand_mirroring_h3n7.tsv -c 12
```

Note `--locus all`. The default is IGH only, which silently yields a gene list
with no IGL in it and an all-`NA` IGL panel downstream.

The RSS figures matter most here: a mirrored pair has an RSS on one member only, and
the de-mirroring picks the better-RSS call in 463/521 (88.9%) of decidable cases
dataset-wide, 34/37 (91.9%) in chicken. So RSS presence *and* orientation both change.

### C. The per-haplotype V gene trees — deliberately skipped

The per-haplotype V gene trees currently contain **each gene twice — once forward,
once reverse-complemented**. That is not a subtle bias; it guarantees spurious
sister pairs at ~100% identity throughout every tree.

**Not done, by decision** — these trees are not used in the manuscript except for
the blackbird. Whoever needs them should know the existing ones are unusable as
they stand. `workflow/rules/trees.smk:16` picks `combined_genes_{locus}_clean.txt`;
point it at `combined_genes_{locus}_demirrored.txt` and re-run stage 5:

```bash
conda activate snakemake
snakemake -s workflow/Snakefile --configfile config/config.yaml \
  --profile workflow/profiles/local -- trees
```

Then the downstream tree figures: `tree_analyses/plot_trees_svg.py`,
`tree_analyses/tree_distance_rss.R`, `paralogs/gene_tree_paralogs.R` (which reads the
**raw** `combined_genes_IGH.txt`, so it needs the path changed too).

`tree_analyses/population_v_tree.py` builds its own trees from `gene_list.csv` and is
independent of stage 5.

### D. The phylolm fits — done, and the headline survives

`NumV` is never overwritten; `NumV_demirrored` sits beside it.

```bash
conda activate bird_ig
Rscript data_prep/create_summary_tables_clean.R -i $INPUT_DIR \
    --exclude config/excluded_haplotypes.csv --demirrored
Rscript data_prep/build_vgp_tables.R -i $INPUT_DIR \
    --suffix _v2_demirrored --numv-col NumV_demirrored
Rscript data_prep/build_iroki_annotation.R -i $INPUT_DIR \
    --suffix _v2_demirrored --numv-col NumV_demirrored
```

### The inversion gene columns, December 10

`inversion_stats.tsv` was built in September from the mirrored BEDs, so its
`total_genes` and `genes_on_inv` counted each IGH V gene about twice, and
`build_iroki_annotation.R` passed `frac_genes_on_inv` through untouched. Both
scripts now take a flag (`summarize_inversions.py --demirrored`,
`build_iroki_annotation.R --inversions PATH`); see `inversions/README.md`.

The headline figure survives: counted de-mirrored over the shared 415 contigs,
the per-species mean fraction of IGHV genes in the inversion-associated region
is **98.50%** against **98.16%** mirrored. 71 of 121 species do not move, 38 go
up, 12 down, and the species at exactly 100% rise from 70 to 96. The
manuscript's "on average 98%" holds either way.

`annotation_iroki_strand_v2_demirrored.tsv` is still the mirrored-gene build, so
figure 1C is unchanged. Rebuild it with `--inversions
$INPUT_DIR/inversion_stats_demirrored.tsv` to adopt the corrected column; only
the 6th bar moves, since the inversions themselves come from the alignments and
are identical (verified on all 415 shared rows).

`summary_features.csv` is byte-identical on its original six columns, and
`IGH_filtered_table.tsv` still has its 417 rows, so the workflow index did not
move. The de-mirrored VGP tables carry their own suffix because dropping the
duplicates pushes *Melopsittacus undulatus* and *Lathamus discolor* below the
`NumV > 2` cut: **125 species instead of 127**. Zero haplotypes changed which
contig is their highest-count one.

`NumV ~ num_inversions`, phylolm lambda model, `COMPLETE_LOCI_ONLY = TRUE`:

| | n | β | R² | λ |
|---|---:|---:|---:|---:|
| `NumV` (submitted) | 114 | 0.506 ± 0.036 | 0.632 | 0.760 |
| `NumV_demirrored` | 112 | **0.534 ± 0.034** | **0.692** | 0.801 |

**β barely moves and R² improves.** De-mirroring takes noise out of the response,
not the relationship. That was not predictable in advance — the kept fraction
runs 0.071–0.801 per haplotype, so this was never a constant shift of intercept.

The five phylolm scripts other than `figure_1c.R` **hardcode the v1 tree and
table** (see the top-level README), so they are still on v1 and still on raw
`NumV`. They need the same two-line treatment when someone wants them.

### E. Gene tracks and dot plots

- `data_prep/build_iroki_annotation.R` — **done**. Its 6th bar is "% of V genes on
  the + strand"; `--numv-col NumV_demirrored` switches it to the de-mirrored gene
  files. The bar went from 49.3% ± 5.6 to 45.6% ± 11.7, which is the clearest
  single picture of the artefact: counting both halves of every pair had forced
  every species towards 50%.
- `alignment/self_alignment_bed.py --demirrored` — **done for Songbirds IGH
  (208 BEDs) and the five Figure 1C species, both loci.** Not cosmetic after all:
  without it the track draws each gene twice, so the black BED double-draws and
  the strand BED fills the margin with overlapping black/grey pairs. Pair it with
  `--beds-only`, or `--force` also rewrites the `{Contig}_{Locus}.tsv` that
  `inversion_stats.tsv` was built from. Originals are left in place.
- `scan_strand_mirroring.py --clean-files --locus IGL` — **done**, 356 files,
  13,724 calls to 9,397 genes (68.5% kept, against 52.9% for IGH).
- PatchWorkPlot — **Figure 1C redone, IGH and IGL**, and the **within-species
  IGH panels redone** (nine species plus the House Finch filtered panel, under
  `/local/storage/kav67/within_species_updated/`; see below). The per-order
  plots are not; the Songbirds one was left as it was found.

#### The within-species IGH panels

All 129 haplotype × contig rows of `within_species_updated/IGH_table.tsv`
already had `{Contig}_IGH_strand_demirrored.bed`, from the Songbirds run above,
except `House_Finch/MA_1_pri` `JBHOIC010000567.1` — a 6-V contig that is not in
`summary_features.csv` at all, so no stage of the pipeline had ever built it a
BED or an alignment. Its line counts match the de-mirrored gene tables exactly
for all 129.

The new configs are `config_demirrored.csv` beside each `config.csv`, and the
plots `patchworkplot_demirrored/`; the originals are left in place. They were
built by **copying each `config.csv` and swapping only the `Annotation`
column**, not by regenerating from the index — the panels are curated subsets
with hand-set `Strand` values that no rule reproduces, so a regenerated config
changes which samples are in the plot. `dotplots/README.md` has the detail, and
`make_config_strand.py --within-species` is there for building a fresh panel
from the index when that is what is wanted.

The track is the **all-genes-black** `{Contig}_IGH_demirrored.bed`, as Figure 1C
uses, not the strand-coloured `*_strand_demirrored.bed` the published
within-species configs pointed at. Both BEDs carry the same de-mirrored genes
and differ only in the colour column, so this changes nothing about which genes
are drawn — but on these panels the grey minus-strand half of the strand track
reads as missing genes rather than as orientation, and orientation is not what
a within-species comparison is showing. `--black` is the flag for it.

Alignments were reused rather than recomputed (byte-identical to a fresh
`lastz` run), which is the difference between minutes and ~16 h: 2,871 of 2,931
came off disk, 60 were computed.

The **Red-winged blackbird** (`RedWinged_Blackbird/config_IGH.csv`,
`patchworkplot_IGH/`) was added the same way afterwards, as
`config_IGH_demirrored.csv` and `patchworkplot_IGH_demirrored/`. Two of its four
de-mirrored BEDs were missing, because `summary_features.csv` has only
`bAgePho0_pri` for RedWinged_Blackbird IGH; they were built by pointing
`self_alignment_bed.py` at the panel's own four-row table instead:

```bash
python alignment/self_alignment_bed.py -i /local/storage/kav67/clean_birds \
    -s $WS/RedWinged_Blackbird/IGH_table_RedWinged_Blackbird.tsv --locus IGH \
    --demirrored --beds-only --order Songbirds --species RedWinged_Blackbird -c 1
```

All ten alignments were reused byte-identically, and both panels report 173
drawn blocks, so only the gene track and the orientation changed.

Its **IGL** panel was redone the same way afterwards, as
`config_IGL_demirrored.csv` and `patchworkplot_IGL_demirrored/`. None of its
five de-mirrored IGL BEDs existed; they were built from
`summary_features_RedWinged_Blackbird.csv`, which does carry all five IGL rows.
De-mirroring barely touches IGL, as expected from the 1.8 % mirroring rate:
108 calls become 105 genes (23->22, 19->18, 22->22, 23->22, 23->21), against
438->273 for its IGH. Orientation needed no correction -- the flanks agree with
the heuristic on all five, `+ + + - -`, now written out explicitly -- and the
row order is the config's, as for IGH.

#### Row order is a flag, and it is not the same for every panel

PatchWorkPlot sorts samples by locus length, longest first, unless told
otherwise: `--shortest-top` reverses it and `--config-order` keeps the config's
own order (`PatchWorkPlot.py:36`). The published panels do not agree on which,
and nothing beside them records the choice:

| ordering | panels |
|---|---|
| `--config-order` | Chestnut_seedeater, Dark_throated_seedeater, Woodhouse_scrub_jay, RedWinged_Blackbird |
| `--shortest-top` | Florida_scrub_jay, Island_scrub_jay, Marsh_seedeater |
| default, longest first | House_Finch (both panels), Ibera_seedeater, Tawny_bellied_seedeater |

Recover it the way the sample list is recovered, from `alignment_stats.csv`:
`Idx1`/`Idx2` are positions *after* the sort, so reading the `Label`/`Idx` pairs
out of the published stats gives the order the rebuild has to match. Five panels
were first rebuilt on the default and re-rendered once this was noticed.

#### `--min-len` is per panel too, and it is recoverable

`alignment_stats.csv` holds exactly the off-diagonal blocks that passed
`length1 >= min_align_len and length2 >= min_align_len` -- `--min-pi` only sets
the colour scale and filters nothing (`py/data_utils.py:207`,
`ReportSummaryAlignmentStats`). So counting its rows against the blocks in
`pairwise_alignments/` solves for the threshold the panel was drawn at.

Every within-species IGH panel used `--min-len 15000` except
**Woodhouse_scrub_jay, which used 10000** (4,434 blocks against 1,126 at
15000). It was first rebuilt at 15000 and re-rendered once this was solved for.
The published IGL panels all used the lower **5000**, except
Woodhouse_scrub_jay's, which again used 10000. The default, if nothing is
passed, is 5000.

The Red-winged blackbird IGL panel was rebuilt at **10000**, to match
Woodhouse's rather than its own published 5000. That is a deliberate change of
content, not just of threshold: it takes the panel from 69 drawn blocks to 14.
What goes is the off-diagonal 5-7 kb V-cassette matches at 75-90 % identity --
the IGL duplication signal -- leaving the single near-continuous syntenic
diagonal per pair, plus the step where `bAgePho1_alt`'s 37 kb locus is ~4.8 kb
short of the others' 42 kb. Nothing between 10000 and 15000 exists in this
panel, so 15000 would have drawn exactly the same 14 blocks.

#### Orientation: neither strand heuristic works on IGH

`Strand` is a display flag -- PatchWorkPlot reverse-complements nothing, it
redirects the alignments when it draws. Where the column is blank it chooses,
by majority strand over the 15 longest blocks against the first config row
(`py/data_utils.py` `_RedefineStrands`). On IGH that is near enough a coin
flip: the V array is a large inverted duplication, so the long blocks between
any two loci come in both orientations in near-equal mass. For the Red-winged
blackbird it put `bAgePho1_alt` and `bAgePho1_pri` the wrong way round relative
to each other, which is visible in the published panel.

`make_config_strand.py --orient-by-genes` is no help here either, for the same
reason: the V genes of an IGH locus sit ~50:50 on the two strands even after
de-mirroring (blackbird: 44/41, 29/29, 19/18, 44/49), so there is no majority to
read.

What does settle it is the ~8-10 kb of single-copy sequence the extraction
leaves outside the first and last V gene. Align the reference locus's left and
right flank against each other locus: if the left flank lands at the far end,
that locus is reversed. `dotplots/check_panel_orientation.py` does this against
an existing config and reports, without rewriting anything:

```bash
python dotplots/check_panel_orientation.py \
    -i $WS/RedWinged_Blackbird/config_IGH_demirrored.csv \
    -a $WS/RedWinged_Blackbird/patchworkplot_IGH_demirrored/pairwise_alignments
```

For the blackbird the four flanks are unanimous and uncontested -- every call
8 kb at 76-96 % identity, nothing on the other side -- giving
`+ - + -`, which is what `config_IGH_demirrored.csv` now states explicitly for
all four rows rather than leaving to the heuristic.

Run over the eleven rebuilt panels, the same audit says the blackbird was not
the only one. **These are not fixed.**

| panel | samples | mis-oriented | no anchor |
|---|---:|---:|---:|
| Chestnut_seedeater | 3 | 0 | 0 |
| Dark_throated_seedeater | 2 | 0 | 0 |
| Florida_scrub_jay | 14 | 0 | 0 |
| House_Finch | 65 | 29 | 7 |
| House_Finch (filtered) | 29 | 12 | 0 |
| Ibera_seedeater | 4 | 1 | 0 |
| Island_scrub_jay | 15 | 0 | 0 |
| Marsh_seedeater | 4 | 1 | 2 |
| Tawny_bellied_seedeater | 3 | 0 | 0 |
| Woodhouse_scrub_jay | 13 | 0 | 0 |
| RedWinged_Blackbird | 4 | 0 | 0 |

The panels that come out clean are the four whose `Strand` was hand-set
(Chestnut, Florida, Tawny, Woodhouse) plus Island_scrub_jay and
Dark_throated_seedeater, where the heuristic happens to agree with the
flanks -- all but three of the mis-orientations are on rows the heuristic
chose rather than on hand-set ones. Those three
are in House Finch (filtered), where the flanks contradict a hand-set `Strand`
(`OH_2_pri.JBHOII010000280.1`, `WA_2_alt.JBHOIR010000414.1`,
`WA_2_pri.JBHOIQ010000426.1`), so those want a look before anything is changed.

#### Redoing a dot plot

Two steps: rebuild the BEDs, then rebuild the config and render. Both flags on
the first command matter — `--beds-only` stops `--force` from also rewriting the
`{Contig}_{Locus}.tsv` that `inversion_stats.tsv` was built from.

```bash
conda activate snakemake
python alignment/self_alignment_bed.py -i $INPUT_DIR -s $INPUT_DIR/summary_features.csv \
    --locus IGH --order Songbirds --demirrored --beds-only --force -c 8
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 8 -- fig1c
```

**Figure 1C is now built for both loci**, into `patchworkplot/plots_fig1c/` and
`patchworkplot/plots_fig1c_IGL/`, from all-genes-black de-mirrored BEDs. It has
its own `fig1c_args` with `--min-len 1500`: these are cross-order comparisons and
the per-order 15000 leaves almost nothing on the plot.

IGL additionally uses `--orient-by-genes`, which fills the config's `Strand`
column from the majority V strand. That only became possible after de-mirroring:
on the raw calls every locus reads ~50:50 and there is no majority to orient by.
De-mirrored IGL is near-unanimous — House Finch 23/23 `+`, Golden Plover 43/43
`-`, Tawny Owl 21/21 `-`, Ostrich 23/23 `+`, chicken 12/19 `-` — so the loci are
consistent and only the assemblies disagree about which way round they sit.
Flipping the three negatives puts every panel the same way up.

IGH is deliberately left to PatchWorkPlot's own alignment-based inference.
De-mirrored IGH really is close to 50:50 (House Finch 50/46, Owl 21/22, chicken
21/22), so orienting on a 51% majority would be following noise.

Two traps:

- **PatchWorkPlot pins its first sample to `+` and ignores that sample's
  `Strand`.** The first entry of `fig1c_samples` therefore has to be a sample
  whose genes already sit on `+`. House Finch leads for that reason.
- **A config on disk can disagree with the PDF beside it.** The Songbirds IGH
  `config_strand_IGH.csv` lists three scrub jays; the PDF was drawn from four.
  Recover a panel's real sample list from `alignment_stats.csv`'s
  `Label1`/`Label2`, not from the config. `--species` no longer reproduces it
  either — the jay pangenome put 43 scrub jay haplotypes in the index — hence
  `--haplotype`.

---

### F. The summary tables — done, with a different rule per locus

`{INPUT_DIR}/summary_tables/` (`main_table`, `species_summary`, `v_gene_table`,
`d_gene_table`, each plus `_published`) counted `gene_list.csv` rows, so IGH was
roughly doubled. `build_summary_tables.py` grew `--genes` / `--genes-raw`, and
`scan_strand_mirroring.py` grew `--undecided drop|one|all` with per-locus
overrides, because **the two loci need opposite treatment**:

- **IGH** drops the undecided positions. They are the wreckage of the mirroring
  — lone calls whose partner went uncalled — and dropping them makes the IGH
  rows identical to `strand_mirroring_h3n7_genes.csv`, the file every manuscript
  figure reads. Verified: 20,537 rows, `.equals()` True.
- **IGL** keeps them, one row per position. IGL is 1.8% mirrored, but 3,913 of
  its 14,344 positions are undecided — almost all lone calls that do not score
  against an **IGHV** framework panel, which is the wrong panel for lambda. On
  the default `drop` they would vanish, cutting a quarter of IGL for a reason
  that has nothing to do with mirroring.

```bash
conda activate snakemake
python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
  -g $INPUT_DIR/gene_list-igl_h3_n7.csv --locus all --all-sources \
  --write-genes --undecided drop,IGL=one \
  -o $INPUT_DIR/strand_mirroring_h3n7_tables.tsv -c 12
python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
  -g $INPUT_DIR/gene_list.csv --locus all --all-sources \
  --write-genes --undecided drop,IGL=one \
  -o $INPUT_DIR/strand_mirroring_all_tables.tsv -c 12
python annotation_tables/build_summary_tables.py $INPUT_DIR \
  --genes     $INPUT_DIR/strand_mirroring_h3n7_tables_genes.csv \
              $INPUT_DIR/strand_mirroring_all_tables_genes.csv \
  --genes-raw $INPUT_DIR/gene_list-igl_h3_n7.csv \
              $INPUT_DIR/gene_list.csv
```

`main_table.csv` `NumV`, summed over all haplotypes, in two steps — the gene
list lineage, then the de-mirroring:

| locus | `gene_list.csv` (old tables) | `gene_list-igl_h3_n7.csv` | de-mirrored (now) |
|---|---|---|---|
| IGH | 37,442 | 37,301 | **19,235** |
| IGL | 14,198 | 14,108 | **13,873** |

The IGL step is the 1.8% mirroring and nothing else. `v_gene_table.csv` moves
the same way: IGH 41,799 → 20,501, IGL 14,622 → 14,285, and gains a
`StrandSource` column.

Those figures are over all 171 annotated species. The tables are since built on
one restricted dataset — 147 taxa, 362 haplotypes — on which the totals are
**IGH 18,134** and **IGL 13,076**; see `annotation_tables/README.md`. The
restriction is itself a de-mirroring consequence: the VGP group is cut to the
**121** taxa that still clear `NumV > 2`, against 123 before. (The de-mirrored column includes the blackbird rows the
fallback list supplies, so it is not simply the middle column minus mirrors.)

**The lineage switch, and the fallback it needs.** The tables now read
`gene_list-igl_h3_n7.csv` rather than `gene_list.csv`, so that they agree with
the figures. IGL `NumV_with_RSS` more than doubles (2,049 → 4,530): that file's
IGL RSS thresholds are the manuscript's, and this is the 2.3-fold difference
noted in section B, now resolved in the tables' favour.

But that file holds **404 haplotypes against `gene_list.csv`'s 411**, and one of
the seven it misses, `Songbirds/RedWinged_Blackbird/bAgePho0_pri`, is in the
analysis index and in `IGH_VGP_table_v2_demirrored.tsv` — it is a manuscript
haplotype. So `--genes` and `--genes-raw` take a list: the h3n7 pair first, the
plain `gene_list.csv` pair as a fallback consulted only for haplotype × locus
combinations the first pair does not have. A fallback never overrides a
combination the manuscript list covers, so every other haplotype is untouched
(`v_gene_table` grows by exactly the blackbird's 108 rows).

The blackbird then lands at **85 IGH and 22 IGL** genes. That is an independent
check: its own `combined_genes_{locus}_demirrored.txt`, de-mirrored from the
per-haplotype `_clean.txt` rather than from the flat list, gives the same 85 and
22, at the same positions. `v_gene_table` carries one extra IGH row (Pos 39089)
that fails filtering and so is not in `NumV`; the per-haplotype clean file had
already dropped it (136 calls against the flat list's 144).

Eight haplotype × locus rows now read `NumV = 0` rather than blank: one or two
raw IGH calls, all undecided, nothing surviving. `--genes-raw` exists only to
keep that case apart from "no gene data at all", which stays blank. With the
fallback in place no row is blank any more, but the distinction still has to be
drawn or those eight would be.

`workflow/rules/tables.smk` passes both pairs, from `config["gene_lists_raw"]`
and `config["gene_lists_demirrored"]`, so a pipeline run does not silently
rebuild the tables on raw calls. The pre-de-mirroring tables are kept at
`{INPUT_DIR}/summary_tables/pre_demirror_backup/`.

#### Which mirroring numbers to quote

`strand_mirroring_IGH.tsv` is an **IGH-only run over 127 haplotypes**: 58.2% of
positions mirrored, 49.6% of calls kept, per-haplotype median 51.2%, range
7–80%. `strand_mirroring_all.tsv` and `strand_mirroring_h3n7.tsv` are the full
runs over 355–361 haplotypes and both say **62.7%** mirrored, 49.1–49.2% kept,
median 51.6–51.7%. The full runs are the ones to quote; the IGH-only file
predates them and covers under a third of the haplotypes. Any earlier text
quoting 58.3% / 8,203 positions / 6,445 genes is from a still older build of
that same IGH-only file and is superseded.

## Showing the artefact rather than asserting it

A reviewer who is told that half the V calls are mirrors will want to see one.
`repeat_alignment/scan_strand_mirroring.py --examples` plus
`repeat_alignment/plot_demirroring_example.R` build that figure from the same
gene list and the same decision code the de-mirroring itself uses:

```bash
conda activate snakemake
python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
  -g $INPUT_DIR/gene_list-igl_h3_n7.csv --locus IGH \
  --examples Landfowl/White_Leghorn_Layer_Chicken/bGalGal1_pri
conda activate bird_ig
Rscript repeat_alignment/plot_demirroring_example.R
```

→ `figures/manuscript_december/extended_figures/bGalGal1_pri_IGH_demirroring_example.{png,svg}`:
a 5.2 kb window of chicken IGH with the raw calls over the surviving genes,
then two mirrored pairs with both calls translated. Legend draft in
`repeat_alignment/reviewer_response.md`; the method, and the two choices worth
defending, in `repeat_alignment/README.md`.

The figure's own numbers, from `strand_mirroring_h3n7.tsv` restricted to the
manuscript set: **12,997 IGH V calls → 8,203 positions, 58.3% of them holding
two calls, and 4,785 of 4,785 of those holding one call on each strand.**

---

## The open risk: Figure 1B

`plots/manuscript/Figure1AB.R` reads `all_species_stats_pruned_12052025.csv`, a fixed
input from the cross-vertebrate pipeline. It is **not regenerable from this repo** and
cannot be de-mirrored here — we only have bird gene calls.

In that file, with the script's own filters applied:

| | IGH_MinDir mean | median | IGL_MinDir mean | median |
|---|---:|---:|---:|---:|
| birds (n=131) | **0.616** | **0.588** | 0.959 | 1.000 |
| mammals (n=140) | 0.978 | 1.000 | 0.915 | 1.000 |
| reptiles (n=48) | 0.958 | 0.993 | 0.965 | 1.000 |

The near-floor values occur in **bird IGH and nowhere else** — which is exactly where
the mirroring is (IGH 62.7% of positions mirrored, IGL 1.8%). Bird IGL sits at 1.000,
same as mammals and reptiles.

That is the pattern you would see if Figure 1B's headline contrast were the artefact
rather than biology. Two things keep it from being settled:

- The bird column is **not** the quantity this repo computes. Across the 118 species
  that match, `corr(IGH_MinDir, mindir_calls) = -0.07`, mean |diff| 0.098 — though
  both measures are so compressed against the 0.5 floor that there is little variance
  left to correlate, so this is weak evidence either way.
- Whether the mammal and reptile rows came from the same caller run is unknown from
  here. If they did and are unmirrored, the contrast is confounded. If they went
  through a different caller, the comparison was never like-for-like to begin with.

**This still needs resolving at source with Daniel** — whether the mammal and
reptile rows came from the same caller run is not knowable from here.

**What was done instead.** `Figure1AB.R` now replaces the bird rows with
`species_mindir()`, the shared per-species aggregation in `plots/_dataset.R` that
the MinDir butterfly also uses, so the two figures cannot disagree. Mammals and
reptiles are left untouched: they are the comparison, they are not mirrored, and
nothing in this repo could recompute them.

116 of 131 birds match the VGP table. The other 15 are **dropped**, not left on
the old numbers — a panel mixing corrected and uncorrected birds would be worse
than one with fewer birds in it. Bird IGH MinDir median lands at **0.568** against
~1.000 for mammals and reptiles, so the contrast holds. It is narrower than the
submitted 0.588 vs 1.000, but it is the same claim, and it is now made with
numbers this repository can reproduce.

---

## Caveats to carry into any re-run

- **55 of 127 species have fewer than 30 IGH genes** after de-mirroring; 12 are under
  10. Per-haplotype gene trees and MinDir get noisy there.
- **2,974 of 20,476 retained genes (14.5%)** translate with no V framework motif in any
  frame. Those are the truncated/frameshifted pseudogene-type genes that must be kept —
  bird V genes are largely pseudogenes expressed via gene conversion — but they rest on
  k-mer homology alone, so that is where a false positive hides. `StrandSource` plus a
  motif check lets you audit them.
- The homology test is **circular where a whole locus is degenerate**: the reference
  pool is seeded from motif-bearing calls in the same locus.
- There is **no curated ground truth**. The `IMGT_Chicken` directory is the GRCg6a
  assembly, not IMGT annotations. Getting IMGT's chicken IGHV/IGLV table with
  orientations would let the method be scored gene by gene.
- `gene_list.csv` and the per-haplotype `_clean.txt` files are **different lineages**:
  `gene_list.csv` matches the unfiltered `combined_genes_IGH.txt` in 307 of 358
  haplotypes and `_clean.txt` in only 31. Counts from
  `strand_mirroring_all_genes.csv` and from `combined_genes_IGH_demirrored.txt` will
  not agree, and should not be expected to.
