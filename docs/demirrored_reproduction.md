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
- **`read_support/`**, **`sex_check/`**, **`within_species_inversions/`**.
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
→ `figures/v2/mindir_tree_demirrored_weighted.svg`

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
| `annotation_tables/build_summary_tables.py` | not done | `load_gene_counts()` counts `gene_list.csv` rows into `NumV` / `NumV_productive` / `NumV_with_RSS` |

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

### E. Cosmetic / regenerate when convenient

- `data_prep/build_iroki_annotation.R` — its 6th bar is "% of V genes on the +
  strand", read straight off `combined_genes_IGH_clean.txt:116`. This feeds
  `figure_1c.R`'s strand panel, so it needs the de-mirrored file.
- `alignment/self_alignment_bed.py` strand-coloured BED → the PatchWorkPlot dot plots
  (`dotplots/make_config_strand.py`). The dot plots are expensive and the colouring is
  decorative; regenerate only the five Figure-1C species if you want them consistent.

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
