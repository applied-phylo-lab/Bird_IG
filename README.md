# Bird Immunoglobulin Locus Analysis

Comparative genomics of the **IGH** and **IGL** loci across VGP bird assemblies:
how inversions and palindromes shape V gene copy number, where RSS sit and which
way they point, and how all of it maps onto the bird phylogeny.

Preprint: https://www.biorxiv.org/content/10.64898/2026.09.05.749481v1

All data lives under `INPUT_DIR`, organised as `{Order}/{Species}/{Haplotype}/`
— see [docs/data_layout.md](docs/data_layout.md) for the full tree.

---

## Quick start

```bash
conda activate snakemake
snakemake -s workflow/Snakefile --configfile config/config.yaml -n      # dry run
snakemake -s workflow/Snakefile --configfile config/config.yaml --profile workflow/profiles/local
```

Individual stages, if you don't want the whole thing:

```bash
snakemake ... -- align      # self-alignments + BED
snakemake ... -- inversions # inversion stats, hairpins
snakemake ... -- paralogs
snakemake ... -- trees
snakemake ... -- dotplots   # expensive; not in the default run
snakemake ... -- tables     # publication tables; not in the default run
snakemake ... -- fig1c      # just the Figure 1C dot plot
```

**Note the `--`.** `--configfile` takes a value, so a bare target after it gets
swallowed as an argument.


---

## The pipeline

![rulegraph](docs/workflow_rulegraph.svg)

Everything is driven by `summary_features.csv`, one row per haplotype × locus ×
contig. It is a pipeline **input**, not a rule output — read at parse time to
build the wildcard lists, so it has to exist before Snakemake starts.

**Stage 1 — index and gene tables** (`data_prep/`, run by hand)
`create_summary_tables_clean.R` builds the index from the contig list,
applying `config/excluded_haplotypes.csv`. `filter_genes.py` cleans the raw gene
calls per haplotype. `build_vgp_tables.R` maps haplotypes to scientific names and
prunes the VGP tree to what's present.

**Stage 2 — self-alignment** (`self_align_bed`, `self_align_text`)
Each locus FASTA is aligned against itself with LASTZ. Inverted alignments
(`strand2 = -`) are the raw signal for everything downstream. Gene positions are
written alongside as BED, once plain and once coloured by strand.

**Stage 3 — inversions** (`summarize_inversions`, `hairpin`)
Parses the alignments into `inversion_stats.tsv` (per haplotype × contig) and
`inversion_details.tsv` (per inversion), at a minimum length of 250 bp. `hairpin`
re-runs LASTZ with sequence in the output to compare identity at the centre of
each diagonal inversion — the putative hairpin tip — against a random control
window, giving `palindromes.tsv`.

A haplotype's locus is sometimes split across contigs, so **one haplotype can
have several rows**. Aggregate accordingly.

> **Caution on NumV.** Only 45.9% of the IGH V calls in `gene_list.csv` (79.1%
> for IGL) contain a Pfam immunoglobulin domain in any reading frame; the rest
> are a coherent non-Ig sequence family that `Productive` — an ORF check — does
> not exclude. Per haplotype the real fraction ranges 0.11–1.00, and larger loci
> are more contaminated, so the error is systematic. See
> [tree_analyses/README.md](tree_analyses/README.md) for the evidence and
> `population_v_tree.py`'s `--min-ig-bits` for the filter. The phylolm fits
> below still use the unverified counts.

> **Caution on strand.** The IGH V caller writes nearly every gene twice, once per
> strand. `NumV` is the mirrored call count, so IGH gene counts are roughly doubled
> and MinDir is pinned near 0.5 by construction. See
> [docs/demirrored_reproduction.md](docs/demirrored_reproduction.md) for what to
> re-run, what not to, and why `NumV` must never be overwritten in place.

`d_genes` is kept but off by default: the upstream `IGHD.csv` files became a
threshold-swept candidate list, so the counts aren't meaningful until a calling
threshold is agreed. The old output is in `{INPUT_DIR}/old_unused/`.

**Stage 4 — paralogs** (`paralogs/`)
Groups genes lying on opposite ends of the same inversion — evidence for
inversion-mediated duplication.

**Stage 5 — gene trees** (`tree_fasta` → `tree_align` → `tree_iqtree`)
A V gene phylogeny per haplotype: extract sequences, align with Clustal Omega,
build tree with IQ-TREE.

**Stages 6–7 — dot plots and tables** (not in the default run)
PatchWorkPlot dot plots per order, and the publication-facing tables under
`summary_tables/`.

Regenerate the graph after changing rules — the targets must be listed, since
`--rulegraph` only graphs what it's asked for, and `--forceall` is what makes it
graph the whole pipeline rather than only the rules whose outputs are missing:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml --rulegraph --forceall \
  -- all tables fig1c d_genes | dot -Tsvg > docs/workflow_rulegraph.svg
```

**`dotplots` is deliberately not a target here.** The `dotplots` rule asks for
`{order}/patchworkplot/{locus}/patchworkplot.pdf` per order, and no rule in
`rules/dotplots.smk` produces that pattern any more — the per-order `dotplot` and
`dotplot_config` rules were removed, leaving only the `fig1c_*` pair. Including it
aborts DAG construction with `MissingInputException`, so the per-order dot plots
have to be run by hand until that rule is either rewritten or dropped.

---

## Figures

The six manuscript scripts are in `plots/manuscript/` — see the README there for
what each one saves and the switches it reads. Everything else in `plots/` is
exploratory and meant to be sourced in RStudio.

Figures exist in two versions. **Both prune the same source tree** —
`/local/storage/kav67/roadies_v1.1.4.nwk` (ROADIES v1.1.4, 568 tips, accession
labels resolved to scientific names via `VGP_phase1_copy062025.tsv`). v2 is not a
newer tree: it is the same tree pruned again, later, against a `summary_features.csv`
that by then held more haplotypes, so 15 more tips survived the prune. Topology and
branch lengths are identical on all 122 tips the two share.

| | tree | table | species in phylolm |
|---|---|---|---|
| **v1** (submitted) | `vgp_birds.nwk` — 122 tips | `IGH_VGP_table.tsv` — 128 rows | 116 |
| **v2** (revision) | `vgp_birds_v2.nwk` — 137 tips | `IGH_VGP_table_v2.tsv` — 127 rows | 123 |

**v2 is what the revision uses** — `DATASET <- "v2"` is set in `plots/_dataset.R`.
The rendered v1 and v2 sets are archived in `archive/figures_v1_v2/`; `figures/`
itself now carries only the December and September manuscript sets. v1 is kept for
reference and still reproduces; switch back by editing that one line. A run still
writes to `figures/{DATASET}/`, so re-rendering v2 recreates a top-level
`figures/v2/` rather than writing into the archive.

v1: reference copies and the full explanation are in
`{INPUT_DIR}/frozen_v1_manuscript/`.
v2 is a strict superset and is what `data_prep/build_vgp_tables.R` produces. The effect on the headline fit is small
(β 0.511 → 0.515, R² 0.641 → 0.645).

Why 116 and not 122: a species needs both a tree tip and a table row carrying
inversion data. Six v1 tips had no inversion data (*Ammospiza nelsoni, Apus apus,
Colius striatus, Coturnix chinensis, Melospiza georgiana, Zonotrichia albicollis*),
so 122 − 6 = 116. Separately, 11 species *had* data but no v1 tip, because the v1
tree was pruned 2026-02-26, two months before the v1 table was built — v2 recovers
7 of them. The 4 jays (*Aphelocoma coerulescens/insularis/woodhouseii,
Cyanocorax yucatanicus*) have data but no tip in either tree.

Not every script follows the switch. These hardcode the v1 tree and table, so
they stay on v1 until edited — the first three run `phylolm`:
`plots/phylolm_tree.R`, `plots/contig_length_vs_inversions.R`,
`plots/supp_inversions_vgenes.R`, `plots/d_inversion_analysis.R`,
`plots/overview_features_plots.R`, `plots/inversion_stats_overview.R`,
`paralogs/paralog_fraction_plot.R` (which also still reads the retired
`Bird_data/` directory).

---

## Repository layout

```
workflow/  config/     Snakemake pipeline (stages 2-7) + local/slurm profiles
data_prep/             Index tables, VGP tree/tables, gene filtering
alignment/  inversions/  paralogs/  dotplots/   Pipeline scripts, by stage
annotation_tables/     Publication-facing tables
plots/                 Exploratory R figures
plots/manuscript/      The six manuscript figure scripts
tree_analyses/         Gene trees: distances, and the pooled population V tree
within_species_inversions/          Within-species comparison
manhattan_plot_inversion_coverage/  Window summaries for the manhattan figure
chromatin_boundaries/  CTCF / DIVAC motif scan of the loci and their flanks (reviewer check)
read_support/          HiFi read support for inversion calls (IGV-like figure)
repeat_alignment/      Inverted repeats: zoomed dot plot, readable bases, V gene identities
sex_check/             Self-contained ZW read-depth check
daniel_bird_scripts/   Collaborator scripts (read-only)
figures/manuscript_december/        The revision's figures (+ extended_figures/)
figures/manuscript_Sept/            The submitted figures, kept for comparison
archive/               Superseded and shelved work, each folder with a README
archive/figures_v1_v2/ The rendered v1 / v2 figure sets
```

---


## Dependencies

**Conda envs:** `snakemake` (Python scripts + `lastz`, `clustalo`, `iqtree2`),
`bird_ig` (R).

**Python:** pandas, numpy, biopython
**R:** tidyverse, data.table, ape, ggtree, ggtreeExtra, patchwork, phylolm, phytools, ggrepel, viridis
**External:** lastz, clustalo, iqtree2
