# tree_analyses/

Per-haplotype V gene trees (stage 5 of the pipeline) and the analyses built on
them. The three pipeline steps -- FASTA, Clustal Omega, IQ-TREE -- are wired up
in `workflow/rules/trees.smk`; everything else here is run by hand.

| Script | What it does | In the workflow? |
|--------|--------------|------------------|
| `createFastaFromCSV.py` | V gene sequences of one haplotype × locus as FASTA, tip labels `{prefix}.{Pos}.{Contig}.{GeneType}.{Productive}.{Strand}` | yes — `tree_fasta` |
| `plot_trees_svg.py` | Renders each haplotype's tree to SVG, tips coloured by productive × RSS; drives `plot_tree.R` over a pool | no |
| `plot_tree.R` | One tree → one SVG, given a `tip_name,color` TSV | no (called by the above) |
| `distances.R` | Pairwise patristic distances within every haplotype tree → `{INPUT_DIR}/trees/all_pairwise_distances.tsv` | no |
| `tree_distance_rss.R` | IGH vs IGL distances, and RSS-bearing pairs vs all pairs | no |
| `tree_plots.R` | Exploratory violins/scatters of the distance table | no |
| `population_v_tree.py` | **Pooled** V gene tree across the individuals of one population, scoped to a dot plot config; drops calls with no Pfam Ig domain, then annotates RSS, the D-proximal V element and identical sequences shared between birds | no |
| `plot_population_v_tree.R` | The population tree figure (fan layout, coloured by individual) plus the within-individual clustering statistics | no |

## Population V gene tree

`population_v_tree.py` + `plot_population_v_tree.R` answer the reviewer question
on within-species IGH diversity: the dot plots (Fig. 2, S6.2, S6.3) show that
individuals differ, but not whether individual V elements can be traced across
individuals, nor whether the functional V element next to the D cluster is
conserved.

Scope comes from the **dot plot config** rather than from `summary_features.csv`,
so the tree holds exactly the haplotype × contig entries in the published panel
— the same individuals, and the same one contig per individual.

```bash
conda activate snakemake
python tree_analyses/population_v_tree.py \
  --dotplot-config /local/storage/kav67/within_species_updated/Songbirds/Woodhouse_scrub_jay/config.csv \
  -o /local/storage/kav67/within_species_updated/Songbirds/Woodhouse_scrub_jay/population_v_tree \
  --label Woodhouse_scrub_jay_IGH -c 32 --bootstrap 1000
```

```bash
conda activate bird_ig
Rscript tree_analyses/plot_population_v_tree.R   # or source it in RStudio
```

Figures land in `figures/population_v_tree/`; the statistics are printed and
written next to the tree as `{label}_clustering_stats.txt`.

Four things to know about the inputs:

- **V genes come from `gene_list.csv`**, not from `combined_genes_IGH.txt`, because
  that is the only table carrying the RSS heptamer/nonamer columns. Rows with
  `Passes Filtering == False` (≤250 bp or low-complexity, per
  `data_prep/filter_genes.py`) are dropped by default; `--keep-unfiltered` keeps
  them, at the cost of a messier alignment.
- **Calls with no Ig domain are dropped** (`--no-ig-filter` keeps them). This is
  not a cosmetic filter; see the section below.
- **The D-proximal V element needs the D cluster on the same contig.** `IGHD.csv`
  labels each D candidate `upstream` / `v_cluster` / `downstream` relative to the
  V cluster, so the flanking cluster also says which end of the V array faces D.
  Where the locus is split across contigs and D sits on the sister contig, the
  individual gets no D-proximal mark and the script says so. For Woodhouse's
  scrub-jay that is 4 of the 13 panel individuals.
- **Model and bootstrap are flags.** `--model` defaults to `GTR+F+G4` rather than
  ModelFinder, which would dominate runtime at this many tips; `--bootstrap N` adds
  UFBoot. Both clustalo and iqtree2 are skipped when their output exists, so a
  re-run to refresh the metadata is cheap — pass `--redo` to force.

## Over half the IGH "V genes" in `gene_list.csv` are not V genes

Found while building the tree above, and the reason the Ig-domain filter exists.

The first scrub-jay tree came out unreadable: 41% of its tips sat behind stems of
5–7 substitutions/site. That is saturation, and the cause was not the aligner.
Those 595 sequences are internally coherent (88% identity over their own 234 bp
core, so not assembly noise) but share no core homology with the real V genes —
BLAST matches them only over a short offset segment, and Clustal Omega cannot
place two non-homologous families in one alignment. They are not a known repeat
(RepeatMasker masks 0.7% of them).

They are simply not immunoglobulin. Against the Pfam `V-set` / `Ig_3` / `ig`
models, searched over all three forward frames:

| | scrub-jay clan A | scrub-jay clan B |
|---|---|---|
| Pfam Ig domain | 100/100 | 3/100 |
| bitscore range | 28.6 – 57.5 | 0 – 8.1 |
| share of the RSS | 28 of 29 | 1 of 29 |

The split is clean, and it reproduces an independent tree-topology split on 1447
of 1450 calls. `Productive` does not catch it: that column is an ORF check, and
95 of those 100 non-Ig sequences have an ORF ≥ 80 aa.

Across the whole of `{INPUT_DIR}/gene_list.csv` (`Passes Filtering == True`):

| locus | V calls | carry an Ig domain |
|-------|--------:|-------------------:|
| IGH | 38,014 | **45.9%** |
| IGL | 14,436 | 79.1% |

For IGH the score distribution is bimodal — 52.6% score **zero** in all three
frames and the rest pile up at 40–60 bits, with 1.6% in between — so the number
is not an artefact of where the cutoff sits (47.4% at 10 bits, 42.9% at 30).
Nor of HMMER's heuristics: `--max` rescued 0 of 3,000 failing calls.

**This reaches beyond this figure.** Per haplotype the real fraction has median
0.48 and ranges 0.11–1.00, so IGH NumV is roughly halved (median 77 → 36) and
not by a constant factor. Rank order mostly survives (Spearman 0.94 between raw
and verified counts), but the error is systematic rather than random: larger
loci are *more* contaminated (r = −0.27 between raw NumV and real fraction),
which is the direction that would inflate a NumV-versus-inversions slope. The
headline phylolm fit has not been re-estimated on verified counts.

Reproduce with `tree_analyses/population_v_tree.py --fasta-only`, which prints
the drop count and writes `IgBits` into the metadata TSV.
