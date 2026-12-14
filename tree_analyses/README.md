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
| `plot_population_v_tree.R` | The four-panel composite figure and the within-individual clustering statistics | no |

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
  --label Woodhouse_scrub_jay_IGH -c 32 --bootstrap 1000 \
  -g /local/storage/kav67/clean_birds/strand_mirroring_h3n7_genes.csv
```

```bash
conda activate bird_ig
Rscript tree_analyses/plot_population_v_tree.R   # or source it in RStudio
```

The run writes exactly one figure, the four-panel composite, straight into the
manuscript's extended figures as
`figures/manuscript_december/extended_figures/within_species_v_genes_{DATASET}.{svg,png}`.
The statistics are printed and written next to the tree in the data directory as
`{label}_clustering_stats.txt`.

Panels A–C are the species named by `DATASET`; panel D puts that species next to
the other two and is identical whichever species is built. **Only Woodhouse's
belongs in the manuscript folder** — building Florida or Island leaves a
composite there under its own name, which should be deleted once it has been
looked at. There is no longer a staging folder: `figures/population_v_tree/` was
removed along with the three side figures the script used to emit (the fan on
its own, the D-proximal sub-tree, the per-individual clustering bars). Those
were working figures, and their code is archived in commented blocks in the
script — uncomment them and point `FIG_DIR` somewhere that is not the
manuscript folder.

Panel A is a cladogram. `--phylogram` rebuilds it with the real branch lengths,
writing to `within_species_v_genes_{DATASET}_phylogram.*` so the two sit side by
side — also in the manuscript folder, so delete it after comparing. It is there to be
looked at, not to be used: root-to-tip length spans 2.3x (median 0.436, max
0.989) and one branch alone is half the radius, so 70% of the 850 tips fall in
the inner half of the disc while `geom_fruit` still places the rings outside the
longest path. The tips detach from their own ring and the topology collapses
into the middle. Divergence is reported in the statistics instead, and the
D-proximal panel keeps its branch lengths. The composite carries no
overall title — it goes in the figure caption:

| panel | shows |
|-------|-------|
| A | the pooled tree, tips coloured by bird; inner ring = productive with an RSS / productive without / pseudogene, outer ring = sequence identical in another bird |
| B | the V element at the D/J-proximal end aligned base by base across birds, everything matching the consensus flattened to a pale background |
| C | V element counts by the same three classes, and locus span, for every bird in the panel |
| D | "Comparison between scrub-jays": all three on the same three measures — V elements identical in another bird, most widely shared sequence, distinct sequences |

**No panel carries a subtitle.** The numbers that used to sit under the headings
— the gene count, the nearest-relative statistic and its null, B's median
pairwise identity, and the note that C's labels are the span from the first to
the last V gene — all belong in the figure caption, and are printed to the
console and written to `{label}_clustering_stats.txt`. Dropping A's two-line
subtitle, and pulling its title down into the fan's own top padding with a
negative bottom margin, is also what lifts the disc: see the layout note below.

A, B and C name the species in their headings; their rows are one bird each but
carry no sample ids, since the numbers mean nothing to a reader and cost the
figure a lot of width. **B and C share a row order** — identity to the
consensus, most similar at the top, not the D-proximal gene tree and not the
alphabetical one — so a row is the same bird in both, and the block of clean
rows at the top of B is how many birds carry essentially the same gene.
Identity is measured over the columns a row actually covers, and ties go to the
bird covering more of the alignment, so a short row cannot float to the top on
its gaps alone. B rules
a thin line between birds so they can still be counted; it has to be a drawn
line rather than a gap between tiles, because several birds are all gap at one
end of the alignment and a gap-separated row would vanish there. RSS no longer gets its own ring of diamonds in A — the
gene-class ring carries it.

**Colour.** Each question in the figure gets its own hue, so nothing has to be
told apart by shade alone across panels. The three gene classes (A's inner ring
and C's bars) are a ramp, not three qualitative colours, because the classes are
ordered: can recombine, cannot, not a gene. It is anchored on B's C base —
`productive (RSS)` is `#172869` itself and `productive (no RSS)` is that same
colour at 45% alpha, the same ink thinned rather than a lightened or greyed
substitute, so it cannot drift to a hue of its own. Alpha and not a pre-mixed
tint, because the ring in A sits on a pale grey background band while the bars
in C sit on white; over white it resolves to `#969EBB`. `pseudogene` leaves the
hue altogether for `#D9D9D9`. That grey has a floor: A's outer ring draws
`individual-specific` in `#f0f0f0`, so a much lighter pseudogene would merge
the two rings into one pale band. The outer ring stays blue for "this sequence
is in another bird" (`#2166ac`); it is the one place where two blues sit side
by side, and what separates them is saturation — the inner ring is thinned ink,
the outer a saturated mid blue. B's bases are LaCroixColoR's **Pamplemousse**
— A the beige `#F8CD9C`, C the dark blue `#172869`, G the light blue `#088BBE`,
T the red `#EA7580` — over a background pale enough that a single base call is
the only thing with weight on it. The six hexes are written out in the script
rather than taken from the package, which is a GitHub-only dependency nothing
else here needs. Beige on that background is the faintest of the four; darken
`same as consensus` if it has to carry in print. D is built on `#1BB6AF`, the
one Pamplemousse colour B does not use, in three shades ordered by how much
sharing a species shows, so the panel reads as a gradient; teal is far enough
from the blue of the gene-class ramp to keep D from looking like another panel
about the species named in A–C.

**B has no position axis.** The column index is an artefact of the alignment
rather than a coordinate in any gene, so it was cut. The counts it used to carry
are printed as a `[B]` line when the script runs — 13 birds, 315 columns, 119
variable for Woodhouse's — and belong in the caption.

**The bar panels are `theme_classic`.** C and D draw axis lines and no grid at
all. Both are horizontal bars whose value is also printed at the end of the bar
(kb in C, a percentage in D), so a vertical rule behind them was redundant ink.
`theme_classic` boxes facet strips, so D blanks `strip.background` to keep the
plain bold strip labels it had under `theme_minimal`. The `_nn_clustering` side
output was already classic.

**A and C share one key.** Their three gene classes are the same classes in the
same colours, so only A draws the legend, on two rows under the disc with a
visible gap between "V gene" and "Sequence" — they answer different questions
and used to run together as one block. Panel A drops the per-bird colour key —
the tips stay coloured by bird, but the 13-15 entry legend was most of that
panel's white space — and the composite's layout is nested rather than one grid,
so that panel D's species names do not reserve a left gutter next to the round
fan. D's sample sizes sit under each species name on the axis rather than in a
subtitle line that had to be matched back to a bar.

**Why panel A is assembled by hand.** The fan implies a fixed aspect ratio, which
puts `respect = TRUE` on the plot's gtable: the panel is sized by whichever
dimension is shorter (here the height) and the leftover width has to go
somewhere. A ggplot gtable keeps a null-width slot for the y axis on the *left*
of the panel and a hard zero on the right, so all of it drained left and pushed
the disc about 260 px right of centre. `plot.margin` does not touch this —
patchwork ignores it for this plot, and zero and -65 pt render pixel for pixel
the same — nor does the column width, nor `hexpand` (`geom_fruit` fixes the x
scale itself). Mirroring the left slot on the right splits the leftover evenly,
which both centres the disc and makes it 13% larger, at no cost in width.

The same `respect = TRUE` is why the disc sits where it does vertically. The
only null *height* slot is **below** the panel, so the leftover drains there and
the panel is already as high as the layout can put it; the white band over the
tree is the fan panel's own padding, about 67 pt of it, and reducing the scale
expansion does not touch it (`geom_fruit` fixes that scale too). Nothing is
drawn in that band, so the title is pulled 30 pt down into it with a negative
bottom margin on `plot.title`. That plus the dropped subtitle raises the top of
the tree by ~190 px at 300 dpi and widens the disc by ~80 px. Going further
starts to put the title on the outer ring.

That is why `build_composite()` exists instead of one object handed to `ggsave`:
`ggplotGrob()` measures strings with the *current* device's font metrics, so the
grob has to be built with the output device already open or the legend keys
overlap their labels. Each format opens its device, calls the builder and draws.

Set `COMPOSITE <- FALSE` near the top to skip it and build only the three
standalone figures.

### Running it for more than one species

`DATASETS` near the top of the R script holds one entry per population panel —
currently Woodhouse's scrub-jay (13 birds), the Florida scrub-jay (14) and the
Island scrub-jay (15). Add a species there rather than copying the script.
`DATASET` picks which one gets panels A–C when the script is sourced in RStudio;
from the shell it can be given as an argument instead, so all three figures come
from the same file. `COMPARE` lists the species drawn in panel D — that
panel only needs each species' `{label}_metadata.tsv`, so a species can be
compared without its tree being rebuilt:

```bash
conda activate snakemake
for SP in Florida_scrub_jay Island_scrub_jay; do
  python tree_analyses/population_v_tree.py \
    --dotplot-config /local/storage/kav67/within_species_updated/Songbirds/$SP/config.csv \
    -o /local/storage/kav67/within_species_updated/Songbirds/$SP/population_v_tree \
    --label ${SP}_IGH -c 32 --bootstrap 1000 \
    -g /local/storage/kav67/clean_birds/strand_mirroring_h3n7_genes.csv
done

conda activate bird_ig
Rscript tree_analyses/plot_population_v_tree.R Woodhouse_scrub_jay
Rscript tree_analyses/plot_population_v_tree.R Florida_scrub_jay
Rscript tree_analyses/plot_population_v_tree.R Island_scrub_jay
```

`-g` points at the **de-mirrored** gene list, the same one `plots/_dataset.R`
selects with `DEMIRRORED <- TRUE`. The V gene caller writes nearly every IGH
gene twice, once per strand; see the cross-check at the end of this file for
what that does and does not change here.

The three sit at very different points. Woodhouse's scrub-jay carries 850 V
elements of which 89% are a sequence no other bird has, and no sequence is found
in more than 4 of the 13 birds; the Island scrub-jay carries 744 of which only
23% are individual-specific, and 7% of its elements are a sequence every one of
the 15 birds carries. The Florida scrub-jay sits between them. Locus span (panel
C) follows: 26–107 kb in Woodhouse's, 31–43 kb on the island.

**There are no J segment annotations in this dataset** — `gene_list.csv` is V
only and D lives in per-haplotype `IGHD.csv` — so "the J-proximal V element"
is reached through the D cluster, which is the same element: IGH runs V-D-J, so
the V nearest D is the V nearest J.

### Finding the D end when the D cluster does not

A flanking D cluster sits 4.7-5.6 kb from the V array in a clean locus. Two
things break that, and both are handled:

- **The cluster is there but on the wrong side.** Woodhouse's 366494 had its D
  called 47 kb from the nearest V, with the cluster 37 kb outside the refined
  locus window altogether. `--max-vd-gap` (default 20000) refuses an anchor that
  far out rather than ranking the array from the wrong end.
- **No D cluster on the panel contig at all**, because the locus is split and D
  sits on the sister contig. Four of the 13 Woodhouse's birds are like this.

Both then fall back to **flank synteny** against the birds whose D cluster is
trusted, reading the pairwise LASTZ alignments PatchWorkPlot already wrote
(`--patchwork-dir`, default the `patchworkplot/` beside the dot plot config;
`--no-synteny` turns it off). The V array itself gives no dot plot diagonal —
every V hits every other V — so the vote counts only alignments that *start in a
trusted bird's D-side flank* and asks which end of the query they land in. The
unique sequence flanking the array is what carries the signal.

It reproduces the known answer for 8 of the 9 Woodhouse's birds that have a
flanking D cluster, and the one disagreement is 366494 — the bird whose D call
is wrong. `--d-end 366494=high` would force it by hand; it is not needed, since
`--max-vd-gap` already drops that anchor and synteny supplies the right end.

`DEndSource` in the metadata says where each bird's D end came from: `D cluster`,
`synteny` or `manual`. `VDGapBp` is filled only for `D cluster`, since the other
two give an end, not a coordinate. After this, 13 of 13 Woodhouse's birds and
14 of 14 Florida birds have a D-proximal element; Island already had 15 of 15.

Four things to know about the inputs:

- **V genes come from `gene_list.csv`**, not from `combined_genes_IGH.txt`, because
  that is the only table carrying the RSS heptamer/nonamer columns. Rows with
  `Passes Filtering == False` (≤250 bp or low-complexity, per
  `data_prep/filter_genes.py`) are dropped by default; `--keep-unfiltered` keeps
  them, at the cost of a messier alignment.
- **Calls with no Ig domain are dropped** (`--no-ig-filter` keeps them). This is
  not a cosmetic filter; see the section below.
- **The D-proximal V element is found from the D cluster where there is one.**
  `IGHD.csv` labels each D candidate `upstream` / `v_cluster` / `downstream`
  relative to the V cluster, so the flanking cluster also says which end of the V
  array faces D. Where there is no trusted flanking cluster, the end comes from
  flank synteny instead — see the section below.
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

### Cross-check against the de-mirrored calls

`repeat_alignment/scan_strand_mirroring.py` removes the duplicate calls the IGH
caller writes on the opposite strand, by k-mer homology rather than by protein
domain. It is an independent criterion, and on the 1,450 IGH V calls of the 13
Woodhouse's scrub-jays the two land on nearly the same set:

| | kept by de-mirroring | dropped as a mirror |
|---|---:|---:|
| **has a Pfam Ig domain** | 850 | 2 |
| **no Ig domain** | 6 | 592 |

**99.4% agreement.** So the Ig-domain filter was already removing the mirrors,
and switching this analysis to the de-mirrored list costs it 2 genes out of 852
— both in the "has a domain, dropped as a mirror" cell. Florida and Island come
out byte-identical.

That does *not* mean the non-Ig calls are simply V genes stored backwards. Of
the 592, only 96 (16%) recover a Pfam domain when reverse-complemented and
re-scanned over three frames. The mirror call is offset 105-200 bp from its
partner, so its window is not the same gene, which is enough to explain the
failure either way — the test is not decisive, and the sequence family
described above still has no positive identification.
