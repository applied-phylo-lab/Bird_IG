# read_support

Do the HiFi reads that built an assembly span the inversions we call in its IG
loci? These two scripts lay the reads out over a locus, IGV style, against the
inversions taken from that locus's LASTZ self-alignment, and count how many
reads cover each inversion end to end.

The point is the IGH/IGL contrast: in IGH almost every inversion sits inside
single reads, so the inverted structure is read-supported rather than an
assembly artefact; IGL has no inverted self-alignments at all.

| Script | What it does |
| --- | --- |
| `extract_read_support.py` | Builds the per-locus tracks (reads, coverage, inversions, dot-plot segments, V genes, summary) from a read-to-assembly BAM plus the existing self-alignment and gene BED |
| `plot_read_support.R` | Draws the single-locus IGV-like figures, the self-alignment dot plot over the reads, and a read-support-vs-inversion-length scatter |
| `plot_closeread_combined.py` | Draws CloseRead's QC panels and the read-support panels as one figure, one column per haplotype × locus |

## Inputs

Per haplotype under `INPUT_DIR/{Order}/{Species}/{Haplotype}/`, all already
produced by the pipeline:

- `refined_ig_loci/summary.csv` — locus bounds on the contig (`StartPos`/`EndPos`)
- `{Contig}_{Locus}.tsv` — LASTZ self-alignment, from `alignment/self_alignment_bed.py`
- `{Contig}_{Locus}_strand_demirrored.bed` — V gene positions, same script,
  run with `--demirrored`. Falls back to `{Contig}_{Locus}_strand.bed` where
  the de-mirrored BED does not exist, but for IGH that fallback is wrong: the
  caller writes nearly every gene twice, once per strand, so the track draws
  each gene as an overlapping pair and the count is inflated — 157 entries
  against 93 real genes for `bAgePho2_pri`

plus a coordinate-sorted, indexed BAM of the assembly's own reads aligned back
to it. For the red-winged blackbird that is CloseRead's output:

```
/local/storage/kav67/RedwingedBlackbird_new/closeread/aligned_bam/bAgePho2/bAgePho2_merged_sorted_primary.bam
```

The BAM is against the **merged** primary+alternate assembly, so a locus present
on both haplotypes (IGL) splits its reads between them, while IGH, annotated on
the primary only, collects reads from both.

## Coordinates

The self-alignment and the gene BED are locus-relative; the BAM is in contig
coordinates. `StartPos` ties them together, so `contig_pos = StartPos + rel_pos`,
and every output table carries both. The figure plots kb from the locus start.

## What counts as an inversion

Same rule as `inversions/summarize_inversions.py`: a self-alignment hit with
`strand1 != strand2`, both arms at least `--minlen` (250 bp, as in
`inversion_stats.tsv`), A-B/B-A pairs collapsed to one row.

- `kind = diagonal` — `start1 == start2` and `end1 == end2`: one segment that is
  its own reverse complement. This is what the manuscript counts as an inversion
  and what the figure's inversion track shows.
- `kind = pair` — two arms elsewhere in the locus, opposite orientation. Shown
  only when `SHOW_PAIRS` is on in the R script.

## The combined figure

`closeread_combined_{sample}.svg`, from `plot_closeread_combined.py`, is the
main output: one column per haplotype × locus (IGH primary, IGL primary, IGL
alternate), nine rows on a shared x axis.

| row | source |
| --- | --- |
| Coverage | CloseRead `readcoverage.all` — depth in the MAPQ 60 / 1-59 / 0 bands |
| strip + % mismatch | CloseRead `basecoverage.PerCorrect` — per-kb poorly-supported fraction over the per-position mismatch fill |
| MapQ, Mismatch rate, Indels (>2), Soft clipped | the position-wise panels of CloseRead `summary.allreads`, one point per read |
| reads | the read tiling, packed as IGV does |
| inversions | coloured by how each one is supported |
| V genes | ticks, all black, plus strand up and minus strand down |

The CloseRead rows read CloseRead's own output files and are drawn with its
colours, fill steps and alphas copied from
`closeread/scripts/CloseRead_plot.py`. Constants taken from there are marked
`CR` in the script; do not tidy them. **That script is matplotlib rather than R
like the rest of the repo's figures** — redrawing another tool's panels in a
different plotting library would drift away from them, which is the one thing
this figure must not do.

Checked against CloseRead's own `coverage()` and `calculate_bin_counts()` for
all three columns: the MAPQ 60, 1-59 and 0 arrays are identical element for
element, and the heatmap bins match to floating point.

Two CloseRead panels are not here — its MAPQ histogram and its locus-length bar.
Neither is a function of genomic position, so neither can share the x axis.
`hard_clipping` is left out too: the pipeline aligns a primary-only BAM, so it
is zero everywhere.

**Re-run after the CloseRead mismatch-rate fix (1 Dec 2026).** Before that fix
CloseRead wrote per-read `mismatch_rate` as 0 for every read, so that panel was
flat and `{LOCUS}.read.mismatch.txt` was empty. The old stats are kept in
`errorStats/bAgePho2/prefix_bug_backup/`. What changed:

- per-read `mismatch_rate` is now real — in IGH 81 of 155 reads are above zero
  and 21 are above 1% (median 0.00004, max 0.055); in IGL none reaches 1% on
  either haplotype (max 0.0008)
- `IGH.read.mismatch.txt` now names two read-view high-mismatch regions,
  `ptg000161l:9753-21286` and `75637-97154`, which the figure draws as the
  rosybrown spans behind panel A. IGL has none
- read counts, `mismatches`, `longindels` and soft clipping are unchanged, and
  so is the per-base mismatch: over CloseRead's own window the values match the
  tracks built before the fix to three decimals (IGH 0.536%, IGL 0.071% and
  0.082%), so the coverage, strip and `% mismatch` rows are as they were

### Two things to know when reading it

**The x range is CloseRead's locus, not the refined one.** CloseRead's pileup
covers 11787–77907 on `ptg000161l` (66.1 kb); the refined locus used everywhere
else in this folder is 1787–87907 (86.1 kb). 106 of the 113 IGH inversions sit
entirely inside CloseRead's range; 5 start up to 112 bp before it and 2 end past
it, so those 7 are drawn clipped.

**The strip is laid out as CloseRead lays it out.** CloseRead draws it with
`sns.heatmap`, which spreads the bins as equal cells across the axis with no
reference to genomic position. That is reproduced rather than corrected, so the
strip matches cell for cell. Every bin is present in this dataset, so the two
differ only in the partial bins at each end — under one bin width.

## The dot plot

`dotplot_{haplotype}_{locus}.svg` puts the self-alignment dot plot above the
inversion track and the reads, on one x axis, so a streak sits directly over the
reads that do or do not cross it. Forward hits run along the main diagonal,
inverted hits against it.

The two sorts of inverted hit are drawn apart, because they look alike on a dot
plot but mean different things:

- **inverted repeat pairs** (pale slate) are the lattice filling the square —
  hundreds of them, arms a median 21 kb apart, so most are wider than a read
- **inversions** (`kind = diagonal`) cross the main diagonal; ones spanned by a
  single read are green, ones held by a read chain are blue and labelled with
  their length, and any unsupported one would be red

`DOT_MINLEN` in the R script is separate from `--minlen`: at the 250 bp used for
counting, every V gene matches every other and the dot plot is a solid lattice,
so it defaults to 1 kb, as the retired `archive/dotplots_R/dotplot_1000.R` did.
Counts in the dot plot subtitle are therefore smaller than the counts in the
inversion track above it.

## Two levels of support

An inversion longer than a read is not thereby unsupported, so support is
recorded at two levels and the figures keep them apart:

- **`read`** — one read's alignment covers the feature end to end. Partial
  overlap never counts, and for a pair it means one read holding both arms and
  the spacer.
- **`chain`** — no single read reaches across it, but every position inside is
  crossed by reads carrying at least `--anchor` bp (default 5 kb) of aligned
  sequence on both sides, so an overlapping chain of reads pins the span down.
  `chain_depth` is the weakest link: the smallest such depth anywhere in the
  feature.
- **`none`** — neither. A real gap in the evidence; drawn in red.

Reads below `--min-mapq` count for nothing, since an ambiguously placed read is
no evidence for the structure under it. This matters most for the chain: a
tiling chain is only as good as the uniqueness of its reads' placements.

## Running

Two steps: the Python extraction once per haplotype x locus, then the R script
once for all of them. Both must be run from the repo root.

### 1. Tracks (conda env `snakemake`)

```bash
conda activate snakemake
```

```bash
CR=/local/storage/kav67/RedwingedBlackbird_new/closeread
BAM=$CR/aligned_bam/bAgePho2/bAgePho2_merged_sorted_primary.bam
REF=$CR/assemblies/bAgePho2.merged.fasta
for spec in "bAgePho2_pri IGH" "bAgePho2_pri IGL" "bAgePho2_alt IGL"; do
  set -- $spec
  python read_support/extract_read_support.py \
      -i /local/storage/kav67/clean_birds \
      --order Songbirds --species RedWinged_Blackbird \
      --haplotype "$1" --locus "$2" --bam "$BAM" --ref "$REF" --max-reads 120
done
```

Tracks are written next to the haplotype's other results, under
`INPUT_DIR/{Order}/{Species}/{Haplotype}/read_support/`:

```
bAgePho2_pri_IGH_reads.tsv       bAgePho2_pri_IGH_inversions.tsv
bAgePho2_pri_IGH_coverage.tsv    bAgePho2_pri_IGH_alignment.tsv
bAgePho2_pri_IGH_genes.tsv       bAgePho2_pri_IGH_summary.tsv
```

`--ref` is the assembly FASTA the BAM was aligned to; without it the per-base
mismatch track is skipped and the combined figure will not build.

`--max-reads 120` thins the reads *track* so a deep locus still fits on a page;
coverage, chain depth and all support counts use every read. Drop it to keep all
of them. `--anchor` (default 5000) sets how much aligned sequence a read must
carry either side of a position to count towards the chain.

### 2. Figures (conda env `bird_ig`)

```bash
conda activate bird_ig
```

```bash
Rscript read_support/plot_read_support.R
```

Edit `SAMPLES`, `SHOW_PAIRS`, `READ_COLOUR` and `DOT_MINLEN` at the top of the R
script first if you want anything other than the three bAgePho2 combinations.
`MIN_MAPQ` and `MINLEN` there are labels only — they must match what step 1 was
run with, they do not change the numbers.

The R script's figures are exploratory and are **not kept in the repo**. It
writes them to `figures/read_support/`, which it creates on demand, so that
directory is expected to be absent until you run it:

```
read_support_bAgePho2_pri_IGH.svg        single-locus view, keeps the plain
                                         depth track and the chain line
read_support_bAgePho2_pri_IGL.svg
read_support_bAgePho2_alt_IGL.svg
read_support_bAgePho2_pri_IGH_IGL.svg    IGH and IGL side by side
dotplot_bAgePho2_pri_IGH.svg             dot plot over inversions and reads
dotplot_bAgePho2_pri_IGL.svg
dotplot_bAgePho2_alt_IGL.svg
read_support_vs_inversion_length.svg     spanning and chain depth vs length
```

PNGs are written alongside at 150 dpi for quick viewing. To put them with the
data instead, change `FIG_DIR` near the top of the R script.

The one figure that is kept is the combined close-read panel from step 3, which
goes straight into the manuscript folder:

```
figures/manuscript_december/extended_figures/closeread_combined_bAgePho2.svg
```

### 3. The combined figure (conda env `snakemake`)

```bash
conda activate snakemake
```

```bash
python read_support/plot_closeread_combined.py \
    --closeread /local/storage/kav67/RedwingedBlackbird_new/closeread \
    --sample bAgePho2 \
    -i /local/storage/kav67/clean_birds \
    --order Songbirds --species RedWinged_Blackbird \
    --column bAgePho2_pri:IGH \
    --column bAgePho2_pri:IGL \
    --column bAgePho2_alt:IGL \
    -o figures/manuscript_december/extended_figures/closeread_combined_bAgePho2
```

Writes `closeread_combined_bAgePho2.svg` and `.png`. Needs step 1 to have run
for every `--column`, and needs the CloseRead run directory, since the QC rows
come from its `errorStats/` and `errorPlots/` output.

Columns are lettered A, B, C ... in the order given, so above A is IGH, B is
IGL on the primary haplotype and C is IGL on the alternate. `--panel-labels`
sets the letters, and an empty string drops them.

### Another bird

Point `--bam` at that assembly's read-to-assembly BAM and give its
Order/Species/Haplotype as they appear under `INPUT_DIR`. The haplotype needs
`refined_ig_loci/summary.csv`, `{Contig}_{Locus}.tsv` and
`{Contig}_{Locus}_strand_demirrored.bed` already present — run
`alignment/self_alignment_bed.py` first if the last two are missing.

## Result for bAgePho2

| | IGH (`ptg000161l`) | IGL (`ptg000008l`) |
| --- | --- | --- |
| locus length | 86.1 kb | 42.0 kb |
| mean depth | 31x | 59x |
| inversions (diagonal, arms ≥ 250 bp) | 113 | 0 |
| spanned end to end by one read | 106 (94%) | — |
| held by a read chain instead | 7 | — |
| unsupported | **0** | — |
| median reads per spanned inversion | 23 | — |
| inverted-repeat pairs | 516: 251 spanned, 265 chained, 0 unsupported | 0 |

Chain depth over the IGH locus is a median 14x, and 10–13x inside each of the
seven long inversions. It falls to 0 only in the first 3.2 kb of the locus,
where plain depth is also 4–14x: that is the contig edge (`ptg000161l` starts
1787 bp before the locus), upstream of every V gene and every inversion.

Every inversion in the locus is supported. The seven that no single read spans
are 21–56 kb, longer than the longest read (34.7 kb), but each is crossed at
every position by 10–13 reads carrying ≥ 5 kb of alignment on both sides, and
each is fully tiled by shorter inversions that *are* individually read-spanned —
2–6 of them nested on the same midpoint, since these are nested palindromes
rather than independent features. All 171 reads over IGH are MAPQ 60, so the
chain is not built on ambiguous placements.

This is why `support` has three levels rather than a spanned/not-spanned flag:
the binary version made the seven longest inversions look unsupported when the
evidence for them is only one step less direct than for the rest.

On the dot plot those seven are the long blue antidiagonals crossing the main
diagonal, against a lattice of 477 inverted repeat pairs. The IGL dot plot has
no antidiagonal structure at all — 153 forward hits and nothing else.
