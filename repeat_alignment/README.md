# repeat_alignment

The dot plots show an inverted repeat as a line. A reviewer asked, reasonably,
how similar the two arms of such a repeat actually are and how many V elements
sit inside each one — neither of which a line answers. These two scripts answer
both by showing the bases.

| Script | What it does |
| --- | --- |
| `extract_repeat_alignment.py` | Pulls one inverted repeat's two arms out of a locus, takes LASTZ's own alignment of them, matches each arm-A V gene to its best arm-B partner, and writes the alignments, a windowed dot plot and tidy per-column tables |
| `scan_strand_mirroring.py` | Tests the strand-mirroring finding across every bird, picks the real call of each mirrored pair, and reports MinDir before and after. `--write-genes` makes a de-mirrored table for the MinDir figure, with `--undecided drop|one|all` (per locus, e.g. `drop,IGL=one`) deciding what happens to positions no motif could resolve; `--clean-files` writes a de-mirrored `combined_genes_{locus}_demirrored.txt` beside every haplotype's `_clean.txt`; `--examples` dumps one haplotype's calls and a couple of mirrored pairs, residue by residue, for `plot_demirroring_example.R` |
| `reviewer_response.md` | Draft response text, the figure legend, and what to settle before submitting |
| `plot_demirroring_example.R` | Draws the before/after figure: a window of the chicken IGH V region with the raw calls over the genes that survive, then two mirrored pairs to scale with both calls translated, so a reader can see that only one of the two reads as a V framework |
| `plot_repeat_alignment.R` | Draws the figures: the three-panel **zoom** (dot plot, readable bases, V-gene identities), plus a map of the repeat, the whole arm alignment base by base, and the paired V genes |

Nothing here is in the Snakemake workflow. It is a per-figure tool, run by hand
for the repeats you want to show, like `sex_check/` and `read_support/`.

## The figure

> **As of 2026-12-08 this folder ships ONE figure:** the four-panel fold-back
> figure for the black-capped chickadee,
> `figures/manuscript_december/bPoeAtr1_alt_IGH_chickhp_hairpin.{png,svg}`, drawn
> by the `hairpin` entry in `DRAW`. The tawny owl `zoom` and everything else
> this script can draw were deleted from `figures/`; the code still draws them
> and `archive/repeat_alignment_other_figures.md` has the commands, the
> settings they were drawn with and why they existed. **Read the rest of this
> section as history** — it describes the owl `zoom` as the manuscript figure,
> which it no longer is.


`zoom` is the one to show. The manuscript figure is the **tawny owl**, built at
180 mm wide by `ZOOM_LAYOUT <- "stacked"`:

```bash
conda activate snakemake
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Owls --species Tawny_Owl --haplotype bStrAlu1_pri --locus IGH \
  --arms 10497-18673,23140-30905 --label owl \
  --zoom-width 80 --zoom-min-ungapped 1.0 --min-pair-identity 95
```

```bash
conda activate bird_ig && Rscript repeat_alignment/plot_repeat_alignment.R
```

Three panels:

- **A** — the self-alignment over a ~20 kb window, both axes the same locus,
  the y axis running top to bottom as the other dot plots in the manuscript do.
  Every hit is coloured by identity on **the same scale as the PatchWorkPlot
  figures**: viridis reversed over 75–100%, so 75% is yellow and 100% is purple,
  with the floor matching the `--min-pi 75` those are run with. Forward and
  inverted hits share that scale — an inversion is a repeat like any other, and
  it is the direction of the line, not its colour, that says which it is. The
  repeat under discussion carries a grey halo, which it needs now that every
  line is coloured. The main diagonal of self-identity is drawn by hand: LASTZ
  drops the trivial self-match, and without it the panel does not read as a
  self-alignment. The two arms are shaded on both axes and the V genes ticked
  along them, so the count inside each arm can be read off. A circle marks where
  panel C comes from.
- **B** — the two arms as the aligner places them, arm A along the locus and
  arm B reverse complemented, with their V gene positions as boxes and a ribbon
  joining each arm-A position to the arm-B position aligned to it, labelled with
  identity over the columns they share. Because arm B is inverted, the first
  position of arm A faces the *last* of arm B. This is what tells a reader that
  the repeat carries the *same* V genes twice rather than merely similar ones.
  The bracket on the right is the spacer, joining the end of arm A to the start
  of arm B — without it the panel reads as two unrelated sequences instead of
  one continuous stretch of DNA folded back on itself. The dark ticks along a
  bar are columns where *that* arm carries a gap in the alignment: sequence the
  opposite arm has and this one does not. They are the only thing in the panel
  that shows indels rather than substitutions, so say what they are in the
  legend — a reader who does not know will read them as another kind of gene.
  **Arrows inside the gene boxes are individual V calls**, pointing the way the
  call reads *in this alignment* — `strand_in_alignment`, which is already
  flipped for arm B since arm B is drawn reverse complemented. A genuine
  inverted duplicate therefore shows its two arrows pointing the same way.
  Calls are drawn rather than positions on purpose: most positions merge a `+`
  and a `-` call and so have no single orientation, and two opposed arrows say
  that instead of hiding it.
- **C** — 80 bp (`--zoom-width`) of that repeat with readable nucleotides, arm
  A above arm B, labelled with their locus coordinates, mismatches and gaps
  marked, and the window's percent identity given against the whole repeat's.
  It runs as **one unbroken row**, which is what the figure is wide for: a
  reader compares two sequences by running an eye along them, and a window
  broken into rows makes them do it several times over. So `--zoom-width` is
  set by how much fits on one row at `ZOOM_WIDTH_IN` — about 80 nt — rather
  than by how much sequence one would like to show. A longer window may also
  not be gap-free; `--zoom-min-ungapped 1.0` says so rather than quietly
  returning one with gaps in it.

`ZOOM_LAYOUT` picks the shape. `"stacked"` is the manuscript one: A fills the
left half at its natural square aspect, B and C stack in the right half beside
it, and B stretches into whatever height C leaves. C is wrapped to `ZOOM_WRAP`
nt per row there (30), since half the figure width is not enough for 60 nt at a
size anyone would call readable. `"side"` puts all three in a row at 13 in,
which is easier to read on screen.

`ZOOM_WIDTH_IN` and `ZOOM_HEIGHT_IN` are 14.72 × 7.4 in — a wide figure, so that
C fits on one row. **Width is the knob**, and the two sizes are tied: A is
square, so the height has to be whatever A's share of the width makes it, and
`widths = c(1, 1.35)` in `plot_zoom()` splits the two columns. A's colour bar
sits under its axis rather than beside it, so the square gets the whole column
width. `ZOOM_PNG_PX` (1472) is the exact pixel width of the PNG, and the dpi is
derived from it; the SVG is vector and ignores it. `save_pair()` writes the
PNG through ggsave and the SVG through the **cairo** device, because ggsave
picks svglite for a `.svg` and svglite writes one `font-family` with no
fallback — any viewer without that exact font drops to a serif, which is why
these SVGs used to come out looking like Times while their PNGs were fine.
Cairo draws text as glyph outlines, so the SVG carries the same typeface the
PNG does; the trade-off is that the text is no longer selectable. The
base-by-base `arms` and `vpairs` pages opt out (`cairo = FALSE`): they are one
monospace family throughout, outlining tens of thousands of glyphs would
multiply the file size, and leaving them as text means the sequence can still
be copied out. `FIG_SCALE` scales the titles
and the schematic's labels, which were set for a 7 in figure and are lost on a
14 in one. `ZOOM_RATIO` fixes the row spacing in C as a multiple of one
nucleotide's width — without it the three rows spread over whatever height the
panel happens to get and stop reading as an alignment.

**The panels carry a title and nothing else.** `PANEL_SUBTITLES <- FALSE` keeps
the explanation in the figure legend, where a reader looks for it; the legend
draft in `reviewer_response.md` carries all of it. Set it `TRUE` to put the
subtitles back on the panels while working.

Window choice is `--zoom-pick`, and the default matters: **representative**
takes the window whose identity is closest to the whole repeat's, so the printed
bases are typical rather than cherry-picked — say so in the legend, because a
reviewer who suspects a hand-picked window will discount the panel. `best`,
`worst` and `gene` (centred on the longest V gene in the alignment) are there
for contrast, and `--zoom-at` takes an explicit column.

Two guards shape the default pick. `--zoom-min-ungapped` (0.95, set to 1.0 for
the manuscript figure) keeps out windows that are mostly gap, since a gap column
shows a reader nothing. `--zoom-edge-margin` (0.03) keeps the window out of the
first and last 3% of the alignment, where a local alignment is least reliable
and where a window would also invite the question of why it was taken from the
edge.

## Counting V genes, and pairing them

Two things here were wrong in the first version of this figure and are worth
stating plainly, because both make a repeat look different from what it is.

**V calls are not V genes — the caller mirrors them onto both strands.**
40.3% of V calls in `gene_list.csv` (33,240 of 82,451) overlap an opposite-strand
call by more than 50 bp. The mirroring is not occasional, it is near-total:
of the 90 chickadee `bPoeAtr1_alt` IGH positions that carry two calls, **all 90**
carry exactly one `+` and one `-` (house finch 64 of 64, tawny owl likewise).
Not one position anywhere carries two same-strand calls. Two real V genes cannot
overlap by 170–260 bp of a ~300 bp gene, so one call of each pair is an artefact.

Do **not** test this by comparing the two calls' `Sequence` fields. `Sequence`
is stored in each call's own orientation, so a `+` call and the `-` call on top
of it hold a sequence and (near enough) its own reverse complement; the ~25%
identity that comes back is what that comparison always gives and is no evidence
either way. An earlier version of this file drew exactly that wrong conclusion.

`merge_calls_to_positions()` collapses the pair into one position,
`gene_positions.tsv` records which calls went into it, and `--merge-overlap`
sets the threshold. The same factor applies to `NumV`.

### Which call is the gene

The two calls at a position are told apart by **translating each in its own
orientation** (`v_motif_score()`). An avian IGHV framework reads only one way:
FR1 `[LV]ESGG`, FR2 `W[IV][RK]Q`, FR3 `Y[FY]C[AG]`. A real gene shows them, its
mirror shows none — across a whole IGH locus about half of all V calls score
zero in every reading frame (chickadee 100 of 201, house finch 111 of 201, tawny
owl 44 of 86). In the chickadee and owl repeats the split is clean: in every
mirrored position exactly one call scores above zero.

Two things that do *not* decide it:

- **`Productive` doesn't.** 18 of the chickadee's 94 "productive" calls, and 27
  of the house finch's 99, carry no V framework motif in any frame.
- **IgDetective doesn't, because it never ran.** All **361** `predicted_genes_IGH`
  directories under `INPUT_DIR` are empty. Every IGH V call in this dataset
  comes from the iterative minimap2 homology search in `iterative_search/`,
  which reports a strand per hit but has no RSS test to choose between them.
  Its `PI` column is no help either: by the final iteration found genes are back
  in the reference set, so both members of a mirrored pair score ~99.7%.

**The test checks out against the repeat itself.** Each call is scored on its
own, with no knowledge of which arm it is in or what it pairs with. But the two
arms of an inverted repeat are reverse complements, so a gene and its duplicate
*must* read in opposite directions along the locus — and they do. Of the 19
paired positions across the three repeats, 17 come out opposite; and of the 11
pairs where **both** sides were decided by the translation test, **11 of 11** do.
The two that disagree each have one side resolved by `called` rather than
`motif`, i.e. a position where the caller reported only one strand and that
lone call may itself be the mirror. Nothing in the test enforces this, so it is
a real check rather than a restatement.

`strand_source` in `gene_positions.tsv` says how each position was decided:
`motif` (the translation test), `called` (only one call, so its strand stands),
`polarity` (no call translates, or they tie — the locus polarity below is used),
`ambiguous` (that too is unavailable).

### Why panel B shows a strand sign and not an arrow

`IGHD.csv` gives the D cluster, which fixes the polarity of the locus: a V gene
in germline orientation transcribes towards D. In every haplotype used here D
sits downstream of the V cluster (chickadee 3 calls at ~106,844 of 108,443;
house finch 7 at ~77,484; tawny owl 10 at ~64,240), so `+` points towards IGHD.
`d_polarity()` works it out per repeat and the summary records `d_strand`,
`n_d_genes` and `d_midpoint`.

Panel B used to draw that as an arrow, `+` pointing right on both arms. It
does not work. Arm B is drawn reverse complemented, so its *coordinates* run
right to left, and it is folded round to meet arm A — any arrow in that arm is
read against whichever frame the eye picks, and unfolding the hairpin would
send every arm-B arrow the other way. The arrow was correct about the genome
and wrong about the page.

**Panel B now writes the strand itself on each gene box**, `+` or `−`. That is
a property of the gene in the assembly, not of the drawing, so no frame is
involved, and it says the thing the panel is for: a gene and its inverted copy
sit on opposite strands, so the pairs joined by ribbons read `+/−` or `−/+`.
The resolved strands alternate the way the locus does: chickadee arm A reads
`- + - + - + -`, tawny owl arm A `- + - + - + - +`.

The `map` panel keeps its arrows — it draws the whole locus in one coordinate
frame, where a direction means one thing.

**Pair genes by alignment column, not by sequence identity.** Picking each
gene's most similar partner anywhere in the other arm answers a different
question, and in a locus where every V gene resembles every other it gets the
answer wrong — it paired tawny owl A1 with B1 at 66% when A1 and B8 occupy the
same alignment columns. `pair_positions()` matches positions by overlap in the
arm alignment, which is the correspondence an inverted repeat actually has: the
first position of arm A faces the last of arm B. For the tawny owl all eight
positions pair, 88.9–100%, with A1/B8 and A2/B7 identical.

**A position with no partner is a result, not a failure.** `pair_positions()`
leaves `b_position` empty when no arm-B position overlaps the arm-A position's
alignment columns, and keeps the arm-A details on the row. In the house finch
that is the honest answer: of three arm-A positions only one pairs. A2 and A3
sit at columns 1,746–2,085 and 2,227–2,527, which align to 68,859–69,198 and
68,417–68,717 in arm B, and arm B carries no V call there; arm B's own B2 has
no counterpart in arm A either. The two arms are 91.4% identical in sequence
and still differ in V gene content, which is itself worth saying. The figure
draws those positions as boxes with no ribbon.

`v_pairs.tsv` still holds the per-call best-identity pairing, because the
`vpairs` alignment panel aligns individual gene sequences. `arm_gene_pairs.tsv`
is the authoritative one and is what the figure uses.

## Two identities, and which one to quote

LASTZ's `id%` counts identities over the columns where **both** arms have a
base. Dividing by every column instead, gaps included, gives a lower number.
They are the same alignment:

| | over aligned bases (`id%`) | over all columns |
| --- | --- | --- |
| house finch arms | 91.4% | 85.0% |
| tawny owl arms | 89.0% | 77.7% |

`summary.tsv` carries both, as `aln_percent_identity` and
`aln_percent_identity_all_columns`. The figures quote the first, so the number
beside the bases is the same number behind the dot plot and in
`inversion_details.tsv`. Say which one a legend means.

## Where the alignment comes from

The arms are **not** re-aligned by default. `{Contig}_{Locus}_text.tsv` — the
`self_align_text` rule, which exists because `hairpin.py` needs sequence — holds
LASTZ's own alignment of every hit, gaps and all, so the extractor looks the
repeat up there and uses it. That makes the figure's identity the identity the
inversion calls were made with rather than a second opinion from another
aligner. `--no-lastz-text` falls back to Clustal Omega, which is also what
happens if the hit is not in the file. `summary.tsv` records which was used in
`aln_source`, and for an inverted hit LASTZ already reports `text2` in the
alignment's orientation, so no further reverse complementing is done.

## What an inverted repeat is here

One LASTZ self-alignment hit with `strand1 != strand2` — the same signal
`inversions/summarize_inversions.py` counts. Arm A is `start1..end1`, arm B is
`start2+..end2+`. A hit with `start1 == start2` and `end1 == end2` is the
**diagonal** (self-palindromic) case: one segment that is its own reverse
complement, with no second arm to line up against. Those are listed but skipped
unless `--diagonal-halves` splits them at the midpoint.

Whichever way LASTZ reported the pair, the leftmost arm is called A, so `spacer`
is always positive and the map panel draws the repeat in locus order.

## The two alignments, and why there are two

**`arms`** is the whole repeat, arm A against the reverse complement of arm B,
every base. This is the "how similar are the repeats" answer, and it is the one
a reviewer asked for. It is printable while the arms are a few kb and not
otherwise — check `aln_columns` in `summary.tsv` before promising a figure:

| arms | columns | blocks of 60 | pages at 40 blocks |
| --- | --- | --- | --- |
| 2.4 kb | 2,593 | 44 | 2 |
| 8.2 kb | 8,306 | 139 | 4 |
| 20 kb | ~20,000 | ~333 | ~9 |

**`vpairs`** is each V gene in arm A above its best-matching V gene in arm B.
This is the "how many V elements, and are they the same gene twice" answer, and
it stays one page however long the arms are. For a repeat too long to print in
full, this is the panel to show.

Partners are chosen by best identity, not by mirror position: a repeat that has
gained or lost a gene puts the mirror partner one gene out, and the identity
then understates the similarity. `v_pairs.tsv` reports the mirror-position
partner alongside (`mirror_b_gene`, `mirror_is_best`) so the two can be compared.

## Colours

Blue and green are the manuscript's **IGH / IGL** colours, so the arms must not
use them or a reader will take arm A for IGH. The arms are pink (`ARM_A`,
`#C8669B`) and orange (`ARM_B`, `#E08A2E`), with darker versions for text, and
those carry everywhere an arm is identified: the bands and gene ticks on the
dot plot, the bars and gene boxes in the schematic, and the row labels on the
printed window. Gap ticks were amber, which is too close to the new arm B, and
are now dark grey (`GAP_COL`).

Identity keeps the viridis ramp of the PatchWorkPlot figures (75% yellow to
100% purple) in the dot plot and in the schematic's ribbons, so colour means
the same thing in both. `HAIRPIN_COLS`, the fold-back panel's three fills, is
deliberately **off** that ramp — see "Panel C's colours" for why.

## Coordinates

Three conventions meet here, so they are stated once and used throughout.

- the locus FASTA string is indexed from **0**
- LASTZ `start`/`end` are **1-based and inclusive**, so arm A is
  `locus[start1 - 1 : end1]`
- gene `Pos` is on the **contig**, so its offset in the locus is
  `Pos - StartPos - 1`, with `StartPos` from `refined_ig_loci/summary.csv`

Every output table carries `rel_start`/`rel_end` as 0-based half-open offsets
into the locus FASTA, which is what the self-alignment TSV and the `*_IGH.bed`
files are relative to.

A V gene's `Sequence` in `combined_genes_{Locus}_clean.txt` is already in gene
orientation — reverse complemented for minus-strand calls — so the cross-arm
comparison uses it as it stands, with no second reverse complement.

## Inputs

Per haplotype under `INPUT_DIR/{Order}/{Species}/{Haplotype}/`, all already
produced by the pipeline or the gene calling:

- `refined_ig_loci/summary.csv` — locus bounds on the contig (`StartPos`)
- `refined_ig_loci/igloci_fasta/{Locus}_{Contig}_{NumV}Vs.fasta` — the locus
- `{Contig}_{Locus}.tsv` — LASTZ self-alignment, from `alignment/self_alignment_bed.py`
- `combined_genes_{Locus}_clean.txt` — V gene calls (falls back to the raw file)
- `{Locus}D.csv` — D gene calls, read for their positions only, to fix which
  way along the locus the arrows point. Optional: without it the arrows still
  follow the translation test and only the tie-break is lost.

`clustalo` must be on `$PATH`. Run the Python in the `snakemake` env and the R
in `bird_ig`.

## Outputs

Written to a `repeat_alignment/` folder **under the haplotype directory**, not
into the repo, prefixed `{Haplotype}_{Locus}_{label}_`:

| File | What it holds |
| --- | --- |
| `arms.fa` / `arms.aln` | the two arms, and their Clustal Omega alignment |
| `arm_columns.tsv` | one row per alignment column: both bases, both offsets, match, gap |
| `arm_genes.tsv` | V genes in each arm, mapped onto alignment columns |
| `v_pairs.tsv` | each arm-A V gene, its best arm-B partner, identity, mirror partner |
| `v_pairs.fa` / `v_pairs.aln` | the paired V genes, and their alignment |
| `v_pair_columns.tsv` | one row per sequence per column of that alignment |
| `dotplot.tsv` | self-alignment hits in the window, as dot-plot segments |
| `window_genes.tsv` | V genes in the window, tagged by which arm they fall in |
| `zoom.tsv` | the 60–100 columns printed with readable nucleotides |
| `gene_positions.tsv` | V calls collapsed into V gene positions, per arm, each with one resolved `strand_locus` and the `strand_source` that decided it |
| `arm_gene_pairs.tsv` | each arm-A position and the arm-B position facing it, with identity over the columns they share — the authoritative pairing |
| `summary.tsv` | the numbers for the figure legend, including `d_strand` / `n_d_genes` / `d_midpoint` |
| `hairpin.tsv` | this repeat's row from `palindromes.tsv`, when it is a diagonal inversion |
| `hairpin_all.tsv` | the whole of `palindromes.tsv`, so the panel can draw the distribution |
| `candidates.tsv` | every repeat that passed the filters, with `--auto` or `--list` |

Figures land in `figures/manuscript_december/extended_figures/` — except the
fold-back figure, which is a main manuscript figure and goes one level up in
`figures/manuscript_december/` itself. That is `HAIRPIN_FIG_DIR`; everything
else uses `FIG_DIR`.

## Running it

Pick a repeat first:

```bash
conda activate snakemake
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Owls --species Tawny_Owl --haplotype bStrAlu1_pri --locus IGH \
  --list
```

Then take one, by coordinates or by letting it choose:

```bash
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Owls --species Tawny_Owl --haplotype bStrAlu1_pri --locus IGH \
  --arms 10497-18673,23140-30905 --label owl --min-pair-identity 95
```

`--auto` takes the best-scoring pair inside `--min-arm` / `--max-arm` /
`--min-identity` / `--min-genes`, which default to something that fits on a
printed page. Then draw it, after adding a row to `SAMPLES` at the top of the R
script:

```bash
conda activate bird_ig
Rscript repeat_alignment/plot_repeat_alignment.R
```

`DRAW` at the top of the R script picks which figures to save — `zoom` is the
one for the manuscript; `map`, `arms` and `vpairs` are the longer views. The dot
plot window is `--window` (20 kb by default), `--dot-minlen` (1 kb) and
`--dot-minpi` (75%): a V gene matches every other V gene, so at the 250 bp used
for *counting* inversions the plot is a solid lattice. `--dot-minpi` matches the
`--min-pi 75` the published PatchWorkPlot figures are run with, which is what
lets this panel and those share a colour scale; set it to 0 to draw everything,
but then the yellow end of the scale no longer means the same thing in the two
figures.

## The repeats used for the figure

Both are species already in the Figure 1C dot plots, so a reader can find the
repeat in the panel they were looking at.

| | House finch `bHaeMex1.pri` | Tawny owl `bStrAlu1_pri` |
| --- | --- | --- |
| contig | `JAPYKC010000061.1` | `JAVFLD010000162.1` |
| arm A | 61,434–63,850 (2,417 bp) | 10,497–18,673 (8,177 bp) |
| arm B | 68,352–70,943 (2,592 bp) | 23,140–30,905 (7,766 bp) |
| spacer | 4,501 bp | 4,466 bp |
| LASTZ identity | 91.4% | 89.0% |
| V calls | 4 / 3 | 16 / 14 |
| V gene positions | 3 / 2, **one pair** | **8 / 8**, all eight paired |
| arm alignment | 2,595 columns, **91.4%** of aligned bases | 8,511 columns, **89.0%** |
| best V pairs | 97.3%, 97.0% | three at **100.0%**, then 99.6%, 98.9% |
| printed window | 91.2% over 80 bp | **88.8% over 80 bp**, gap-free |

**The tawny owl is the manuscript figure.** All eight of its V gene positions
pair across the repeat, in exact mirror order (A1/B8 … A8/B1), at 88.9–100%
identity — and A1/B8 and A2/B7 are *identical* over 300 and 396 aligned columns.
That is what inversion-mediated duplication looks like at the sequence level,
and more than a dot plot can ever show. The house finch is the second example if
one is wanted, and it makes the opposite point: a repeat can be 91.4% identical
in sequence and still carry different V genes on its two arms (one position
pairs out of three). Being the smaller repeat, it is also the one whose whole
arm alignment prints in two pages.

## The fold-back figure, and the spacer question

A reviewer comparing the three-panel figure (spacer 4,466 bp) with the hairpin
figure (labelled "Hairpin Spacer 15bp") will ask why the two disagree. They do
not, and the answer is worth having ready.

**The 15 bp is not a spacer.** `MiddleIdentity15bp` in `palindromes.tsv` is the
identity of the **central 15 bp of the alignment**, scored against a random
15 bp window of the same alignment. It is a probe width, chosen; nothing in
`inversions/hairpin.py` measures how long a loop is. The axis label on
`figures/hairpin.svg` says otherwise and is the thing to fix. The result does
not depend on the width either — `palindromes.tsv` carries 10, 20 and 50 bp as
well, and the center sits 15–20 points below a random window at all four:

| window | center | random | difference | center > random |
| --- | --- | --- | --- | --- |
| 10 bp | 60.0% | 75.0% | −15.0 | 27.2% |
| 15 bp | 57.1% | 73.3% | −16.2 | 25.3% |
| 20 bp | 55.0% | 75.0% | −20.0 | 23.1% |
| 50 bp | 56.5% | 72.7% | −16.2 | 20.0% |

**The two figures show different structures.** `hairpin.py` runs only on
*diagonal* inversions — `start1 == start2 && end1 == end2`, a region aligned to
its own reverse complement. The two stem halves are contiguous, so the spacer is
zero and the "tip" is the axis of symmetry. The three-panel figure's repeat is
non-diagonal: `start1 = 10,497`, `start2 = 23,140`, two separated arms. It does
not appear in `palindromes.tsv` at all. The same owl locus carries 12 diagonal
inversions as well, so one haplotype makes both kinds.

**There is no 15 bp example to find.** Over all 420 IGH self-alignments, inverted
non-diagonal hits with arms ≥ 250 bp and no overlap:

| | spacer |
| --- | --- |
| 5th percentile | 2,971 bp |
| median | 33,498 bp |
| 95th percentile | 901,202 bp |

Not one of the 253,840 has a spacer ≤ 50 bp; seven are ≤ 100 bp; the shortest
with arms ≥ 2 kb is **178 bp** (common cuckoo `bCucCan1_alt`). The owl's
4,466 bp is around the 7th percentile — already a short spacer, not a long one.

### The `chickhp` sample

So instead of hunting for a short spacer, run the arm figure on a *diagonal*
inversion and put the two side by side. `--diagonal-halves` splits one at its
midpoint, which makes the halves the two arms and the spacer zero by
construction.

**Which one.** The figure is only worth showing if both halves carry several V
genes, and most diagonal inversions do not. Scanning all 420 IGH
self-alignments for diagonal hits of 1.5–40 kb at ≥ 85% identity leaves **78**
with three or more *merged V gene positions* in both halves. The tawny owl is
not among them — its best fold-back has two positions per half — so this panel
uses a different species from the three-panel figure. The best of the 78 is the
**black-capped chickadee** `bPoeAtr1_alt`, which has both the highest identity
and nearly the most genes:

```bash
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Songbirds --species BlackCapped_Chickadee \
  --haplotype bPoeAtr1_alt --locus IGH \
  --arms 45795-51044,51045-56293 --label chickhp --diagonal-halves \
  --zoom-width 150 --zoom-min-ungapped 1.0 --window 16000 --dot-minlen 500
```

That gives a four-panel figure (`DRAW` entry `hairpin`, saved as
`{key}_hairpin.svg`): the dot plot, the two arms aligned, **the fold-back
test**, and the bases.

**Panel C is the whole dataset, not this repeat.** It is
`plots/manuscript/hairpin_identity.R`'s figure redrawn — same violins, same
boxplots, same three categories, same labels, same fills — so a reader moving
between the two reads them the same way. That script was brought onto this
one's wording and palette rather than the other way round: `MiddleIdentity15bp`
is the identity of the center 15 bp, so both now label it "center 15 bp" and
not "Hairpin Spacer 15bp", and its `HP_COLS` is this `HAIRPIN_COLS`. **If one
changes, change the other.** What panel C shows is all
15,751 diagonal inversions found in **IGH across every bird in the dataset**:
330 haplotypes, 158 species, 16 orders. `hairpin.py` runs on IGH only.

The example's *own* fold-back numbers are in `hairpin.tsv` and belong in the
legend rather than on the panel — marking them on the violins only invites the
question of what the mark is.

| | chickadee `bPoeAtr1_alt` | house finch `bHaeMex1.pri` |
| --- | --- | --- |
| arms | 45,795–51,044 / 51,045–56,293 | 29,568–33,144 / 33,145–36,721 |
| arm length | 5,250 bp each | 3,577 bp each |
| spacer | **0 bp** | **0 bp** |
| arm alignment | 88.3% of aligned bases | 82.0% |
| V gene positions | **7 / 6** | 6 / 5 |
| paired | 6 of 7, mirror order A1/B6 … A7/B1 | 5 of 6 |
| pair identities | 99.8, 99.7, 98.9, 97.9, 85.2, 83.2% | 99.7, 97.7, 88.9, 86.7, 84.9% |
| whole inversion (LASTZ) | 92.0% | 85.1% |
| center 15 bp | 50.0% | 78.6% |
| random 15 bp | 100.0% | 100.0% |

**The chickadee is the better figure**; the house finch (`--label hfhp`,
`--arms 29568-33144,33145-36721 --window 12000`) is built too and has one thing
the chickadee does not: it is the *same haplotype* as the separated repeat in
the three-panel figure, so the pair shows one locus making both kinds. Against
that, four of the chickadee's six pairs are above 97% while the house finch's
unpaired position sits in the middle of the arm and breaks the mirror visually.

In both, one arm-A position has no counterpart and is drawn as a box with no
ribbon — the same honest case the house finch shows in the three-panel figure.

**No spacer length is printed** when `spacer == 0`: the bracket still joins the
end of arm A to the start of arm B, because that join is what makes the two one
fold-back, but there is no length to write on it.

**Two identities in one figure, deliberately.** The halves are not themselves a
LASTZ hit — LASTZ reported the fold-back as one diagonal hit covering
45,795–56,293 — so Clustal Omega aligns them and panel D quotes its 88.3%.
Panel C quotes LASTZ's 92.0% for the fold-back as a whole, which is what
`palindromes.tsv` holds. They measure the same thing through different
aligners; say so in the legend rather than letting a reader find the
discrepancy.

In panel A the difference between the two kinds is visible without reading a
number: a diagonal inversion's antidiagonal **touches** the main diagonal at the
fold-back point, while a separated repeat's sits well off it, displaced by the
spacer.

## Two things to know before writing a legend

**The dot plots are drawn at `--min-len 15000`** (`config/config.yaml`,
`patchworkplot_args`), so every inverted line visible in Figure 1C is at least
15 kb — much longer than the default `--max-arm`, and 76–79% identical rather
than ~90%. The repeats aligned here are real and in the same loci, but they are
*not* the lines a reader sees in that panel. Either say so, or redraw the dot
plot for that species at a lower `--min-len`.

**V calls overlap.** 40.3% of V calls in `gene_list.csv` (33,240 of 82,451)
overlap an opposite-strand call by more than 50 bp. Their sequences are ~25%
identical, so they are not the same gene called twice, but they cannot both be
intact V genes either. The map panel packs genes into lanes rather than drawing
them on one line, so an overlapping pair is visible as two arrows and the count
can be checked by eye. If a legend says "16 V genes in arm A", expect to be
asked about this; `summary.tsv` carries the productive-only counts as well.


## Does the mirroring hold across the manuscript? (`scan_strand_mirroring.py`)

The mirroring was found in one chickadee repeat, so it was tested on all of it.
The script reads the **same table the MinDir figure reads**
(`gene_list.csv`), restricted to the 127 manuscript species in
`IGH_VGP_table_v2.tsv`, and reuses `merge_calls_to_positions()` and
`v_motif_score()` from `extract_repeat_alignment.py` rather than restating them.

```bash
python repeat_alignment/scan_strand_mirroring.py \
  -i /local/storage/kav67/clean_birds --locus IGH --write-genes
```

**1. The mirroring is total.** Across 13,183 IGH V calls in 127 species and 16
orders, 4,847 positions are built from two or more calls, and **4,847 of 4,847
carry both strands**. Not one position anywhere carries two same-strand calls.
Overall 56.9% of calls translate with no V framework in any reading frame
(per contig: median 52.3%, IQR 48.8–59.4%).

**2. A lone call is not a gene either.** 3,480 positions carry a single call,
and **52.9% of those translate with no V framework** — mirrors whose partner
simply went uncalled, so their strand is the wrong one. They are tagged
`called_nomotif` and excluded from every count. What the 8,327 positions turn
out to be:

| | positions | |
| --- | ---: | --- |
| gene, mirror removed by the motif test (`motif`) | 3,937 | 47.3% |
| gene, lone call that translates (`called`) | 1,639 | 19.7% |
| not a gene: lone call, no V framework (`called_nomotif`) | 1,841 | 22.1% |
| not a gene: pair, neither translates (`ambiguous`) | 910 | 10.9% |

5,576 genes out of 13,183 calls.

**3. MinDir today is measuring the mirroring, not the biology.** `mindir_calls`
reproduces `plots/manuscript/mindir_tree.R` exactly (max |difference| = 0 over
all 127 species), and because every gene is written on both strands it is
pinned against its 0.5 floor:

| | median | range |
| --- | ---: | --- |
| MinDir on raw calls — what the figure shows now | 0.512 | 0.500–0.613 |
| MinDir on genes, mirrors removed | 0.565 | 0.500–1.000 |
| the 56 species left with ≥30 genes, on calls | 0.511 | 0.500–0.551 |
| the 56 species left with ≥30 genes, on genes | 0.551 | 0.500–0.767 |

It rose in 92 contigs, fell in 13, unchanged in 16.

**Read the extremes with care.** De-mirroring is expensive: a median of 27
genes kept per species from 64 calls, and 13 species drop below 10 genes, where
a majority-strand fraction is noise. The Swift Parrot's 1.000 rests on a single
gene. Among species with ≥30 genes the widening is real but smaller, 0.500–0.551
to 0.500–0.767.

**4. Genes alternate along the locus** more often than chance: median
`frac_alternating` 0.650 per contig (IQR 0.500–0.755), above 0.5 in 89 of 121
contigs. This is descriptive and per locus — it is *not* phylogenetically
corrected, so no clade claim can rest on it as it stands.

### Remaking the MinDir figure

`--write-genes` writes `strand_mirroring_IGH_genes.csv` with `gene_list.csv`'s
own columns plus `StrandSource`, holding one row per gene with the mirrors
dropped. Point `GENE_LIST_FILE` in `plots/manuscript/mindir_tree.R` at it and
re-run.

`--undecided` says what happens to the positions no motif could decide:

| mode | what it writes | for |
|---|---|---|
| `drop` (default) | one row per decided gene | the MinDir figure, and IGH anywhere |
| `one` | the undecided positions too, still one row each | counting IGL, where the undecided are mostly real genes |
| `all` | every call an undecided position had, tagged in `StrandSource` | auditing; do not count them |

The mode can differ per locus -- `--undecided drop,IGL=one` -- and for the
summary tables it must. IGH is 62.7% mirrored and its undecided positions are
the wreckage of that (lone calls whose partner went uncalled), so dropping them
is right. IGL is 1.8% mirrored, and its ~3,900 undecided positions are
overwhelmingly single calls that simply do not score against an **IGHV**
framework panel; dropping those would cut a quarter of IGL for a reason that
has nothing to do with mirroring. `--keep-undecided` is a deprecated alias for
`--undecided all`.

Outputs land beside the data, under `INPUT_DIR`:
`strand_mirroring_{locus}.tsv` (per contig), `_species.tsv` (per haplotype,
aggregated the way the figure aggregates) and `_genes.csv`.


### A de-mirrored gene file per bird (`--clean-files`)

```bash
python repeat_alignment/scan_strand_mirroring.py \
  -i /local/storage/kav67/clean_birds --locus IGH --clean-files
```

Walks every haplotype under `INPUT_DIR` and writes
`combined_genes_IGH_demirrored.txt` **beside** each
`combined_genes_IGH_clean.txt` — same columns, same order, same tab separator,
one row per gene instead of one per call, plus a trailing `StrandSource`. The
original is never touched. `--dry-run` reports without writing.

Note this reads the per-haplotype `_clean.txt` files, **not** `gene_list.csv`:
the two are different lineages (`gene_list.csv` matches the unfiltered
`combined_genes_IGH.txt` in 307 of 358 haplotypes, `_clean.txt` in 31), so the
counts here will not match `strand_mirroring_IGH.tsv`. Use this output to
replace `_clean.txt` in per-haplotype work, and `strand_mirroring_*_genes.csv`
for anything built on `gene_list.csv`, such as the MinDir figure.

**355 files written** (3 haplotypes have no V calls at all:
`bSpoIbe1`, `bAgePho2_alt`, `bZonAlb1_pri`).

| | |
| --- | ---: |
| V calls in | 38,735 |
| gene positions | 25,498 |
| genes written | **20,476** (52.9% of calls) |
| median per haplotype | 40 genes from 75 calls |

How each gene's strand was decided, and what it is:

| `StrandSource` | genes | |
| --- | ---: | --- |
| `homology` | 11,613 | 56.7% — mirrored pair, one call is V sequence as stored |
| `called` | 6,702 | 32.7% — lone call, homologous as stored |
| `flipped` | 2,021 | 9.9% — lone call *was* the mirror; strand corrected |
| `motif` | 140 | 0.7% — locus too small to seed a pool, motifs used |

14.5% of the genes written (2,974) translate with no V framework in any frame.
Those are the truncated and frameshifted pseudogene-type genes that the motif
rule alone would have thrown out, and keeping them is the point of the
homology test — but they are also where a false positive would hide, so
`StrandSource` plus a motif check is the way to audit them.

Undecided positions are dropped. `--undecided one` keeps them, one row each;
`--undecided all` keeps every call they had, tagged, which makes the file a
complete audit of the original rather than a clean gene list.
An index of what was written per haplotype lands at
`INPUT_DIR/combined_genes_IGH_demirrored_index.tsv`.

### The before/after figure (`--examples` + `plot_demirroring_example.R`)

A reviewer asked to *see* the mirroring rather than be told its size. Two
commands:

```bash
conda activate snakemake
python repeat_alignment/scan_strand_mirroring.py \
  -i /local/storage/kav67/clean_birds \
  -g /local/storage/kav67/clean_birds/gene_list-igl_h3_n7.csv --locus IGH \
  --examples Landfowl/White_Leghorn_Layer_Chicken/bGalGal1_pri
```

```bash
conda activate bird_ig && Rscript repeat_alignment/plot_demirroring_example.R
```

→ `figures/manuscript_december/extended_figures/bGalGal1_pri_IGH_demirroring_example.{png,svg}`.

`--examples` writes two tables into the haplotype's `repeat_alignment/` folder,
the same place `extract_repeat_alignment.py` writes, so no data lands in the
repo:

| File | What it is |
| --- | --- |
| `{hap}_{locus}_demirror_calls.tsv` | every V call on the contig: span, strand, framework-motif score, stop count, the two k-mer homology scores, the position it merged into, `StrandSource`, and whether it survived |
| `{hap}_{locus}_demirror_residues.tsv` | the example calls translated, one row per residue, with the framework motifs marked |

`--example-contig` picks the contig (default: the one with the most V calls),
`--example-positions L8,L9` names the pairs, and `--example-n` says how many to
pick when they are not named. The automatic choice ranks a pair on the gap in
framework motifs between its two calls, then on whether only the surviving call
carries an RSS heptamer, then on how far the two overlap. The RSS is the
tie-breaker worth having: the motifs and the k-mer homology both read the
call's own sequence and are two views of one test, while the heptamer
downstream of the gene is independent of both.

Three things the figure is built to say, in order:

1. **The pairs are the rule, not an occasional glitch.** Panel A puts the raw
   calls over the surviving genes in one window, and the shading marks every
   position holding two calls. Across the manuscript set 58% of IGH V positions
   hold two calls and **every one of those holds one on each strand** —
   4,785 of 4,785.
2. **One call of a pair is not a V gene.** Panels B and C translate both calls
   in their own best reading frame. One carries the frameworks and no stop
   codon; the other carries neither, and its k-mers match real V sequence only
   once reverse complemented.
3. **Which call survives is not a constant.** B keeps the `+` call and C the
   `−` call, two positions 900 bp apart. That is why the inflation does not
   cancel out of a count: per haplotype the kept fraction runs 15%–80%.

Two choices to defend if asked:

- **Each dropped call is printed in its own best frame** — most motifs, then
  fewest stops — not in the frame that makes it look worst. The panel is the
  most generous reading the call has.
- **FR1 is never marked.** `V_MOTIFS` scores FR1 as `[LV]ESGG` and chicken's
  framework 1 reads `LDESGG`, so a chicken V call scores at most 2 of 3. The
  pattern is left alone on purpose: it is what every de-mirroring decision in
  the manuscript was made with, and widening it now would mean re-running all
  of it. It costs nothing here — the mirror of each pair scores 0 either way,
  and the pairs are actually decided on k-mer homology, which does not
  translate anything. The figure says this in a footnote because a reader who
  spots `LDESGG` unhighlighted will otherwise assume the panel is wrong.

`WINDOW` in the R script sets panel A's span. 5 kb is about the limit: wider
and a 105 bp offset stops reading as an overlap; narrower and there are too few
pairs to show a pattern. The panel-B and -C schematics draw their arrowheads
with `arrow()` rather than as tapered polygons, because a 300 bp call fills
most of a 14.72 in panel and a taper of any sensible length in bp comes out as
a wedge several inches long.

## Text size, and why the fold-back figure has its own

`FIG_SCALE` sizes the text of every figure here. The fold-back figure packs
four panels onto a shorter page than the zoom does, so its text is set a notch
larger again by `HAIRPIN_TEXT` (1.3). The panels are shared functions, so the
multiplier cannot be an argument without threading it through every call:
`.TEXT_MULT` is what they read, `.scale()` and `.zoom_size()` are what they
call, and `with_text_scale()` raises it for the duration of one figure's build
and puts it back. **The zoom figure is untouched by this** — verified by
re-rendering the owl and house finch zooms before and after the change and
diffing them pixel by pixel.

Bigger letters in the base-by-base panel only have room if there are fewer of
them, so `HAIRPIN_ZOOM_BP` (125) trims the printed window from the middle, and
the panel title and its percent identity are **recomputed over the columns
actually drawn**. The identity is matches over columns where both arms have a
base, the same way `pick_zoom()` scores a window and the same way LASTZ reports
one, so the trimmed number stays on the same footing as every other identity in
the figure. The chickadee window goes 150 bp at 88.0% to 125 bp at 88.8%,
against 88.29% over the whole repeat — still representative, which is the
property `--zoom-pick representative` was chosen for. `0` keeps the whole
window. It briefly went to 105 bp to buy the letters more room, and went back
to 125 once panel D was freed from the grid alignment (below) and got that
room for nothing.

Panel D is then built at a size of its own: `HAIRPIN_ZOOM_TEXT` (1.22) on top
of `HAIRPIN_TEXT`, applied in `plot_hairpin_figure()` by building that one
panel inside a second `with_text_scale()`. It is the only panel meant to be
read letter by letter and the only one with the whole page width to do it in,
so the two constants move together: trimming 125 bp to 105 is what buys the
1.22. Panel B's title also has a short form in the fold-back figure
(`short = TRUE`), because the long one overruns into panel C once the text is
scaled up.

### Panel A's colour bar, and why its column is wide

The bar is **vertical, to the left of the plot**, with `identity %` rotated to
read up it rather than set above it. A square `coord_fixed` panel pays for a
legend whichever side it sits on — width taken off a square is height off it
too — so the only thing that matters is how little room the legend takes, and
rotating the title is what holds the whole thing to about half an inch. It was
briefly horizontal underneath for the same reason; left with a rotated title
costs about the same and keeps the row reading left to right. A's column in
`row3` was widened from 14 to 15 of 40 to pay for it, so the square itself is
unchanged.

### Panel C's colours

`HAIRPIN_COLS` is a cool monochrome: light slate `#A7BCCF` for the random
window, the same blue deeper at `#6E8CA6` for the center, and `#E2E2E2` for the
whole inversion as the neutral reference.

**These are category colours, not values**, and the point of this palette is
that they cannot be read as anything else. Two earlier versions both could be:

1. each violin filled with the colour of **its own mean**, which had to stretch
   the identity ramp down to 50% to separate the three at all, and so made
   yellow mean ~52% in C and 75% in A and B;
2. the two windows taking **the two ends of panel B's ribbon scale** — the
   purple of the best-matched pair and the yellow of the worst. The mapping was
   exact and stable across repeats, but that is the problem: a reader who has
   just taken percentages off that ramp in A and B meets the same purple and
   yellow in C and looks for a value in them. The means are 71%, 54% and 76%,
   nothing like the identities those colours stand for in the panels above.

The blues are nowhere on the viridis ramp, nowhere near either arm colour, and
no hue in them could be mistaken for a percentage. The y axis is where the
value is. (`pastel()`, which blended a ramp colour toward white to match what a
ribbon ends up looking like, existed only for version 2 and is gone;
`RIBBON_ALPHA` stays, because the ribbon geom still uses it.)

`plots/manuscript/hairpin_identity.R` draws the same three categories as its
own standalone figure and is on the same palette, as `HP_COLS`. The two are
kept in step by hand — there is no shared constant across the two folders — so
a change here needs the same change there.

### Saying that arm B is reverse complemented

The base-by-base panel prints **both ends** of each row's coordinate range, not
just the first, and tags arm B with the `rev. comp.` that panel B also uses.
Arm B's coordinates then visibly run *down* the row while arm A's run up
-- 52,616-52,512 against 49,458-49,562 -- so a reader can see the orientation
in the numbers instead of taking the label on trust.

**Neither panel draws an arrow.** Both had one (`→` on arm A, `←` on arm B)
and both lost it for the reason the strand signs are signs and not arrows: the
arms are drawn **folded back on each other**, so left and right on the page do
not mean the same direction in arm A and arm B, and an arrow in arm B points
the wrong way along the chromosome. In D the coordinates carry the direction
honestly; in B the words do. This is `plot_zoom_window`,
which the **zoom figure shares**, so the owl and house finch zooms carry the
same labels now; it is the same ambiguity in the same panel, so they should.

### What panel B no longer carries

Two things were taken off it, both behind flags near the top of the script:

| Flag | Was | Why it is off |
| --- | --- | --- |
| `SHOW_ARM_TICKS` | a row of locus coordinates along each arm, arm A's rising and arm B's falling | the arm label above each bar already gives the arm's full range **and** its direction, so the ticks repeated it five times over and crowded the gene labels |
| `SHOW_STRAND_KEY` | `+ / − = strand in the assembly`, on its own line under arm B | the figure legend is where a reader looks for a key, and the panel is tight once the text is scaled up |

Setting either `TRUE` puts it back; `y_floor` and `lab_off` follow the flags,
so the panel reflows rather than leaving a dead band where the text was.

Two more things went, with no flag behind them because nothing would want them
back. The **arm labels** are now just `arm A` and `arm B – rev. comp.`, centred
over their bars: the coordinate ranges they used to carry are in the figure
legend, and on the panel they only competed with the identities for the
reader's eye. And the **identity percentages are written vertically inside the
ribbons**, all at `(yA + yB) / 2`. They used to alternate above and below the
midline, which is what kept them from colliding, but it made the row read as a
zigzag with no line to compare them along; rotated 90° they fit inside a
gene-width ribbon and sit at one height. `partial` is appended to the same
string rather than getting a second row of its own.

**This is `plot_arm_schematic()`, which the zoom figure shares**, so the owl and
house finch zoom panels lost the same two things. That is deliberate — the two
supplementary figures go to the same reader and should not differ in which
decorations they carry — but it does mean the previously approved owl zoom has
changed. Together with the arm-coordinate labels in the bases panel, three
things moved in that figure this round: no coordinate ticks along the arms, no
strand key, and both ends of each coordinate range printed in the bases panel.

### Panel B's proportions

Everything in `plot_arm_schematic()` is in arbitrary y units and the panel
rescales to whatever `ylim` works out to, so **only the ratios matter** —
enlarging the gene boxes on their own just gets swallowed by the rescale. To
fill a tall panel that was about a third white, three things moved together:
the arms apart (`yA` 1.0 → 1.15, which widens the band the ribbons and their
vertical identities live in), the bars and boxes up (`hh` 0.085 → 0.10, `gh`
0.17 → 0.20), and the padding down (`lab_off` 0.45 → 0.38, the top pad in
`coord_cartesian` 0.27 → 0.15, the floor's slack 0.22 → 0.13). The text sizes
are absolute, not y units, so they were raised separately: gene signs 3.1 →
3.5, position labels 2.3 → 2.7, ribbon identities 2.2 → 2.5, arm labels 2.6 →
3.0.

### Why panel D is `free()`d

Patchwork aligns **panel regions** across a `design` grid, not plot edges. D
spans every column of `row3`, so its left edge was pulled in to meet panel A's
panel — that is, to the right of A's y axis *and* its colour bar, about an
inch and a half of blank page before the first base, and it grew every time
the legend did. `patchwork::free(zw, type = "panel", side = "l")` releases D
from that alignment. It has no axis of its own (`theme_void`), so the
alignment was buying nothing. Freeing the left is what let `HAIRPIN_ZOOM_BP`
go back up to 125 at the larger letter size.

### Arranging the four panels

`HAIRPIN_LAYOUT` picks the arrangement. The base-by-base panel keeps the full
page width in all of them — its letters are a fixed size, so narrowing it means
printing fewer bases, not smaller ones — and only the three panels above it
move:

| `HAIRPIN_LAYOUT` | Top block | Trade-off |
| --- | --- | --- |
| `row3` | A \| B \| C across | the default; B is wide but short. Columns 15 / 17 / 8 of 40 |
| `rightcol` | A on the left, B over C on the right | B gets height, A stays large |
| `bleft` | B on the left, A over C on the right | B gets the most room of any layout; A shrinks to a thumbnail |
| `stack` | A \| B across, C on a row of its own | C full width, so its three distributions are far apart |

Each is a patchwork **`design` grid**, not nested `+` and `/` expressions.
Patchwork *flattens* a patchwork used as the left operand instead of nesting
it, so `(A + B + plot_layout(widths = ...)) / C` dies with "need 4 panels, but
together `nrow` and `ncol` only provide 2". A design string has no such trap
and the column counts read as the relative widths directly.

**Tags follow the order the plots are passed, not the order they appear on the
page.** `wrap_plots(A = dp, B = vg, C = hp, D = zw)` always tags the dot plot
"A", so in `bleft`, where the dot plot sits on the right, the page reads B then
A. Re-order the arguments if that layout is chosen — and then renumber the
panels in the legend draft.

`PANEL_TITLES` is `FALSE`: the panels carry a tag and nothing else, and the
figure legend says what each one is. `TRUE` puts the titles back for working on
screen. Note that the dot plot's title is the only place the species and window
size were written, so with titles off the legend has to carry them.
