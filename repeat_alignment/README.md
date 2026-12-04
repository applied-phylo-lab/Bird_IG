# repeat_alignment

The dot plots show an inverted repeat as a line. A reviewer asked, reasonably,
how similar the two arms of such a repeat actually are and how many V elements
sit inside each one — neither of which a line answers. These two scripts answer
both by showing the bases.

| Script | What it does |
| --- | --- |
| `extract_repeat_alignment.py` | Pulls one inverted repeat's two arms out of a locus, reverse complements arm B, aligns the arms with Clustal Omega, matches each arm-A V gene to its best arm-B partner, and writes the alignments plus tidy per-column tables |
| `plot_repeat_alignment.R` | Draws the three panels: a map of the repeat with every V gene labelled, the whole arm alignment base by base, and the paired V genes |

Nothing here is in the Snakemake workflow. It is a per-figure tool, run by hand
for the repeats you want to show, like `sex_check/` and `read_support/`.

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
| `summary.tsv` | the numbers for the figure legend |
| `candidates.tsv` | every repeat that passed the filters, with `--auto` or `--list` |

Figures land in `figures/repeat_alignment/`.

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
| arm alignment | 2,593 columns, 83.7% identical | 8,306 columns, 77.1% identical |
| best V pairs | 97.3%, 97.0% | three at **100.0%**, then 99.6%, 98.9% |

The house finch repeat is the one to print whole — two pages at 60 columns. The
owl repeat is four pages, so its V-pair panel carries the point instead: three
of its V genes are *identical* between the arms over 288–300 nt, which is what
inversion-mediated duplication looks like at the sequence level.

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
