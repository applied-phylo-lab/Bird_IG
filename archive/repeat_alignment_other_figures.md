# The repeat_alignment figures that were dropped

**Shelved 2026-12-08.** The reviewer response now shows **one** figure from
`repeat_alignment/`: the four-panel fold-back figure for the black-capped
chickadee, `figures/manuscript_december/bPoeAtr1_alt_IGH_chickhp_hairpin.{png,svg}`.
Everything else that script used to write was deleted from `figures/`.

Nothing was lost. The code is unchanged — `DRAW` at the top of
`repeat_alignment/plot_repeat_alignment.R` still lists every panel type — and
the per-haplotype tables the figures are drawn from are still under
`INPUT_DIR/{Order}/{Species}/{Hap}/repeat_alignment/`, so any of these is two
commands away. The deleted files are also in git history; `git log --
figures/repeat_alignment/` finds them.

> **Note for whoever revisits this.** `repeat_alignment/README.md` used to say
> "the tawny owl is the manuscript figure" about the three-panel `zoom`. That
> is no longer true — the chickadee fold-back figure is the one being shown.
> Read that section as history.

## What was deleted

| Sample | Label | Figures |
| --- | --- | --- |
| Tawny owl `bStrAlu1_pri` IGH | `owl` | `zoom`, `map`, `arms` (4 pages), `vpairs` |
| House finch `bHaeMex1.pri` IGH, separated repeat | `hf` | `zoom`, `map`, `arms` (2 pages), `vpairs` |
| House finch `bHaeMex1.pri` IGH, fold-back | `hfhp` | `hairpin`, `zoom`, `map`, `arms` (2 pages), `vpairs` |
| Chickadee `bPoeAtr1_alt` IGH | `chickhp` | `zoom`, `map`, `arms` (3 pages), `vpairs` — the `hairpin` from this sample is the one that was kept |

`bGalGal1_pri_IGH_demirroring_example.{png,svg}` is **not** part of this and was
kept: it is the de-mirroring figure, a separate deliverable with its own script
(`repeat_alignment/plot_demirroring_example.R`).

## How to rebuild any of them

Stage 1, the tables (once per repeat; they are probably still on disk):

```bash
conda activate snakemake
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Owls --species Tawny_Owl --haplotype bStrAlu1_pri --locus IGH \
  --arms 10497-18673,23140-30905 --label owl \
  --zoom-width 80 --zoom-min-ungapped 1.0 --min-pair-identity 95
```

```bash
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Songbirds --species House_Finch --haplotype bHaeMex1.pri --locus IGH \
  --arms 61434-63850,68352-70943 --label hf \
  --zoom-width 80 --zoom-min-ungapped 1.0 --min-pair-identity 95
```

```bash
python repeat_alignment/extract_repeat_alignment.py \
  -i /local/storage/kav67/clean_birds \
  --order Songbirds --species BlackCapped_Chickadee \
  --haplotype bPoeAtr1_alt --locus IGH \
  --arms 45795-51044,51045-56293 --label chickhp --diagonal-halves \
  --zoom-width 150 --zoom-min-ungapped 1.0 --window 16000 --dot-minlen 500
```

The house finch fold-back (`hfhp`) was found the same way as `chickhp`, with
`--diagonal-halves` over that haplotype's own diagonal inversion; recover its
`--arms` from `{hap}/repeat_alignment/bHaeMex1.pri_IGH_hfhp_summary.tsv`
(`arm_a_start`/`arm_a_end`/`arm_b_start`/`arm_b_end`) rather than guessing.

Stage 2, the figures. Add the sample back to `SAMPLES` at the top of
`repeat_alignment/plot_repeat_alignment.R`, put the panel types back in `DRAW`,
and run:

```bash
conda activate bird_ig && Rscript repeat_alignment/plot_repeat_alignment.R
```

## Settings these figures were drawn with

These are the values at the time they were deleted. Several were tuned for the
fold-back figure afterwards and would need changing back for the `zoom` figure
to look as it did:

| Setting | Then | Note |
| --- | --- | --- |
| `PANEL_TITLES` | did not exist; titles always on | now `FALSE` — the `zoom` panels were drawn with their titles |
| `SHOW_ARM_TICKS` | did not exist; ticks always on | now `FALSE` — `zoom` panel B had locus coordinates along each arm |
| `SHOW_STRAND_KEY` | did not exist; key always on | now `FALSE` — `zoom` panel B had `+ / − = strand in the assembly` |
| arm coordinate labels | one coordinate per row | now both ends plus `rev. comp.`, and no direction arrow in either panel B or panel D |
| panel B arm labels | `arm A  45,795–51,044  →`, left-aligned | now just `arm A` / `arm B – rev. comp.`, centred over each bar |
| panel B identity labels | horizontal, alternating above and below the midline | now vertical inside each ribbon, all at one height |
| `ZOOM_LAYOUT` | `"stacked"` | A square at the left, B over C at the right |
| `ZOOM_WIDTH_IN` / `ZOOM_HEIGHT_IN` | 14.72 × 7.4 in | `ZOOM_PNG_PX` 1472 |
| `HAIRPIN_COLS` (panel C) | `#a6cee3` / `#1f78b4` / `#999999`, matching `plots/manuscript/hairpin_identity.R` | briefly the two ends of panel B's ribbon scale; now `#A7BCCF` / `#6E8CA6` / `#E2E2E2`, deliberately off the identity ramp — and `hairpin_identity.R` was moved onto the same three |
| panel C label | `MiddleIdentity15bp` as "Hairpin Spacer 15bp" | "center 15 bp", in both this figure and `hairpin_identity.R` |
| output folder | `FIG_DIR` for every panel type | the fold-back figure goes to `HAIRPIN_FIG_DIR`, `figures/manuscript_december/` itself |
| dot plot colour bar | vertical, to the right of the plot, title above | now vertical on the LEFT with the title rotated up the bar |
| panel B proportions | `yA` 1.0, `hh` 0.085, `gh` 0.17, `lab_off` 0.45 | arms further apart and everything drawn larger: `yA` 1.15, `hh` 0.10, `gh` 0.20, `lab_off` 0.38, with the text sizes raised to match |
| `HAIRPIN_ZOOM_BP` | 150 (untrimmed) | 125, with `HAIRPIN_ZOOM_TEXT` 1.22 on panel D's letters |
| panel D width | aligned to the grid, so it started level with panel A's panel | `patchwork::free(type = "panel", side = "l")`, so it runs the full page width |

Set the three flags `TRUE` to get the old look back.

## Why the owl figure was built at all

A reviewer asked how similar the two arms of an inverted repeat really are and
how many V elements sit in each — neither of which a dot plot line answers. The
owl `zoom` answered it base by base: all eight of its V gene positions pair
across the repeat in exact mirror order (A1/B8 … A8/B1) at 88.9–100% identity,
two of them identical over 300 and 396 columns. The house finch was the
counter-example: 91.4% identical in sequence and still carrying different V
genes on its two arms. If that question comes back, those two figures are the
answer and this file is how to get them.
