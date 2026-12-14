# dotplots/

PatchWorkPlot triangle dot plots: every haplotype in a group aligned against every
other, with gene positions overlaid.

| Script | What it does | In the workflow? |
|--------|-------------|------------------|
| `make_config_strand.py` | Builds the config PatchWorkPlot consumes — one row per sample giving its locus FASTA, gene BED and display orientation, taking the highest-NumV contig where a haplotype has several, or every contig with `--within-species`. Drives the per-order plots, the Figure 1C panel and the within-species panels. | yes — `dotplot_config`, `fig1c_config` (`--within-species` is run by hand) |
| `check_panel_orientation.py` | Audits an existing config: says which samples a panel draws the wrong way up, from the single-copy flanks of each locus rather than from the V array. Read-only. | no — run by hand |

```bash
# all orders x both loci
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 20 -- dotplots
# just the Figure 1C panel (5 hand-picked species, config/config.yaml: fig1c_samples)
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 8  -- fig1c
```

## De-mirrored gene tracks

Two BEDs exist per contig: `{Contig}_{Locus}.bed` with every gene black, and
`{Contig}_{Locus}_strand.bed` with the minus strand grey. Both have a
`_demirrored` twin built by `self_alignment_bed.py --demirrored` (see
`alignment/README.md`).

**Use the de-mirrored ones.** Without them the IGH caller's strand mirroring puts
every gene in the track twice, so the black version double-draws and the strand
version fills the margin with overlapping black/grey pairs.

`make_config_strand.py` flags:

| Flag | |
|---|---|
| `--demirrored` | use the `*_demirrored.bed` twins |
| `--black` | annotate with `{Contig}_{Locus}.bed` (all black) instead of the strand-coloured BED |
| `--orient-by-genes` | fill `Strand` from the majority V strand, so every locus is drawn the same way up — **useless on IGH**, where the V genes sit ~50:50 on the two strands even de-mirrored |
| `--haplotype` | pin a hand-picked panel; the order given is the order written |
| `--label HAP=Text` | override a generated label |
| `--within-species` | one config per `Order/Species`, one row per haplotype × contig (see below) |
| `--config-name` | output filename, `{locus}` substituted, so a re-run lands beside the originals |

`-s` also accepts a `.tsv`, so the within-species panels can be driven from
their own haplotype table instead of `summary_features.csv`.

### Orientation

`--orient-by-genes` is for **IGL only**. De-mirrored IGL is near-unanimous within
a locus — four of the five Figure 1C species are 100% one way — but the
assemblies disagree on *which* way, so without it PatchWorkPlot infers
orientation from the alignments and some loci come out mirrored. De-mirrored IGH
is genuinely close to 50:50, so the same rule there would just follow noise;
`FIG1C_ORIENT` in `rules/dotplots.smk` leaves IGH blank for that reason.

One constraint worth knowing: **PatchWorkPlot pins its first sample to `+` and
ignores that sample's `Strand`.** So the first row of the config has to be a
sample whose genes already sit on `+`, or the panel everything else is oriented
against is itself the wrong way up. House Finch IGL is 23/23 `+`, so it leads
`fig1c_samples`. Both `--haplotype` and `fig1c_samples` write rows in the order
given, which is what makes that controllable.

### Figure 1C

Built for both loci, with its own `--min-len` (`fig1c_args` in
`config/config.yaml`). These are cross-order comparisons and the per-order
`--min-len 15000` leaves almost nothing to see; the published panel is **1500**.

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 8 -- fig1c
```

→ `patchworkplot/plots_fig1c/` (IGH) and `patchworkplot/plots_fig1c_IGL/` (IGL).

## Within-species panels

The per-order plots take one contig per haplotype. The within-species plots —
one panel set per species, under `/local/storage/kav67/within_species_updated/`
rather than `INPUT_DIR` — take **every** contig, because a locus split across
contigs is part of what is being compared. `--within-species` writes those:
a config per `Order/Species`, `SampleID` `{Haplotype}.{Contig}`, `Label`
`{Haplotype}`. It supersedes `archive/within_species_patchworkplot/`.

```bash
python dotplots/make_config_strand.py -i $INPUT_DIR \
    -s /local/storage/kav67/within_species_updated/IGH_table.tsv \
    -o /local/storage/kav67/within_species_updated \
    --species House_Finch Florida_scrub_jay ... \
    --locus IGH --demirrored --within-species --config-name config_demirrored.csv
```

**The `config.csv` on disk is authoritative for a published panel, not the
index.** These panels are curated: `Tawny_bellied_seedeater` has three samples
where `IGH_table.tsv` has four, `Woodhouse_scrub_jay` thirteen where the table
has eighteen, and four species carry hand-set `Strand` values that no rule
reproduces. Regenerating from the table therefore changes panel membership and
drops the orientations. Check against `alignment_stats.csv`'s `Label1`/`Label2`
(it matches `config.csv` for all nine species) before trusting a regenerated
config, and to re-render an existing panel with a new gene track, copy its
config and swap only the `Annotation` column.

The Red-winged blackbird keeps its two loci in separate configs
(`config_IGH.csv`, `config_IGL.csv`) rather than one `config.csv`, so its
de-mirrored IGH rebuild is `config_IGH_demirrored.csv` →
`patchworkplot_IGH_demirrored/`. Its de-mirrored BEDs had to be built from
`IGH_table_RedWinged_Blackbird.tsv`, because `summary_features.csv` carries only
one of its four IGH contigs.

These panels use the **all-genes-black** BED (`--black`), like Figure 1C. The
strand-coloured track draws the minus strand grey, which on a within-species
panel reads as missing genes rather than as orientation — and orientation is
not what the comparison is showing.

### Row order is a flag

PatchWorkPlot sorts samples by locus length, longest first, unless told
otherwise: `--shortest-top` reverses it, `--config-order` keeps the config's own
order. The published panels disagree on which, and the config does not record
it — `--config-order` for Chestnut, Dark-throated, Woodhouse and the Red-winged
blackbird, `--shortest-top` for Florida and Island scrub jay and Marsh, the
default for House Finch, Ibera and Tawny. Read a panel's order off its
`alignment_stats.csv`, where `Idx1`/`Idx2` are the positions after the sort,
and pass the flag that reproduces it.

### Recovering a panel's `--min-len`

`alignment_stats.csv` holds exactly the off-diagonal blocks with
`length1 >= min_align_len and length2 >= min_align_len`; `--min-pi` only sets
the colour scale and drops nothing. So the row count solves for the threshold a
published panel was drawn at — count the blocks in its `pairwise_alignments/`
at each candidate and take the one that reproduces it. Worth doing before a
re-render, because the panels do not agree:

| panels | `--min-len` |
|---|---|
| within-species IGH, all but one | 15000 |
| within-species IGH, Woodhouse_scrub_jay | 10000 |
| within-species IGL, as published | 5000 |
| within-species IGL, Woodhouse_scrub_jay | 10000 |
| within-species IGL, RedWinged_Blackbird rebuild | 10000 |
| PatchWorkPlot's own default | 5000 |

It also feeds the strand heuristic, which reads the same filtered blocks, so
`check_panel_orientation.py` takes a matching `--min-len`.

### Orientation is not something to leave to PatchWorkPlot on IGH

`Strand` only changes how a locus is drawn; the alignments are computed on the
FASTA as it is and redirected at plot time, so changing it costs nothing but a
re-render. Left blank, PatchWorkPlot picks a value by majority strand over the
15 longest blocks against the first config row. On IGH the V array is a large
inverted duplication, so those blocks come in both orientations in near-equal
mass and the answer is close to arbitrary — it had two of the four Red-winged
blackbird haplotypes the wrong way round, and the audit finds more elsewhere.

The ~8–10 kb left outside the first and last V gene by the locus extraction is
single copy, and that is what to use: if the reference's left flank lands at the
far end of another locus, that locus is reversed.

```bash
python dotplots/check_panel_orientation.py \
    -i $WS/RedWinged_Blackbird/config_IGH_demirrored.csv \
    -a $WS/RedWinged_Blackbird/patchworkplot_IGH_demirrored/pairwise_alignments
```

It reports and exits 1 if anything is mis-oriented; it never rewrites the
config. Where it has no anchor it says so and claims nothing. `Strand` is best
written out explicitly for every row of a panel that matters, so a re-render
cannot quietly pick differently. See `docs/demirrored_reproduction.md` for the
audit of all eleven within-species panels.

### Alignments are reusable

De-mirroring changes the annotation, never the sequence, so every
`pairwise_alignments/*.tsv` already on disk is still valid — verified
byte-identical against a fresh `lastz` run. PatchWorkPlot skips any alignment
whose file already exists (`py/data_utils.py:184`), so seeding a new output
directory from an old one turns a ~16 h re-run into minutes. Three naming
conventions hold the same LASTZ output:

| Where | Naming |
|---|---|
| current PatchWorkPlot | `pair_{A}_{B}.tsv`, `self_{A}.tsv` |
| older runs (Island scrub jay) | `pair_{i}-{A}_{j}-{B}.tsv` — config index prefixed |
| `Songbirds/pairwise_alignments/` | `{A}_vs_{B}.txt`, `.` between haplotype and contig replaced by `_` |

Reuse the legacy stash in the **forward** orientation only; a `{B}_vs_{A}` file
is not a column swap away from `pair_{A}_{B}` (`strand1` and `start2+/end2+`
would both need reinterpreting), so recompute those instead.

PatchWorkPlot itself is not on `$PATH`; `config/config.yaml` points at the
checkout (`patchworkplot:`). Its `pairwise_alignments/` output is what a rewrite
of the shared-inversion analysis should read — see
`inversions/shared_inversions_counts.py`.
