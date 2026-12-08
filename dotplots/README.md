# dotplots/

PatchWorkPlot triangle dot plots: every haplotype in a group aligned against every
other, with gene positions overlaid.

| Script | What it does | In the workflow? |
|--------|-------------|------------------|
| `make_config_strand.py` | Builds the config PatchWorkPlot consumes — one row per sample giving its locus FASTA, gene BED and display orientation, taking the highest-NumV contig where a haplotype has several. Drives both the per-order plots and the Figure 1C panel. | yes — `dotplot_config`, `fig1c_config` |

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
| `--orient-by-genes` | fill `Strand` from the majority V strand, so every locus is drawn the same way up |
| `--haplotype` | pin a hand-picked panel; the order given is the order written |
| `--label HAP=Text` | override a generated label |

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

PatchWorkPlot itself is not on `$PATH`; `config/config.yaml` points at the
checkout (`patchworkplot:`). Its `pairwise_alignments/` output is what a rewrite
of the shared-inversion analysis should read — see
`inversions/shared_inversions_counts.py`.
