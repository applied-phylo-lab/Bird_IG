# archive/figures_v1_v2/

**Shelved 2026-12-14.** The rendered manuscript figure sets for dataset versions
**v1** and **v2**, moved here when `figures/` was trimmed to the sets the paper
actually ships: `figures/manuscript_december/` (the revision) and
`figures/manuscript_Sept/` (kept so the two can be compared).

| | tree | table | species in phylolm | files |
|---|---|---|---|---|
| `v1/` | `vgp_birds.nwk` — 122 tips | `IGH_VGP_table.tsv` — 128 rows | 116 | 20 |
| `v2/` | `vgp_birds_v2.nwk` — 137 tips | `IGH_VGP_table_v2.tsv` — 127 rows | 123 | 33 |

v1 is the set the manuscript was submitted against. v2 is **not** a newer tree —
it is the same ROADIES v1.1.4 source pruned again, later, against a
`summary_features.csv` that by then held more haplotypes, so 15 more tips
survived the prune. Topology and branch lengths are identical on the 122 tips
the two share. See the Figures section of the top-level `README.md`.

Every v1 filename also exists in `v2/`, so v1 is a strict subset by name.

## Why these and not `manuscript_december/`

`figures/manuscript_december/` is the **same v2 dataset re-rendered on the
de-mirrored V gene calls** (`DEMIRRORED <- TRUE` in `plots/_dataset.R`). Filenames
match `v2/` one for one, which is what made the two folders diff directly — that
diff is the evidence for what de-mirroring changed, and it is the reason `v2/` was
archived rather than deleted.

Seven files have no counterpart in `manuscript_december/`, all of them variants
the December run did not re-render:

```
Figure1C.svg                            the plain Figure 1C, no covariates
Figure1C_cov-locus_frac_main.svg        the covariate-adjusted variant
mindir_tree_current_weighted.svg        the mirrored-calls butterfly
mindir_tree_demirrored_weighted.svg     superseded by mindir_tree_legacy_demirrored_weighted.svg
fig1f_covariate_check_coefficients.svg  }
fig1f_covariate_check_models.tsv        } the non-`completeloci` fig1f trio
fig1f_covariate_check.txt               }
```

Going the other way, `manuscript_december/` adds `species_tree_{informal,taxonomic}.svg`
and the `extended_figures/` subfolder, neither of which existed when v2 was rendered.

## Regenerating either set

Nothing here is a hand-exported file — all of it comes out of
`plots/manuscript/`. Set the two switches at the top of `plots/_dataset.R`:

```r
DATASET    <- "v1"     # or "v2"
DEMIRRORED <- FALSE    # TRUE is the December set
```

then run the six scripts. Figures land in `figures/{DATASET}/` by default, so a
v2 run **recreates a top-level `figures/v2/`** rather than writing in here; send
it somewhere else with `BIRD_IG_FIG_SUBDIR` if that matters:

```bash
BIRD_IG_FIG_SUBDIR=check Rscript plots/manuscript/figure_1c.R
```

v1 reference copies and the full explanation of the v1/v2 split are also in
`{INPUT_DIR}/frozen_v1_manuscript/`.

> **Caveat.** Several scripts hardcode the v1 tree and table and do not follow
> `DATASET` at all — `plots/phylolm_tree.R`, `plots/contig_length_vs_inversions.R`,
> `plots/supp_inversions_vgenes.R`, `plots/d_inversion_analysis.R`,
> `plots/overview_features_plots.R`, `plots/inversion_stats_overview.R`,
> `paralogs/paralog_fraction_plot.R`. The top-level `README.md` keeps that list.
