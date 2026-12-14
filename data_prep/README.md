# data_prep/

Stage 1: the index and lookup tables everything else is built from. These run by
hand, before the Snakemake workflow — `summary_features.csv` is read at parse time
to build the wildcard lists, so it must exist first.

| Script | Writes | Notes |
|--------|--------|-------|
| `create_summary_tables_clean.R` | `summary_features.csv`, `IGH_filtered_table.tsv`, `filtered_table.tsv` | The workflow's index, from Daniel's `ig_contig_list.csv`. Filters to IGH/IGL (that file also carries TRA/TRB/TRD/TRG) and applies `config/excluded_haplotypes.csv`. `--demirrored` adds `NumV_demirrored` beside `NumV`. |
| `build_vgp_tables.R` | `IGH_VGP_table.tsv`, `IGH_table.tsv`, `vgp_birds.nwk` | Resolves each haplotype to a scientific name, prunes the VGP tree to the species present. `--suffix _v2` builds the updated dataset alongside the frozen v1; `--numv-col NumV_demirrored` builds it on the de-mirrored counts. |
| `build_iroki_annotation.R` | `iroki_annotation.tsv`, `annotation_iroki_strand.tsv` | Bar heights for the iroki tree annotation; the six-bar version is what `figure_1c.R` reads. `--numv-col NumV_demirrored` also switches the strand bar to the de-mirrored gene files; `--inversions PATH` reads a different `inversion_stats.tsv`, e.g. the de-mirrored twin. |
| `filter_genes.py` | `combined_genes_{IGH,IGL}_clean.txt` per haplotype | Length and composition filtering. Takes `--order/--species/--haplotype` so the workflow can drive one haplotype at a time. |
| `match_names_VGP.R` | `all_species_stats_pruned_12052025.csv` | Builds `Figure1AB.R`'s input. Operates on `/local/storage/kav67/IG_annotation_VGP2026/`, a different project directory. |

Typical order:

```bash
conda activate bird_ig
Rscript data_prep/create_summary_tables_clean.R -i $INPUT_DIR \
    --exclude config/excluded_haplotypes.csv
Rscript data_prep/build_vgp_tables.R      -i $INPUT_DIR              # v1
Rscript data_prep/build_vgp_tables.R      -i $INPUT_DIR --suffix _v2 # v2
Rscript data_prep/build_iroki_annotation.R -i $INPUT_DIR
```

## The de-mirrored dataset

The IGH V caller writes nearly every gene twice, once per strand, so `NumV` is
roughly double the real count — and unevenly so, kept fraction 0.07–0.80 per
haplotype. `--demirrored` adds a `NumV_demirrored` column from
`strand_mirroring_all.tsv`; the other two scripts take `--numv-col` to use it.

```bash
Rscript data_prep/create_summary_tables_clean.R -i $INPUT_DIR \
    --exclude config/excluded_haplotypes.csv --demirrored
Rscript data_prep/build_vgp_tables.R -i $INPUT_DIR \
    --suffix _v2_demirrored --numv-col NumV_demirrored
Rscript data_prep/build_iroki_annotation.R -i $INPUT_DIR \
    --suffix _v2_demirrored --numv-col NumV_demirrored
```

**`NumV` is never overwritten.** `workflow/rules/align.smk` builds the locus FASTA
path out of it (`{locus}_{contig}_{numv}Vs.fasta`, named by the upstream
extraction), so rewriting it in place makes every stage-2 job lose its input and
the workflow die on a missing file. `NumV_demirrored` sits beside it, and
`IGH_filtered_table.tsv` — the workflow index — still filters on the raw count.

The de-mirrored tables get their own `--suffix` because dropping the duplicates
pushes two species (*Melopsittacus undulatus*, *Lathamus discolor*) below the
`NumV > 2` cut: 125 species instead of 127. `--numv-col` also switches
`build_iroki_annotation.R`'s %-on-+-strand bar to the de-mirrored gene files,
since counting both halves of every mirrored pair forces that bar to 50%.

See [docs/demirrored_reproduction.md](../docs/demirrored_reproduction.md).

`build_vgp_tables.R` defaults to primaries only with `NumV > 2`: the tree needs
exactly one haplotype per species. Both filters are flags
(`--all-haplotypes`, `--min-numv`) — in the old `overview_features.R` the first
had been commented out and the second came from silently reading a different
input, which is how the two dataset versions drifted apart.
