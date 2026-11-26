# annotation_tables/

Scripts that produce the final, publication-facing annotation tables — the ones
that get shared or submitted, as opposed to the intermediate per-haplotype files
the analysis pipeline works from.

| Script | What it does |
|--------|-------------|
| `assign_haplotype_source.py` | Classifies each haplotype's provenance (VGP / CCGP / pangenome project / unpublished) and haplotype type (Maternal/Paternal, Hap1/Hap2, Primary/Alternate, ...) by querying the NCBI Datasets API for the assembly's BioProject lineage, cross-referenced against the VGP master sheet. Writes `{INPUT_DIR}/haplotype_sources.csv` and caches raw NCBI responses in `ncbi_bioproject_cache.json`. |
| `build_summary_tables.py` | Combines `summary_features.csv`, `gene_list.csv`, `inversion_stats.tsv`, `palindromes.tsv`, `bird_d_genes.csv` and `haplotype_sources.csv` into `{INPUT_DIR}/summary_tables/`: `main_table`, `species_summary`, `v_gene_table`, `d_gene_table`, each also in a `_published` variant, plus a generated README documenting every column. |

Run in order — `build_summary_tables.py` needs `haplotype_sources.csv`:

```bash
conda activate snakemake
python annotation_tables/assign_haplotype_source.py $INPUT_DIR   # hits the NCBI API
python annotation_tables/build_summary_tables.py   $INPUT_DIR
```

## Inputs from elsewhere

- `species_traits_avonet.csv`, from `archive/trait_analyses/fetch_avonet_traits.py` — used
  **only** as a LatinName lookup, not for the traits.
- `IGH_VGP_table.tsv`, from `data_prep/build_vgp_tables.R` — LatinName lookup.
- `gene_list.csv` and `bird_d_genes.csv`, from Daniel's upstream pipeline
  (`daniel_bird_scripts/`, read-only).

## In the workflow

Both are stage 7, in `workflow/rules/tables.smk`. Not a default target — ask for
them by name:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml -- tables
```

The point of wiring them up was declaring what they read, so the DAG can tell
when a table has gone stale. That was the gap that let `D_inversions.tsv` sit
three months out of date behind a refreshed `IGHD.csv`.

`haplotype_sources` is a `localrule` with retries: it hits the NCBI API, so it
stays off the cluster.

## The NumD columns are blank

`D_inversions.tsv` was retired to `{INPUT_DIR}/old_unused/` — the upstream
`IGHD.csv` files became a threshold-swept candidate list, so the unfiltered
counts stopped being meaningful. `build_summary_tables.py` leaves `NumD`,
`NumD_on_inv` and `FracD_on_inv` empty rather than failing. Revive by agreeing a
calling threshold and running `snakemake ... -- d_genes` first.

## Exclusions apply to every table

`v_gene_table` and `d_gene_table` used to come straight from `gene_list.csv` /
`bird_d_genes.csv` without consulting the index, so `main_table` honoured
`config/excluded_haplotypes.csv` while they did not — 880 V genes and 103 D genes
for assemblies not in the analysis. Both now filter to haplotypes present in
`summary_features.csv` and report what they skipped.
