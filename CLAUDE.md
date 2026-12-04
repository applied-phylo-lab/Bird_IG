# Bird_IG — project context

Comparative genomics of bird immunoglobulin loci (**IGH** and **IGL**) across VGP
assemblies: how inversions/palindromes shape V gene copy number and diversity, RSS
presence and orientation, D gene organisation, and how these traits map onto the bird
phylogeny. The output is a manuscript, so most endpoints are figures + statistics,
not software.

**Read `README.md` before answering questions about how a script fits in.** It covers
the pipeline stages, the repository layout, and the v1/v2 dataset split. `workflow/rules/*.smk`
and each script's `--help` are authoritative for arguments and exact inputs/outputs.

## Data lives outside the repo

Nothing but code is versioned. All data is under `INPUT_DIR`, normally
`/local/storage/kav67/clean_birds/`, organised as `{Order}/{Species}/{Haplotype}/`
(haplotypes are `*_pri` / `*_alt`). `docs/data_layout.md` lists the master tables and
per-haplotype files. Raw assemblies: `/local/storage/dhardesty/assemblies/`.

A haplotype's locus can be split across contigs, so one haplotype may have several
rows — aggregate accordingly. `NumV` is known to be inflated by non-Ig V calls; see
the caution in `README.md` before using it.

## Conventions

- **Python** = pipeline/compute (LASTZ self-alignments, inversion detection, tree
  building, RSS extraction). `argparse` with the shared flags `-i INPUT_DIR`,
  `-s summary_features.csv`, `-c cores`; parallelism via `multiprocessing`.
- **R** = statistics and figures, sourced interactively in RStudio. Style:
  `data.table`/`dplyr` + `ggplot2`, `ggsave` SVG. Figure scripts that touch the
  species tree `source("plots/_dataset.R")` for `TREE_FILE` / `VGP_TABLE` / `fig_path()`
  instead of hardcoding paths; other R scripts set `INPUT_DIR` near the top.
- **Any cross-species comparison must be phylogenetically corrected** (`phylolm` with
  the tree from `_dataset.R`); traits are heavily clade-clustered, so raw correlations
  across species are not usable. See `plots/phylolm_tree.R`.
- Conda: `snakemake` for Python, `bird_ig` for R. Activate explicitly — base has neither.
- External tools assumed on `$PATH`: `lastz`, `clustalo`, `iqtree2`, `mummer`,
  `RepeatMasker`, `minimap2`/`samtools` (sex check).
- `daniel_bird_scripts/` is collaborator code (Daniel Hardesty) — **read-only, never edit**.
- `archive/` is superseded or shelved work; nothing in the pipeline reads it.

## Working preferences

- Long-running jobs (LASTZ, IQ-TREE over all haplotypes) are expensive — check for
  existing output before re-running; most pipeline scripts already skip completed work.
- **Never create a near-duplicate script.** If a variant of an existing analysis is
  needed, add a flag/argument to the existing script instead. The several
  `shared_inversions*.py` variants are the mistake to avoid repeating.
- When adding a script, add a row to the table in its folder's `README.md`.
