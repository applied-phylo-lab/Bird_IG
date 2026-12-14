# annotation_tables/

Scripts that produce the final, publication-facing annotation tables — the ones
that get shared or submitted, as opposed to the intermediate per-haplotype files
the analysis pipeline works from.

| Script | What it does |
|--------|-------------|
| `assign_haplotype_source.py` | Classifies each haplotype's provenance (VGP / CCGP / pangenome project / unpublished) and haplotype type (Maternal/Paternal, Hap1/Hap2, Primary/Alternate, ...) by querying the NCBI Datasets API for the assembly's BioProject lineage, cross-referenced against the VGP master sheet. Writes `{INPUT_DIR}/haplotype_sources.csv` and caches raw NCBI responses in `ncbi_bioproject_cache.json`. |
| `build_summary_tables.py` | Combines `summary_features.csv`, a de-mirrored V gene list, `inversion_stats.tsv`, `palindromes.tsv`, `bird_d_genes.csv` and `haplotype_sources.csv` into `{INPUT_DIR}/summary_tables/`: `main_table`, `species_summary`, `source_summary`, `v_gene_table`, `d_gene_table`, each also in a `_published` variant, plus a generated README documenting every column. |

Run in order — `build_summary_tables.py` needs `haplotype_sources.csv`:

```bash
conda activate snakemake
python annotation_tables/assign_haplotype_source.py $INPUT_DIR   # hits the NCBI API
python annotation_tables/build_summary_tables.py   $INPUT_DIR \
    --genes     $INPUT_DIR/strand_mirroring_h3n7_tables_genes.csv \
                $INPUT_DIR/strand_mirroring_all_tables_genes.csv \
    --genes-raw $INPUT_DIR/gene_list-igl_h3_n7.csv \
                $INPUT_DIR/gene_list.csv
```

## One dataset for every table

All five tables are built on the same species set, so a count taken from one
agrees with a count taken from another. It is defined by
`{INPUT_DIR}/species_annotation_summary.tsv` (`--species-set`) plus the
de-mirrored analysis filters:

- **VGP** — only the taxa that survive the de-mirrored `NumV > 2` cut *and* are
  a tip of the tree: **121**, down from the file's 123, because de-mirroring
  pushed *Melopsittacus undulatus* (Budgerigar) and *Lathamus discolor* (Swift
  Parrot) below the cut.
- **CCGP and both pangenome projects** — in full. They are not used in
  tree-based analyses, and most of them are not in the VGP table at all, so the
  VGP filters do not apply to them.

| Group | tree analyses | taxa | haplotypes | IGH on chr | IGL on chr |
|---|---|---|---|---|---|
| VGP | yes | 121 | 252 | 60 (49.6%) | 118 (97.5%) |
| CCGP | no | 17 | 34 | 0 | 0 |
| seedeater_pangenome | no | 7 | 32 | 0 | 0 |
| jay_pangenome | no | 4 | 44 | 0 | 0 |
| **total (distinct)** | | **147** | **362** | **60 (40.3%)** | **118 (79.2%)** |

149 rows but **147 distinct taxa**: *Melospiza melodia* and *Aquila chrysaetos*
each have a VGP and a CCGP assembly and appear under both groups, in separate
species directories. That is why the taxa column does not sum down the page.

**Tree-based analyses are VGP only** (`UsedInTreeAnalyses`). The two CCGP taxa
that are on the tree are those same duplicates, already counted under VGP, and
the pangenome projects are many haplotypes of few species, which would weight
a phylogenetic fit badly. Everything that is not tree-based uses all four
groups.

This drops 22 of the 171 species in `summary_features.csv`: the 20 never in the
species file (the Darwin's finches, `IMGT_Chicken`, Barn Swallow, Downy
Woodpecker among them) plus the two parrots above. `main_table.csv` goes from
755 rows to **692**, `species_summary.csv` to **149**, `v_gene_table.csv` to
**32,822**, `d_gene_table.csv` to **13,192**.

`--all-species` restores the old behaviour of building on everything in
`summary_features.csv`.

**The `Group` column is the definition to use for "VGP": it takes in DToL and
the other single-reference consortia.** Do not re-derive a grouping from
`haplotype_sources.csv` — that classifies by NCBI BioProject and gives a finer,
disagreeing answer (VGP 73, DToL 35, ...).

### Chromosome placement

`IGH_OnChromosome` / `IGL_OnChromosome` count the taxa whose representative
haplotype has that locus on a named chromosome. **IGH 40.3% overall, IGL
79.2%** — but every placement is in VGP (IGH 49.6%, IGL 97.5%), and CCGP and
both pangenomes are at zero for both loci. That is a property of those
assemblies, not of the loci. IGH placement is a strict subset of IGL placement:
no taxon has IGH on a chromosome without IGL. The values agree with
`ig_chromosome_assignment.tsv`, built independently from the assembly FASTA
headers, on every haplotype × locus checked.

### The `_published` variants are now redundant

Every `*_published.csv` is byte-identical to its plain counterpart: the only
unpublished assemblies were the Darwin's finches, and the dataset above already
excludes them. They are still written so that nothing downstream breaks.

## The V gene columns are de-mirrored

Without `--genes` the script counts `gene_list.csv` rows, and the caller writes
nearly every IGH V gene **twice**, once per strand -- so `NumV` and
`v_gene_table.csv` roughly double IGH. The de-mirrored list is built by
`repeat_alignment/scan_strand_mirroring.py`, with a different policy per locus:

```bash
for src in gene_list-igl_h3_n7 gene_list; do
  python repeat_alignment/scan_strand_mirroring.py -i $INPUT_DIR \
    -g $INPUT_DIR/$src.csv --locus all --all-sources \
    --write-genes --undecided drop,IGL=one \
    -o $INPUT_DIR/strand_mirroring_${src/gene_list-igl_h3_n7/h3n7}_tables.tsv -c 12
done
```

`--undecided drop,IGL=one` is the point: IGH drops the positions no motif could
decide (they are mirroring wreckage, and this makes IGH identical to what the
manuscript figures use), while IGL keeps them (they are mostly real genes that
an IGHV framework panel cannot score, and dropping them would cut a quarter of
IGL for a reason unrelated to mirroring). What it costs:

Measured over all 171 species, before the dataset restriction above:

| | NumV before | after | note |
|---|---|---|---|
| IGH | 37,442 | 19,235 | -48.6%, the mirror duplicates |
| IGL | 14,198 | 13,873 | -2.3%, the 1.8% mirroring and nothing else |

On the 147-taxon dataset the tables are actually built on, the totals are
**IGH 18,134** and **IGL 13,076**.

`--genes-raw` is only used to tell "no gene data for this haplotype" (blank)
apart from "genes were called and none survived de-mirroring" (0). Eight
haplotype x locus rows, all with one or two raw calls, are the second case.

**Two gene lists, in order of precedence.** The first is
`gene_list-igl_h3_n7.csv`, the lineage every manuscript figure reads, so IGL
`NumV_with_RSS` more than doubles against the old tables (2,049 -> 4,530):
that file's IGL RSS thresholds are the manuscript's. But it covers only 404
haplotypes against `gene_list.csv`'s 411, and one of the seven it misses --
`Songbirds/RedWinged_Blackbird/bAgePho0_pri` -- is in the analysis index. So
`gene_list.csv` follows as a fallback, consulted only for haplotype x locus
combinations the first list does not have; it never overrides one it does.
That restores the blackbird at 85 IGH and 22 IGL genes, which is exactly what
its own `combined_genes_{locus}_demirrored.txt` says, by a different route.

`v_gene_table.csv` gains a `StrandSource` column saying how each gene's strand
was decided. See `docs/demirrored_reproduction.md`.

## Inputs from elsewhere

- `species_traits_avonet.csv`, from `archive/trait_analyses/fetch_avonet_traits.py` — used
  **only** as a LatinName lookup, not for the traits.
- `IGH_VGP_table.tsv`, from `data_prep/build_vgp_tables.R` — LatinName lookup.
- `gene_list-igl_h3_n7.csv` and `bird_d_genes.csv`, from Daniel's upstream
  pipeline (`daniel_bird_scripts/`, read-only), the first by way of
  `scan_strand_mirroring.py` (above).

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
