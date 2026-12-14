# inversions/

Everything derived from the self-alignments: inversion statistics, D genes on
inversions, and hairpin/palindrome structure.

| Script | What it does | In the workflow? |
|--------|-------------|------------------|
| `summarize_inversions.py` | Parses each `{Contig}_{Locus}.tsv`, calls inversions (`strand1 != strand2`), and writes `inversion_stats.tsv` (one row per haplotype × contig) and `inversion_details.tsv` (one row per inversion). `--demirrored` counts genes from `{Contig}_{Locus}_demirrored.bed` instead, so `total_genes` and `genes_on_inv` count each IGH V gene once rather than twice. | yes — `summarize_inversions` |
| `hairpin.py` | For each diagonal inversion, compares identity of the whole alignment against a window at its centre (the putative hairpin tip) and a random window of the same size. Writes `palindromes.tsv`. | yes — `hairpin` |
| `d_genes_on_inversions.py` | Fraction of IGH D genes falling inside an inverted region. Writes `D_inversions.tsv`. | rule exists, **not a default target** — see `{INPUT_DIR}/old_unused/README.md` for why the table was retired |
| `confirm_palindrome_positions.py` | **One-off check**, not part of the pipeline. Re-extracted candidate palindrome sequences and re-ran the alignment to confirm the positions `hairpin.py` reported were real. Kept next to `hairpin.py` because that is what it was checking. | no |
| `shared_inversions_counts.py` | Counts inversions in *pairwise* (cross-haplotype) alignments, binned by length and optionally identity. Replaces the former `shared_inversions_songbirds.py` / `_house_finch.py` / `_within_species.py` trio via `--mode`. Reads PatchWorkPlot's `pairwise_alignments/`. | no — nothing calls it yet |

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 20 -- inversions
```

`--min_len` defaults to 250 everywhere; that is the only threshold this project
uses.

## The gene columns counted mirrored until December 2026

`inversion_stats.tsv` as shipped counts genes from `{Contig}_{Locus}.bed`, which
the IGH caller fills with nearly every V gene twice, once per strand. So its
`total_genes` is about double the real gene count (37,054 against 19,674 over
the 415 contigs) and `genes_on_inv` with it.

`frac_genes_on_inv` turns out to be robust to this, because a mirrored pair
occupies one position and so falls on one side of any inversion boundary:
counted de-mirrored the per-species mean moves from **98.16% to 98.50%**, up
0.34 pp, with 71 of 121 species unchanged, 38 up and 12 down. The manuscript's
"on average 98% of IGHV genes lie in the inversion-associated region" therefore
stands, and is if anything slightly conservative. Rebuild with:

```
python alignment/self_alignment_bed.py -i $INPUT_DIR \
    -s $INPUT_DIR/summary_features.csv --locus IGH --demirrored --beds-only
python inversions/summarize_inversions.py -i $INPUT_DIR \
    -s $INPUT_DIR/summary_features.csv --locus IGH --demirrored \
    -o $INPUT_DIR/inversion_stats_demirrored.tsv \
    -d $INPUT_DIR/inversion_details_demirrored.tsv
```

Run without `--demirrored` it reproduces the September 2026 file exactly, on all
417 rows and all eight columns, so the flag is the only difference.

**Two contigs have no de-mirrored BED** and so are missing from the de-mirrored
file: `bPorHoc1_alt/JAJHSZ010000035.1` (Takahe) and `bZosLat1_pri/OZ246505.1`
(Silvereye). `self_alignment_bed.py` looks for `IGH_{contig}_{NumV}Vs.fasta`,
and for these two the locus was extracted as two FASTA pieces (127Vs + 2Vs,
42Vs + 91Vs), so no single file matches the index's NumV. Pre-existing, and
unrelated to de-mirroring. Compare the two files on their shared 415 contigs,
or the per-species means for those two species shift for the wrong reason.
