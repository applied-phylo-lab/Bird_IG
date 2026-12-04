# chromatin_boundaries

Does the mammalian CTCF/cohesin logic of Ig locus topology have an avian
counterpart that explains our inversions? A reviewer asked us to scan IGH and
IGL for CTCF-binding elements (CBEs) and for DIVAC-like sequence, and to test
four specific predictions. This folder is that check, run on a 5-species panel.

**Answer: no.** CBEs are *depleted* in IGH relative to the same assembly's
genome background — 4 of 5 IGH loci fall below it, median z = −2.7 — and sit at
background density in IGL. Every apparent enrichment dissolves into a tandem
repeat carrying one CTCF-like 19-mer. No locus shows CBE orientation bias that
survives correction once repeat copies are collapsed, and DIVAC-like motif
clusters are no denser at the Ig loci than genome-wide. See `cbe_summary.txt`
in the output directory for the numbers, and
`figures/chromatin_boundaries/` for the figures:

| Figure | What it shows |
| --- | --- |
| `cbe_locus_map` | Where every CBE actually sits, per species × locus, against the inversion-rich region, the V array and the D genes. The direct answer to "do CBEs mark the boundaries" |
| `cbe_quantitative` | Three panels: CBE density by location, CBEs at the inversion-rich and V/D boundaries, DIVAC-like elements by location |

| Script | What it does |
| --- | --- |
| `motif_scan.py` | Extracts each locus plus flanks and random genome windows, scans both strands with the JASPAR matrices in `motifs/`, and writes per-hit and per-zone tables with the orientation, inversion-arm, boundary, edge-bias and DIVAC-cluster tests |
| `j_genes.tsv` | J gene positions, and D-annotation overrides, for haplotypes where these were established outside `INPUT_DIR` |
| `summarize_cbe.R` | Statistics and figures from those tables; writes `cbe_summary.txt` and four SVGs to `figures/chromatin_boundaries/` |

## The panel

Five `_pri` haplotypes, chosen to span the tree and the inversion gradient:

| Haplotype | IGH flanks (5' / 3') | Why |
| --- | --- | --- |
| `Landfowl/White_Leghorn_Layer_Chicken/bGalGal1_pri` | 114 / 141 kb | The reference for both claims: CTCF was identified in chicken, and DIVAC is defined in chicken DT40 |
| `Songbirds/RedWinged_Blackbird/bAgePho2_pri` | 1.8 / 341 kb | Requested; the most inversion-rich IGH in the panel (639 inverted arm pairs over 86 kb) |
| `Doves/Rock_Dove/bColLiv1_pri` | 232 / 275 kb | Columbiformes, modest IGH inversion content |
| `Falcons/Peregrine_Falcon/bFalPer1_pri` | 56 / 77 kb | Falconiformes |
| `Hummingbirds/Allens_Hummingbird/bSelSas1_pri` | 2461 / 450 kb | Apodiformes |

Override with `--panel Order/Species/Haplotype ...`.

**A locus whose contig ends at the locus edge cannot answer a boundary
question**, so the panel is picked for flanking sequence as well as phylogeny.
Two substitutions follow from that:

- *Anna's* hummingbird `bCalAnn1_pri` was the obvious Apodiformes choice, but its
  IGH starts at base 0 of a 73 kb contig — no 5' flank exists. **Allen's**
  hummingbird `bSelSas1_pri` replaces it. With the real flank in place its IGH
  goes from an apparent enrichment to a depletion (z = −2.2), in line with the
  other four.
- Every falcon IGH is on a short contig truncated to 0 bp on one side except
  peregrine, which is why `bFalPer1_pri` stays despite its modest 56/77 kb.

The one unavoidable gap is the red-winged blackbird, which is in the panel by
request: no `bAgePho*` haplotype has a usable IGH 5' flank (best is 25 kb, and
`bAgePho2_pri` — the haplotype the rest of the manuscript uses, with the most
complete IGH — has 1.8 kb). Its locus-vs-flank contrast therefore rests on the
341 kb 3' flank alone. `scan_region`'s per-zone `length_bp` in
`region_summary.tsv` always reports the flank actually obtained, so truncation
is visible in the output rather than silent.

## Motifs

`motifs/` holds single-matrix JASPAR files, downloaded from
<https://jaspar.elixir.no>. `MOTIF_FAMILY` in `motif_scan.py` maps each matrix
id to a label and a family; a matrix that is not in that table is skipped, so
adding one means adding a row there too.

- **CTCF** — `MA0139.1` (19 bp, the model every test in the script uses),
  `MA0139.2` (15 bp), `MA1930.2` (33 bp, extended). CTCF's motif is deeply
  conserved, so the mammalian models apply to birds.
- **DIVAC components** — E-box (`MA0522.3` TCF3), MEF2 (`MA0052.4`, `MA0660.1`),
  NF-κB (`MA0105.4`, `MA0107.1`), Ets (`MA0098.3`, `MA0028.2`, `MA0080.5`),
  IRF (`MA1419.1`, `MA0050.2`). DIVAC is not a motif but a ~1.9 kb element whose
  activity depends on a redundant cluster of these families (Blagodatski et al.
  2009 PLoS Genet; Kohler et al. 2012), so it is approximated here as a window
  carrying at least `--divac-min-families` of the five.

## Inputs

Per haplotype under `INPUT_DIR/{Order}/{Species}/{Haplotype}/`, all already in
place:

- `refined_ig_loci/summary.csv` — locus bounds on the contig (`StartPos`/`EndPos`)
- `{Contig}_{Locus}.tsv` — LASTZ self-alignment; rows with `strand2 = -` are the
  inverted-repeat arms
- `combined_genes_{Locus}_clean.txt` — V gene positions, strand and `Productive`

plus `INPUT_DIR/bird_genome_paths.csv` for the assembly FASTA, which must be
`samtools faidx`-indexed (the script will index it if the directory is writable).

## Running it

```bash
conda activate snakemake
python chromatin_boundaries/motif_scan.py -o $INPUT_DIR/chromatin_boundaries \
    --flank 100000 --controls 30 --control-size 200000 --bin 2000 -c 10
conda activate bird_ig
Rscript chromatin_boundaries/summarize_cbe.R
```

Whole panel is about 40 s on 10 cores — this is a cheap check, not a pipeline
stage, and it is deliberately not wired into the Snakefile.

## Outputs

| File | Contents |
| --- | --- |
| `motif_hits.tsv.gz` | One row per retained hit: motif, family, position in contig and locus coordinates, strand, score, and the matched sequence for CTCF models |
| `region_summary.tsv` | Hits and distinct sites per 10 kb, per haplotype × locus × zone, with both nulls |
| `bins.tsv` | 2 kb bins: CBE count and orientation, homopolymer fraction, GC, inverted-repeat bp, V gene counts |
| `ctcf_orientation.tsv` | Strand split per zone, raw and over distinct sites, with binomial p |
| `inversion_arms.tsv`, `inversion_arm_summary.tsv` | CBEs per inverted-repeat arm; density in vs outside arms; the mirrored-pair strand-flip test |
| `divac_clusters.tsv`, `divac_rate.tsv` | DIVAC-like windows and their rate against the genome background |
| `locus_map.tsv` | Per locus: the inversion-rich span, the V array, the D block and the V/D gap, in locus coordinates |
| `boundary_enrichment.tsv` | CBEs within ±2 kb of each boundary vs the uniform expectation (Poisson), repeat-collapsed |
| `edge_bias.tsv`, `edge_bias_values.tsv` | Whether CBEs inside the V array sit near its ends rather than scattered through it |
| `boundary_test.tsv` | Nearest CBE to each boundary anchor, against a within-locus permutation null |
| `cbe_summary.txt` | The written verdict, from `summarize_cbe.R` |

## Two things to keep in mind when reading the tables

**Repeat inflation is the whole story for the positives.** A tandem repeat that
happens to contain one CTCF-like 19-mer produces many hits and no extra
elements. Across the locus zone, peregrine IGL gives 56 raw hits from 19
distinct sequences, one of them copied 22×; Allen's hummingbird IGH gives 14
hits from 4 sequences, one copied 9×; peregrine IGH 9 from 4. Collapsing to
distinct sequences moves peregrine IGL from z = +5.8 to −0.6 and hummingbird
IGH from +0.2 to −2.2, and takes peregrine IGL's orientation bias from
p = 0.002 to p = 1.0. (In the first version of this panel, Anna's hummingbird
IGH — the flankless one, now replaced — showed the same thing even more
starkly: 56 hits from 26 sequences, one 14× on a regular ~1.3 kb ladder,
z = +9.4 collapsing to +0.5.) **Read the `distinct_*` columns, not the raw
counts.**

**Inverted arms overlap, so arm-level counts are not independent.** Many calls
are hairpin diagonals whose two arms overlap, which would make both arms report
the same hit. The mirrored-pair test therefore skips overlapping pairs and
requires a partner CBE at the mirrored offset (±50 bp), but one CBE still enters
many pairs. Where a CBE *is* mirrored it is almost always on the opposite strand,
which is what an inverted duplication should do — but these are a handful of
sequences counted repeatedly, so treat `flip_binom_p` as directional only.

Related: locus boundaries are themselves derived from the V array, so the
`v_array_*` anchors sit close to the locus edges by construction. The
inversion-rich span is defined separately, from inverted-arm coverage
(`--inv-rich-frac`, default: bins with ≥ 25% coverage) rather than from the
outermost inverted alignment, so one stray arm cannot set it.

## D and J annotations

The reviewer also asked whether a CBE separates the J-proximal functional V from
the pseudogene array. Two notes on how that is handled here:

- **D genes come from the manuscript's own annotation** — `bird_d_genes.csv`,
  falling back to the per-haplotype `IGHD.csv`.
- **`Heptamer Threshold` is a mismatch allowance, so the LOWEST value is the
  strictest set.** Genome-wide the table holds 1623 calls at 0 against 5293 at 2.
  `load_d_genes` takes the lowest threshold with a call on the contig and records
  it as `d_threshold`. Taking the highest instead picks the loosest sweep: for the
  peregrine that is 284 calls smeared over the whole locus, where threshold 0
  gives 15 D genes in a regular ~1.5 kb ladder just past the V array, all on the
  + strand — which is what an avian D cluster should look like.
- **The block is the largest cluster of calls**, not the min-to-max span (calls
  more than `d_cluster_gap`, default 20 kb, apart start a new cluster). The
  red-winged blackbird has 10 calls inside 0.5 kb at ~216 kb and one stray at
  347 kb; the span would draw a 130 kb "D block" that is almost entirely empty.
  `n_d` counts the block, `n_d_all` every call at that threshold.
- **No "upstream" or "downstream" assumption is made.** In IGH the V genes lie on
  both sides of the D region, so neither side picks out a boundary. Both edges of
  the D block are therefore tested as candidate V/D junctions, rather than one
  side being designated the gap.
- **The D block can lie well outside the locus.** The red-winged blackbird's is
  about 130 kb past the end of its IGH V array, so the scanned window is widened
  per locus to cover the D calls plus 10 kb rather than stopping at `--flank`.
- **J positions come from `j_genes.tsv` in this folder.** Nothing under
  `INPUT_DIR` is typed J, so that table supplies J anchors with their provenance,
  and its `use_d` column can suppress a D block that the same source rejects.

### The red-winged blackbird

`~/isoseq_pipeline/config_geneconv_bAgePho2_jfix.yaml` settles both anchors for
this bird from Iso-Seq transcript junctions, and the conclusions are carried into
`j_genes.tsv`:

- **The J is at ptg000161l ≈ −6,850 on the minus strand — *below* the V array
  (11,882–77,907), not above it.** `ptg000161l` is truncated 6.85 kb short of it.
  The J is an exact 46/46 match at `ctg_911981:368,850–368,895` (the same bird
  re-assembled, 99.98% identical), has a canonical `GTGAGT` splice donor, and
  translates to `W G S G T T V T V A S` against the canonical `WGxGTxVTVSS`. A
  HiFi read spanning the contig end carries it in an 8,969 bp soft clip. The IGL
  J is confirmed at 6,339,420 (+).
- **The D calls for this haplotype are not used** (`use_d FALSE`). IgDetective's
  de novo D search on `bAgePho2.pri` returns no D genes, and the 36 calls in
  `IGHD.csv` come from a relaxed model (heptamer 2, nonamer 6) in which 76% of
  all positions pass the nonamer filter, over the most heptamer-dense region of
  the contig. Earlier versions of this scan drew a "D block" at 216 kb on that
  basis; it is gone.

Because the J projects off the end of the assembled contig, there is no sequence
there to scan: it is drawn on the map and excluded from the boundary test, which
skips any anchor outside the scanned window.

## What is deliberately not in the figure

Orientation and the within-V-array edge test are computed every run — sections 2
and 6 of `cbe_summary.txt`, and `ctcf_orientation.tsv` / `edge_bias*.tsv` — but
are not drawn. Neither is significant, both need a paragraph of caveats to read
correctly, and the counts they rest on make the point better than the tests do:
**the loci themselves hold 33 distinct CBEs in IGH across all five species (2-12
each) and 99 in IGL (16-28 each)**. At two CBEs in an 86 kb locus there is
nothing to orient or position. If a reviewer presses on either, the numbers are
there.

## Are CBEs pushed to the ends of the V array?

`edge_bias.tsv` and `edge_bias_values.tsv` answer this directly: for each CBE
inside the V array, the distance to the nearer end, scaled by half the array, so
a uniform scatter averages 0.5 and an edge-loaded one tends to 0.

On the five-species panel IGH averages 0.32 against IGL's 0.49 — the pattern the
map suggests — but on 13 CBEs it does not reach significance against a uniform
scatter (KS p = 0.11).

A 32-haplotype run settles it (`chromatin_boundaries_wide`, built by passing
`--panel` a wider list; about 8 s per haplotype). **The IGH shift is real and
consistent, but small**: mean 0.469 against 0.500 (n = 628, KS p = 0.008), 40% of
CBEs in the outer third against 33% expected, and 23 of 32 IGH loci with ≥ 3 CBEs
leaning toward the ends (binomial p = 0.020). IGL does not depart from uniform
(0.483, p = 0.19), though IGH and IGL are not significantly different from each
other (p = 0.24). The five-species figure overstated the effect by roughly
threefold.

The most likely reading is that this is the depletion result seen from another
angle: the IGH V array interior carries few CTCF motifs, so the ones present skew
outward. That is a property of the array rather than a boundary element marking
its edges — and `boundary_enrichment.tsv` finds nothing at those edges.

If the edge test is re-run, note that the positions it takes must be in
**locus-local** coordinates (`locus_rel`), not the scanned-region frame the
boundary test uses; the two differ by the left flank.
