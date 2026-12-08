# Draft response — chromatin boundary elements (CTCF / DIVAC)

> Figure: `figures/chromatin_boundaries/cbe_quantitative.svg`
> Numbers: `cbe_summary.txt` in the scan output directory.

---

We scanned IGH and IGL, each with 100 kb of flanking sequence, in five species
spanning the tree (chicken, red-winged blackbird, rock dove, peregrine falcon,
Allen's hummingbird) for CTCF-binding elements and for the transcription-factor
motifs that define DIVAC. CTCF sites were called with the JASPAR MA0139.1 matrix
at p ≤ 1e-4 on both strands and collapsed to distinct 19-mers, so that a tandem
repeat carrying one CTCF-like site counts once rather than many times. DIVAC-like
elements were called as 1.9 kb windows carrying at least four of the five motif
families reported to be required for DIVAC activity (E-box, MEF2, NF-κB, Ets,
IRF). Both were compared against 30 random 200 kb windows drawn from the same
assembly, so each locus is judged against its own genomic background.

We found no evidence for either. CBEs are not enriched at either locus; in IGH
they are depleted relative to the same genome's background, and the loci
themselves contain only 33 distinct CBEs in IGH across all five species (2–12
per species) against 99 in IGL. Counting CBEs within 2 kb of the edges of the
inversion-rich region, of the V array, and of the D block, no anchor departs
from the uniform expectation after correction for multiple testing. DIVAC-like
windows are no denser at the Ig loci than genome-wide, and are below background
in IGH. Because nothing in these comparisons pointed to a role for either
element, we did not pursue the question further; the red-winged blackbird IGH
locus is illustrative, carrying two CBEs across 86 kb of the most
inversion-dense region in the panel.
