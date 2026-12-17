# Draft response — "the dotplots are too small to see how similar the repeats are"

> Figure: `figures/manuscript_december/extended_figures/bStrAlu1_pri_IGH_owl_zoom.svg` (180 mm wide)
> Numbers: `{INPUT_DIR}/Owls/Tawny_Owl/bStrAlu1_pri/repeat_alignment/bStrAlu1_pri_IGH_owl_summary.tsv`
> and `..._arm_gene_pairs.tsv`
> Rebuild: the two commands at the top of `repeat_alignment/README.md`

**The comment.** *"Dotplots to visualize sequence similarities: the resolution
provided by the dotplots is too small to assess how similar the individual
sequences within the inverted repeats in fact are and one can barely see how
many V elements fall within each repeat. At least one or two representative
examples of such repeats should be shown in a multisequence alignment (with
clearly readable nucleotides) such that reviewers and readers can gather that
information."*

---

## Draft text

We agree, and have added a figure that resolves one inverted repeat at every
scale the comment asks about. We chose the tawny owl (`bStrAlu1_pri`, IGH on
`JAVFLD010000162.1`) because it is one of the species already shown in the dot
plot panel, so the repeat can be located in the figure the reviewer was reading.

The repeat has arms of 8,177 bp (locus positions 10,497–18,673) and 7,766 bp
(23,140–30,905) separated by a 4,466 bp spacer, and the two arms are 89.0%
identical. Panel A redraws the self-alignment over a 20 kb window, where the
repeat is a single line rather than part of a dense lattice, with the V genes
ticked along both axes. Panel C prints 60 bp of the arm alignment with readable
nucleotides; that window is gap-free and 88.3% identical against 89.0% for the
repeat as a whole, so it is representative rather than selected for being
similar.

Panel B answers the question about V element content. Each arm carries **eight
V gene positions**, and every one of them faces a position in the opposite arm:
because arm B is inverted relative to arm A, the first position of arm A is
aligned to the last of arm B, the second to the second-to-last, and so on
through all eight. Over the columns each pair shares, identity runs from 88.9%
to 100%: **A1/B8 and A2/B7 are identical over 300 and 396 aligned columns**,
A3/B6 is 99.5%, and the remainder are 94.0%, 95.7%, 89.3%, 89.1% and 88.9%. An
inverted repeat in these loci therefore does not merely contain a comparable
number of V genes in each arm; it contains the same V genes twice, once in each
orientation, which is what we would expect if the repeat arose by
inversion-mediated duplication.

Alignments are LASTZ's own, taken from the self-alignment that the inversion
calls are made from, so the identities in the figure are the identities in
`inversion_details.tsv` rather than a second opinion from another aligner. We
report identity over aligned columns, as LASTZ does; over all 8,511 columns
including the 1,079 that carry a gap, the same alignment is 77.7% identical.

---

## On the V gene counts

The raw gene table calls 16 V genes in arm A and 14 in arm B, but these sit at
**eight positions in each arm**. Every position in arm A carries two calls, one
on each strand, and six of the eight in arm B do (B2 and B5 carry one). The two
calls at a position overlap by 170–260 bp but their sequences are only ~25%
identical, so they are not one gene reported twice in both orientations — one of
the pair is a spurious reverse-strand hit. We therefore count positions, not
calls, and the figure reports both so the discrepancy is visible rather than
hidden: `gene_positions.tsv` lists which calls were merged into each position.

This matters beyond the figure. 40.3% of V calls in `gene_list.csv` (33,240 of
82,451) overlap an opposite-strand call by more than 50 bp. **`NumV` is
therefore inflated**, and if a reviewer checks any V count in the manuscript
against this figure they will find the same factor-of-two. This should be
settled before submission, not in response to a later query.

## Points to settle before submitting

1. **The published dot plots are drawn at `--min-len 15000`.** Every inverted
   line a reader can see in that panel is therefore at least 15 kb and 76–79%
   identical. This repeat is 8.2 kb at 89%, so it is *not* one of the lines in
   the current figure. Either redraw the tawny owl panel at a lower `--min-len`
   so the two figures agree, or say plainly in the legend that the new figure is
   a higher-resolution view of a repeat below the dot plot's display threshold.
   The first is better; it is a one-line config change and a rerun.

2. **Decide how to present the V counts** across the whole manuscript, per the
   section above, and make this figure consistent with that choice.

3. **One or two examples?** The comment asks for "one or two". A second panel
   from the house finch (`bHaeMex1.pri`, arms 61,434–63,850 and 68,352–70,943,
   2,417/2,592 bp, 91.4% identical) is already built, and it makes the
   complementary point: there the arms are *more* similar in sequence than the
   owl's and yet carry different V genes — three V gene positions in arm A, two
   in arm B, and only one pair facing each other across the alignment. A repeat
   can be nearly identical as DNA and still be asymmetric in gene content, which
   is a useful counterweight to the owl's perfect mirror. It is also the smaller
   repeat, so its whole arm alignment fits in two printed pages as
   supplementary material.

## If a reviewer asks about the spacer

The three-panel figure shows a repeat with a 4,466 bp spacer; the hairpin figure
labels its x axis "Hairpin Spacer 15bp". The two are not in conflict, but the
label invites the question, so it should be changed.

**The 15 bp is a scoring window, not a spacer.** `MiddleIdentity15bp` is the
identity of the central 15 bp of a diagonal inversion's self-alignment, against
a random 15 bp window of the same alignment. Nothing in the analysis measures
loop length. The result is the same at 10, 20 and 50 bp — the center sits 15 to
20 points below a random window of the same width at every one — so the choice
of 15 is doing no work.

**The two figures describe different structures.** The hairpin analysis runs
only on *diagonal* inversions, where a region aligns to its own reverse
complement: the two stem halves are contiguous and the spacer is zero by
construction. The repeat in the three-panel figure is a separated inverted
repeat, two arms 4,466 bp apart, and does not appear in the hairpin table at
all. The same tawny owl IGH locus carries both kinds.

**A 15 bp spacer does not exist in these data.** Across all 420 IGH
self-alignments, of 253,840 separated inverted repeats with arms of at least
250 bp, none has a spacer below 178 bp and the median is 33.5 kb. The owl's
4,466 bp sits near the 7th percentile — it is one of the shortest spacers in
the dataset, not an unusually long one.

**The fold-back figure.** Rather than argue the point, we show it: the same
four panels built from a diagonal inversion, in the black-capped chickadee
(`bPoeAtr1_alt`, 45,795–56,293 split at its midpoint, spacer 0 bp). Its two
halves carry seven and six V gene positions, six of them paired in exact mirror
order from 83.2% to 99.8%, and panel C places its center identity against all
15,751 diagonal inversions in the dataset. Side by side with the separated
repeat, the two figures make the distinction rather than asserting it — and in
the dot plot the difference is visible directly, since a fold-back's
antidiagonal touches the main diagonal while a separated repeat's is displaced
from it by the spacer.

## Figure legend (draft)

The panels carry a title and nothing else — everything else is here, which is
where a reader looks for it. `PANEL_SUBTITLES <- TRUE` in
`plot_repeat_alignment.R` puts the explanatory subtitles back on the panels for
reading on screen.

> **Figure S*n*. An inverted repeat in the tawny owl IGH locus at nucleotide
> resolution.** (**A**) Self-alignment of a 20 kb window of the IGH locus of
> *Strix aluco* (`bStrAlu1_pri`, contig `JAVFLD010000162.1`), locus-relative
> coordinates on both axes, both running from the top left. Every alignment is
> coloured by percent identity on the same scale as the dot plots in Figure 1,
> 75% to 100%; forward alignments, including the main diagonal of self-identity,
> run parallel to that diagonal and inverted alignments cross it. Hits shorter
> than 1 kb or below 75% identity are omitted: at the 250 bp threshold used for
> counting inversions every V gene aligns to every other and the plot becomes a
> lattice, and 75% is the floor the Figure 1 dot plots use. The repeat examined
> in B and C carries a grey halo, running from bottom left to upper right. Blue
> and green bands mark its two arms on each axis, and the ticks outside the axes are V gene
> calls, coloured by the arm they fall in — 16 in arm A and 14 in arm B, lying
> at eight positions in each (see below). The circle marks where on the repeat
> the window printed in C lies. (**B**) The two arms as the aligner places them, arm A left to right along
> the locus and arm B reverse complemented, so arm B's coordinates decrease to
> the right; the bracket on the right is the 4,466 bp spacer that joins the end
> of arm A to the start of arm B, making the two one continuous piece of DNA.
> Boxes are V gene positions, each the merger of the overlapping V calls at that
> position, and the arrows inside them are the individual V calls, pointing the
> way each call reads in this alignment; arm B is drawn reverse complemented, so
> an inverted duplicate shows its two arrows pointing the same way. Dark ticks
> on a bar mark columns where **that** arm carries a gap in the alignment —
> sequence present in the opposite arm and absent here — so the two bars
> together show where the arms have diverged by insertion or deletion rather
> than by substitution. Ribbons join each arm-A position to
> the arm-B position aligned to it, labelled with percent identity over the
> columns they share; "partial" marks a pair whose spans overlap by less than
> half the shorter gene. The eight positions pair in exact mirror order, A1 with
> B8 through A8 with B1. (**C**) Eighty base pairs of the arm alignment, arm A
> above arm B (reverse complemented); each row is labelled with the locus
> coordinates of both its ends, so arm B can be seen running backwards along
> the chromosome (26,886–26,807) while arm A runs forwards (14,526–14,605).
> Red marks a mismatch and asterisks mark identical columns. This window is
> gap-free and 88.8% identical, against 89.0% over the 7,432 aligned columns of
> the whole repeat. Alignments throughout are from the
> LASTZ self-alignment; identity is calculated over aligned columns.

## Figure legend for the fold-back figure (draft)

Deliberately shorter than the one above: the separated-repeat figure has to
introduce the conventions, and this one reuses every one of them. Panel C is
the only thing here that is not about this repeat.

> **Figure S*n*. A fold-back repeat in the black-capped chickadee IGH locus.**
> (**A**) Self-alignment of a 16 kb window of IGH in *Poecile atricapillus*
> (`bPoeAtr1_alt`, contig `CM059909.1`), conventions as in Figure S*n−1*: hits
> of at least 500 bp and 75% identity, coloured by percent identity. The
> antidiagonal is the inverted repeat, and it meets the main diagonal because
> the two arms abut — there is no spacer. The circle marks the window printed
> in D. (**B**) The two arms as the aligner places them, arm A (45,795–51,044)
> left to right and arm B (56,293–51,045) reverse complemented — the panel
> labels name the arms only, since the two are drawn folded back on each
> other and a direction on the page would not mean the same thing in both —
> joined at the right where the end of one runs into the start of the other. Boxes are V
> gene positions, each carrying the strand that gene sits on in the assembly;
> because arm B is drawn reverse complemented, a gene and its inverted copy
> read opposite signs. Dark ticks along a bar are alignment columns where that
> arm carries a gap — sequence the other arm has and this one does not — and
> are the only indels marked in the figure. Ribbons join each arm-A position
> to the arm-B position
> aligned to it, labelled with percent identity over the columns they share.
> Six of the seven arm-A positions pair, in mirror order, at 83.2% to 99.8%
> identity. (**C**) All 15,751 diagonal inversions in IGH across the dataset:
> identity over the whole inversion, over the 15 bp at the center of the
> alignment — the putative hairpin tip — and over a random 15 bp window
> elsewhere in the same alignment. The two windows share a fill and the
> whole inversion is the neutral grey reference. The fills are deliberately
> off the identity scale used in A and B: they identify the comparison, not
> its value — the distributions themselves are what carry the identities.
> (**D**) A representative 125 bp window of the arm alignment, arm A above arm
> B; red marks mismatches and asterisks identical columns. Each row is
> labelled with the locus coordinates of **both** its ends, so arm B, which is
> drawn reverse complemented, can be seen running backwards along the
> chromosome (52,626–52,502) while arm A runs forwards (49,448–49,572). The
> window is 88.8% identical, against 88.29% over the 5,122 ungapped columns of
> the whole repeat.

## Figure legend for the de-mirroring figure (draft)

For `figures/manuscript_december/extended_figures/bGalGal1_pri_IGH_demirroring_example.png`. This
one answers "how do you know the duplicate calls are artefacts?", so the legend
has to carry the evidence, not just name the panels.

> **Figure S*n*. The V gene caller writes nearly every gene twice, once per
> strand.** (**A**) A 5.2 kb window of the IGH V region of the White Leghorn
> chicken (`bGalGal1_pri`, contig `CM028557.1`), with the V calls as the caller
> writes them above and the genes that survive de-mirroring below; in each
> block `+` strand calls are drawn above the line and `−` strand calls below.
> Shading marks a position holding more than one call. Over the whole contig
> 75 calls collapse to 43 positions. (**B**, **C**) Two of those positions in
> detail. Above, the two calls to scale on the assembly, with the DNA they both
> claim shaded between them; below, each call translated in its own best
> reading frame — the frame giving the most immunoglobulin V framework motifs
> and then the fewest stop codons — with the framework matches marked and stop
> codons in red. In both positions only one of the two calls reads as a V gene:
> it carries the frameworks, has no stop codon, shares almost all of its 12-mers
> with the locus's unambiguous V genes as stored rather than reverse
> complemented, and carries an RSS heptamer at its 3′ end, while its partner has
> none of these. The surviving call is on `+` in B and on `−` in C.
> Framework 1 is not marked in either panel: the pattern used is `[LV]ESGG` and
> chicken's framework 1 reads `LDESGG`, so a chicken V call scores at most two
> of the three. Across the 124 manuscript haplotypes, 12,997 IGH V calls
> collapse to 8,203 positions, 58% of which hold two calls — and every one of
> those holds one call on each strand. 50% of calls survive overall, but per
> haplotype that fraction runs 15%–80%, so the inflation is not a constant
> factor and does not cancel out of a gene count.

One sentence for the main text, if it is wanted there:

> Because the caller emits each V gene on both strands, V gene counts and
> strand statistics were computed after collapsing overlapping calls to one
> gene per position (Methods; Figure S*n*).

## Methods paragraph (draft) — to follow the V annotation text

Numbers are IGH across the manuscript set, from `strand_mirroring_h3n7.tsv`;
the IGL figure in the first sentence is from the same run. Deliberately avoids
naming the step, since it is a filter on the annotation rather than a method of
its own.

> Inspection of the raw V calls showed that the initial annotation reported
> most genes twice, as two largely overlapping calls of opposite orientation:
> 58.3% of IGH V positions carried more than one call, and every one of these
> (4,785 of 4,785) carried one call on each strand, against 1.4% of positions
> at IGL. Because two genuine V genes cannot overlap across most of a ~300 bp
> gene, one call of each such pair must be spurious. Calls overlapping by more
> than 50 bp were therefore collapsed to a single position, and the surviving
> call chosen by sequence homology: a 12-mer reference set was assembled for
> each haplotype and locus from the calls carrying at least two of the three
> avian IGHV framework motifs (FR1 `[LV]ESGG`, FR2 `W[IV][RK]Q`, FR3
> `Y[FY]C[AG]`), which are readable in one direction only, and the call
> matching that set as stored — rather than only once reverse complemented —
> was retained. A position holding a single call that matched only in reverse
> was retained with its orientation corrected, and positions matching in
> neither direction were excluded rather than assigned a strand, since
> assigning one would manufacture the orientation pattern being measured. This
> left 6,445 genes at 8,203 IGH positions, 49.6% of the original calls, a
> fraction that ranged from 15% to 80% between haplotypes (median 51.3%). All
> V gene counts and strand statistics reported here are computed on this
> filtered set.
