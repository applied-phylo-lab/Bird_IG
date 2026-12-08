#!/usr/bin/env python3
"""
Create config_strand_IGH.csv and config_strand_IGL.csv for a given Order (or
an explicit list of Species), compatible with patchworkplot.

Columns: SampleID, Label, Fasta, Annotation, Strand
SampleID: {Haplotype}. Label: {Species} (English common name, underscores as
spaces) on its own line(s), plus a second line with the haplotype suffix
(pri/alt/HiC) when the haplotype name ends in one -- the Latin-epithet or
contig-accession part of the haplotype name (e.g. "Scandens", "Magnirostris",
"GCA_902806625_1") is dropped.

When multiple contigs exist for the same haplotype×locus, only the one with
the highest NumV is used.

--demirrored points Annotation at {Contig}_{Locus}_strand_demirrored.bed, the
track built from the de-mirrored gene calls. Use it for IGH: without it the
strand track draws nearly every gene twice, once black and once grey, because
the caller emits one call per strand. Build those BEDs first with
  self_alignment_bed.py --demirrored --beds-only --force
See docs/demirrored_reproduction.md.

--black points Annotation at the all-genes-black BED ({Contig}_{Locus}.bed)
instead of the strand-coloured one. --orient-by-genes fills the Strand column
from the majority V strand so every locus is drawn the same way up; without it
PatchWorkPlot infers orientation from the alignments to the first sample.

--haplotype narrows further than --species. The jay pangenome put 43 scrub jay
haplotypes in the index, so --species Florida_scrub_jay ... now yields a
43-sample plot where the published one has three; name the haplotypes to keep
a hand-picked panel reproducible.
"""

import argparse
import os
import re
import textwrap
import pandas as pd


def majority_strand(input_dir, order, species, haplotype, locus, contig,
                    demirrored=True, min_genes=5, min_frac=0.6):
    """The strand most of this locus's V genes sit on, or None if undecided.

    Read from the gene table rather than the BED so it does not depend on the
    BED having been built yet. De-mirrored by default and that matters: the IGH
    caller emits one call per strand, so on the raw table every locus comes out
    at ~50:50 and this can only return noise.

    None when there are too few genes or no clear majority -- the caller should
    then leave Strand blank and let PatchWorkPlot infer it from the alignments.
    """
    name = (f"combined_genes_{locus}_demirrored.txt" if demirrored
            else f"combined_genes_{locus}_clean.txt")
    path = os.path.join(input_dir, order, species, haplotype, name)
    if not os.path.exists(path):
        print(f"Warning: gene table not found, strand left blank: {path}")
        return None
    df = pd.read_csv(path, sep="\t")
    df = df[(df["Contig"] == contig) & (df["Strand"].isin(["+", "-"]))]
    if len(df) < min_genes:
        return None
    counts = df["Strand"].value_counts()
    top = counts.index[0]
    return top if counts.iloc[0] / len(df) >= min_frac else None


def build_label(species, haplotype, width=13):
    species_lines = textwrap.wrap(species.replace("_", " "), width=width) or [species]
    m = re.search(r"_(pri|alt|hic)$", haplotype, re.IGNORECASE)
    if m:
        suffix = m.group(1).lower()
        species_lines.append("HiC" if suffix == "hic" else suffix)
    return "\n".join(species_lines)


def build_rows(df, locus, input_dir, demirrored=False, black=False,
               orient_by_genes=False, labels=None, haplotype_order=None):
    sub = (df[df["Locus"] == locus]
           .sort_values("NumV", ascending=False)
           .groupby("Haplotype", as_index=False)
           .first())

    # groupby sorts alphabetically. Row order matters with --orient-by-genes:
    # PatchWorkPlot pins the first sample to '+' and ignores its Strand, so the
    # first row has to be one whose genes already sit on '+' or the panel it
    # anchors on is the one drawn the wrong way up. Honouring the --haplotype
    # order lets the caller choose; it also feeds PatchWorkPlot's --config-order.
    if haplotype_order:
        rank = {h: i for i, h in enumerate(haplotype_order)}
        sub = (sub.assign(_rank=sub["Haplotype"].map(rank))
                  .sort_values("_rank", kind="stable")
                  .drop(columns="_rank"))

    rows = []
    for _, row in sub.iterrows():
        order     = row["Order"]
        species   = row["Species"]
        haplotype = row["Haplotype"]
        contig    = row["Contig"]
        numv      = row["NumV"]

        fasta = os.path.join(
            input_dir, order, species, haplotype,
            "refined_ig_loci", "igloci_fasta",
            f"{locus}_{contig}_{numv}Vs.fasta"
        )
        suffix = "_demirrored" if demirrored else ""
        # {Contig}_{Locus}.bed is every gene black; _strand.bed colours the
        # minus strand grey.
        stem = f"{contig}_{locus}" if black else f"{contig}_{locus}_strand"
        annotation = os.path.join(
            input_dir, order, species, haplotype, f"{stem}{suffix}.bed"
        )
        if not os.path.exists(annotation):
            # A missing BED makes PatchWorkPlot draw the panel with no genes
            # rather than fail, so say so here instead.
            print(f"Warning: annotation not found: {annotation}")

        strand = ""
        if orient_by_genes:
            m = majority_strand(input_dir, order, species, haplotype, locus,
                                contig, demirrored=demirrored)
            strand = m or ""
            if not m:
                print(f"No clear majority V strand for {haplotype} {locus}; "
                      f"orientation left to PatchWorkPlot")

        rows.append({
            "SampleID":   haplotype,
            "Label":      (labels or {}).get(haplotype,
                                             build_label(species, haplotype)),
            "Fasta":      fasta,
            "Annotation": annotation,
            "Strand":     strand,
        })

    return pd.DataFrame(rows, columns=["SampleID", "Label", "Fasta", "Annotation", "Strand"])


def main():
    parser = argparse.ArgumentParser(
        description="Generate config_strand_IGH.csv and config_strand_IGL.csv for patchworkplot"
    )
    parser.add_argument("-i", "--input_dir", required=True,
                        help="Top-level input directory (e.g. /local/storage/kav67/clean_birds)")
    parser.add_argument("-s", "--summary", required=True,
                        help="Path to summary_features.csv")
    parser.add_argument("-o", "--output_dir", required=True,
                        help="Directory to write the config CSV files")
    parser.add_argument("--order",
                        help="Taxonomic order to include (e.g. Doves)")
    parser.add_argument("--species", nargs="+",
                        help="One or more Species names to include instead of --order "
                             "(e.g. --species Large_ground_finch Small_tree_finch)")
    parser.add_argument("--haplotype", nargs="+",
                        help="One or more Haplotype names to include, applied "
                             "on top of --order/--species. Use it to keep a "
                             "hand-picked panel when the index has since grown. "
                             "The order given is the order written out")
    parser.add_argument("--locus", choices=["IGH", "IGL", "both"], default="both",
                        help="Which locus config(s) to write (default: both)")
    parser.add_argument("--demirrored", action="store_true",
                        help="Use the BEDs built from the de-mirrored gene "
                             "calls (*_demirrored.bed)")
    parser.add_argument("--black", action="store_true",
                        help="Annotate with every gene black "
                             "({Contig}_{Locus}.bed) rather than colouring the "
                             "minus strand grey")
    parser.add_argument("--orient-by-genes", action="store_true",
                        help="Fill Strand from the majority V strand, so every "
                             "locus is drawn the same way up. Only meaningful "
                             "with --demirrored, and only for IGL -- de-mirrored "
                             "IGH is genuinely near 50:50, so a majority there "
                             "is noise")
    parser.add_argument("--label", action="append", default=[],
                        metavar="HAPLOTYPE=LABEL",
                        help="Override the generated label for one haplotype; "
                             "repeatable")

    args = parser.parse_args()

    labels = {}
    for item in args.label:
        if "=" not in item:
            parser.error(f"--label needs HAPLOTYPE=LABEL, got: {item}")
        k, v = item.split("=", 1)
        labels[k] = v

    if not args.order and not args.species:
        parser.error("one of --order or --species is required")

    df = pd.read_csv(args.summary)
    if args.species:
        df = df[df["Species"].isin(args.species)]
        missing = set(args.species) - set(df["Species"].unique())
        if missing:
            print(f"Warning: no rows found for species {sorted(missing)}")
    else:
        df = df[df["Order"] == args.order]

    if args.haplotype:
        df = df[df["Haplotype"].isin(args.haplotype)]
        missing = set(args.haplotype) - set(df["Haplotype"].unique())
        if missing:
            print(f"Warning: no rows found for haplotypes {sorted(missing)}")

    if df.empty:
        print(f"No rows found for the given filter")
        return

    os.makedirs(args.output_dir, exist_ok=True)

    loci = ("IGH", "IGL") if args.locus == "both" else (args.locus,)
    for locus in loci:
        out_df = build_rows(df, locus, args.input_dir, args.demirrored,
                            args.black, args.orient_by_genes, labels,
                            args.haplotype)
        if out_df.empty:
            print(f"No {locus} rows found for Order='{args.order}', skipping.")
            continue
        out_path = os.path.join(args.output_dir, f"config_strand_{locus}.csv")
        out_df.to_csv(out_path, index=False)
        print(f"[{locus}] Written {len(out_df)} rows to {out_path}")


if __name__ == "__main__":
    main()
