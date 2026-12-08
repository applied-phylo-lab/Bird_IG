"""Stage 6 -- PatchWorkPlot dot plots, one per taxonomic order x locus.

make_config_strand.py writes the config PatchWorkPlot consumes (FASTA + strand
BED per haplotype, one row per haplotype's highest-NumV contig); PatchWorkPlot
then aligns every pair and draws the triangle plot.

PatchWorkPlot is not on $PATH -- config["patchworkplot"] points at the checkout.
Its pairwise_alignments/ output is what a future rewrite of shared_inversions.py
should read, so it is declared as a directory output here.
"""

# find_locus_fasta() and hap_dir() come from rules/align.smk and the Snakefile,
# both included ahead of this file.

def _fig1c_row(sample, locus):
    """Index row for a fig1c sample: its highest-NumV contig for this locus."""
    rows = units[(units.Species == sample["species"]) &
                 (units.Haplotype == sample["haplotype"]) &
                 (units.Locus == locus)]
    if rows.empty:
        raise WorkflowError(
            f"fig1c sample not in the index: "
            f"{sample['species']}/{sample['haplotype']} {locus}")
    return rows.sort_values("NumV", ascending=False).iloc[0]


def fig1c_fasta(sample, locus):
    r = _fig1c_row(sample, locus)
    return find_locus_fasta(r.Order, r.Species, r.Haplotype, locus, r.Contig)


def fig1c_bed(sample, locus):
    """All-genes-black annotation built from the de-mirrored calls.

    Black rather than strand-coloured because the published panel is black, and
    de-mirrored because the strand-coloured alternative is meaningless for IGH:
    the caller emits one call per strand, so every gene would be drawn twice.
    """
    r = _fig1c_row(sample, locus)
    return (f"{hap_dir(r.Order, r.Species, r.Haplotype)}/"
            f"{r.Contig}_{locus}_demirrored.bed")


# The panel order is the config order, and it is load-bearing with
# --orient-by-genes: PatchWorkPlot pins its first sample to '+' and ignores that
# sample's Strand, so the first entry of fig1c_samples has to be one whose V
# genes already sit on '+'. House Finch IGL is 23/23 '+', so it leads.
FIG1C_LABELS = [f"{s['haplotype']}={s['label']}" for s in config["fig1c_samples"]]
FIG1C_HAPS = [s["haplotype"] for s in config["fig1c_samples"]]
FIG1C_SPECIES = [s["species"] for s in config["fig1c_samples"]]

# IGL only. De-mirrored IGL is near-unanimous within a locus (four of the five
# are 100% one way) but the assemblies disagree on which way, so orienting by
# gene strand is what puts every locus the same way up. De-mirrored IGH is
# genuinely close to 50:50, so the same rule there would be following noise.
FIG1C_ORIENT = {"IGH": "", "IGL": "--orient-by-genes"}

FIG1C_OUTDIR = {"IGH": "plots_fig1c", "IGL": "plots_fig1c_IGL"}


rule fig1c_config:
    """config_strand_{locus}.csv for the hand-picked Figure 1C cross-section."""
    input:
        index=_index_path,
        beds=lambda wc: [fig1c_bed(s, wc.locus) for s in config["fig1c_samples"]],
        fastas=lambda wc: [fig1c_fasta(s, wc.locus) for s in config["fig1c_samples"]],
    output:
        "{input_dir}/patchworkplot/config_strand_{locus}.csv",
    params:
        script=f"{REPO_DIR}/dotplots/make_config_strand.py",
        outdir=lambda wc, output: os.path.dirname(output[0]),
        species=" ".join(FIG1C_SPECIES),
        haps=" ".join(FIG1C_HAPS),
        labels=" ".join(f'--label "{x}"' for x in FIG1C_LABELS),
        orient=lambda wc: FIG1C_ORIENT[wc.locus],
    log:
        "{input_dir}/patchworkplot/logs/config_fig1c_{locus}.log",
    resources:
        mem_mb=2000,
        runtime=20,
    shell:
        "python {params.script} -i {wildcards.input_dir} -s {input.index}"
        " -o {params.outdir} --locus {wildcards.locus}"
        " --species {params.species} --haplotype {params.haps}"
        " --demirrored --black {params.orient} {params.labels}"
        " > {log} 2>&1"


rule fig1c_dotplot:
    input:
        cfg=lambda wc: (f"{INPUT_DIR}/patchworkplot/config_strand_"
                        f"{'IGL' if wc.out.endswith('IGL') else 'IGH'}.csv"),
    output:
        pdf=f"{INPUT_DIR}/patchworkplot/{{out}}/patchworkplot.pdf",
        stats=f"{INPUT_DIR}/patchworkplot/{{out}}/alignment_stats.csv",
    wildcard_constraints:
        out="plots_fig1c(_IGL)?",
    params:
        pwp=config["patchworkplot"],
        extra=config["fig1c_args"],
        outdir=lambda wc, output: os.path.dirname(output.pdf),
    threads: 4
    log:
        f"{INPUT_DIR}/patchworkplot/logs/{{out}}.log",
    resources:
        mem_mb=16000,
        runtime=720,
    shell:
        "python {params.pwp} -i {input.cfg} -o {params.outdir}"
        " {params.extra} > {log} 2>&1"
