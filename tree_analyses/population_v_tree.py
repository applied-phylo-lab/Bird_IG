#!/usr/bin/env python3
"""Population-level V gene tree: every V element of every individual in one tree.

Written for the reviewer question on within-species IGH diversity -- the dot
plots (Fig. 2, S6.2, S6.3) only show a bird's-eye view, so this builds the gene
tree that lets individual V elements be traced across individuals of the same
population.

Scope is taken from the *dot plot config* (the patchworkplot CSV that produced
the published panel), so the tree contains exactly the haplotype x contig
combinations the reader sees in the figure -- no extra individuals, and the one
contig per individual that the panel used.

Three annotations ride along in a metadata TSV for the plotting script:

  Productive   V element called functional (True) or pseudogene (False)
  HasRSS       a downstream RSS heptamer was found (gene_list.csv)
  DProxRank    rank from the D cluster, 1 = most D-proximal V element
  VDGapBp      bp between the D cluster and the nearest V element, per individual
  SeqGroup     id shared by exactly identical V sequences, with NIndivWithSeq /
               NCopiesOfSeq / SharedAcrossIndiv alongside it

DProxRank needs the D cluster to be assembled on the *same* contig as the V
array. `IGHD.csv` labels each D candidate `upstream` / `v_cluster` /
`downstream` relative to the V cluster, so the flanking cluster also says which
end of the array faces D. Individuals whose D cluster sits on a sister contig
(a split locus) get no rank and are reported as such.

Pipeline: gene_list.csv -> FASTA -> clustalo -> iqtree2, the same three steps as
the per-haplotype trees in workflow/rules/trees.smk, but pooled across
individuals.

Example
-------
    conda activate snakemake
    python tree_analyses/population_v_tree.py \
        --dotplot-config /local/storage/kav67/within_species_updated/Songbirds/Woodhouse_scrub_jay/config.csv \
        -o /local/storage/kav67/within_species_updated/Songbirds/Woodhouse_scrub_jay/population_v_tree \
        --label Woodhouse_scrub_jay -c 32
"""

import argparse
import csv
import os
import re
import subprocess
import sys

import pandas as pd

DEFAULT_INPUT_DIR = "/local/storage/kav67/clean_birds"


def parse_args():
    p = argparse.ArgumentParser(
        description="Pooled V gene tree across the individuals shown in a dot plot panel",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--dotplot-config", required=True,
                   help="patchworkplot config CSV defining the individuals/contigs in the panel")
    p.add_argument("-i", "--input_dir", default=DEFAULT_INPUT_DIR,
                   help="Top-level data directory holding {Order}/{Species}/{Haplotype}/")
    p.add_argument("-g", "--gene-list",
                   help="gene_list.csv with RSS columns [default: {input_dir}/gene_list.csv]")
    p.add_argument("-o", "--outdir", required=True, help="Output directory")
    p.add_argument("--label", default="population",
                   help="Basename for the output files")
    p.add_argument("--locus", default="IGH", choices=["IGH", "IGL"],
                   help="Locus to build the tree for")
    p.add_argument("--keep-unfiltered", action="store_true",
                   help="Also include V genes with Passes Filtering == False "
                        "(short or low-complexity calls; excluded by default)")
    p.add_argument("--no-ig-filter", action="store_true",
                   help="Skip the Pfam Ig-domain check. On by default because "
                        "54%% of the IGH V calls in gene_list.csv (21%% for IGL) "
                        "carry no Ig domain and wreck the alignment -- see the README")
    p.add_argument("--min-ig-bits", type=float, default=20.0,
                   help="Minimum HMMER bitscore against the Pfam Ig domains for a "
                        "call to be treated as a real V element")
    p.add_argument("--pfam-hmm", default="/programs/PfamScan/db/Pfam-A.hmm",
                   help="Pfam-A.hmm to pull the V-set/Ig_3/ig models from")
    p.add_argument("--hmmer-bin", default="/programs/hmmer-3.4/bin",
                   help="Directory holding hmmfetch and hmmsearch ('' = use $PATH)")
    p.add_argument("--max-vd-gap", type=int, default=20000,
                   help="A flanking D cluster further than this from the V array is "
                        "not trusted as the D end (default 20000). The gap is 5-6 kb "
                        "in a clean locus; a much larger one means the cluster is an "
                        "orphan or sits on the wrong side")
    p.add_argument("--patchwork-dir", default=None,
                   help="PatchWorkPlot output directory holding pairwise_alignments/ "
                        "(default: sibling of --dotplot-config). Haplotypes left "
                        "without a trusted D cluster get their D end from flank "
                        "synteny against the ones that have it; --no-synteny skips it")
    p.add_argument("--no-synteny", action="store_true",
                   help="Do not fall back to flank synteny for the D end")
    p.add_argument("--d-end", default=None,
                   help="Manual overrides, e.g. '366494=high,365337=low'. Wins over "
                        "both the D cluster and synteny")
    p.add_argument("--n-proximal", type=int, default=1,
                   help="How many V elements from the D end to flag per individual")
    p.add_argument("-c", "--cores", type=int, default=8, help="Threads for clustalo and iqtree2")
    p.add_argument("--model", default="GTR+F+G4",
                   help="IQ-TREE substitution model; 'MFP' runs ModelFinder instead")
    p.add_argument("--bootstrap", type=int, default=0,
                   help="Ultrafast bootstrap replicates (0 = none)")
    p.add_argument("--redo", action="store_true",
                   help="Re-run clustalo and iqtree2 even if their output exists")
    p.add_argument("--fasta-only", action="store_true",
                   help="Write the FASTA and metadata, then stop")
    return p.parse_args()


# ---------------------------------------------------------------------------
# scope: which individual x contig pairs are in the panel
# ---------------------------------------------------------------------------

def read_scope(config_path, input_dir, locus):
    """One row per panel entry: Order, Species, Haplotype, Contig, Label.

    SampleID in these configs is `{Haplotype}.{Contig}`; Order/Species come from
    the Fasta path, which is {input_dir}/{Order}/{Species}/{Haplotype}/...
    """
    cfg = pd.read_csv(config_path)
    for col in ("SampleID", "Fasta"):
        if col not in cfg.columns:
            sys.exit(f"{config_path}: missing required column '{col}'")

    rows = []
    for _, r in cfg.iterrows():
        fasta = str(r["Fasta"])
        parts = os.path.normpath(fasta).split(os.sep)
        try:
            # ... / Order / Species / Haplotype / refined_ig_loci / igloci_fasta / x.fasta
            hap_idx = parts.index("refined_ig_loci") - 1
        except ValueError:
            sys.exit(f"{config_path}: cannot locate haplotype in Fasta path {fasta}")
        haplotype, species, order = parts[hap_idx], parts[hap_idx - 1], parts[hap_idx - 2]

        sample_id = str(r["SampleID"])
        contig = sample_id[len(haplotype) + 1:] if sample_id.startswith(haplotype + ".") else None
        if not contig:
            # fall back to the contig embedded in the FASTA name: {locus}_{contig}_{n}Vs.fasta
            m = re.match(rf"{locus}_(.+)_\d+Vs\.fasta$", parts[-1])
            if not m:
                sys.exit(f"{config_path}: cannot determine contig for SampleID {sample_id}")
            contig = m.group(1)

        rows.append({
            "Order": order,
            "Species": species,
            "Haplotype": haplotype,
            "Contig": contig,
            "Source": f"{order}/{species}/{haplotype}",
            "PanelLabel": str(r.get("Label", haplotype)).replace("\n", " "),
            "Individual": short_name(haplotype),
        })

    scope = pd.DataFrame(rows)
    dup = scope["Individual"].duplicated(keep=False)
    if dup.any():
        # keep the short names unique even if two haplotypes of one bird are shown
        scope.loc[dup, "Individual"] = scope.loc[dup, "Haplotype"]
    return scope


def short_name(haplotype):
    """`A.woodhouseii_AW_365326_pri` -> `365326`; anything else -> unchanged."""
    m = re.search(r"(\d{4,})(?:_(?:pri|alt|hic))?$", haplotype, re.IGNORECASE)
    return m.group(1) if m else haplotype


# ---------------------------------------------------------------------------
# genes
# ---------------------------------------------------------------------------

def load_genes(gene_list, scope, locus, keep_unfiltered):
    usecols = ["Source", "GeneType", "Contig", "Pos", "Strand", "Sequence",
               "Productive", "Locus", "Heptamer", "Nonamer", "Passes Filtering"]
    gl = pd.read_csv(gene_list, usecols=usecols, low_memory=False)
    gl = gl[(gl["Locus"] == locus) & (gl["GeneType"] == "V")].copy()

    wanted = set(zip(scope["Source"], scope["Contig"]))
    gl = gl[[ (s, c) in wanted for s, c in zip(gl["Source"], gl["Contig"]) ]].copy()
    if gl.empty:
        sys.exit("No V genes matched the dot plot scope -- check --gene-list and --locus")

    gl["Pos"] = gl["Pos"].astype(int)
    gl["Productive"] = gl["Productive"].astype(str).str.strip().eq("True")
    gl["PassesFiltering"] = gl["Passes Filtering"].astype(str).str.strip().eq("True")
    gl["HasRSS"] = gl["Heptamer"].notna() & gl["Heptamer"].astype(str).str.strip().ne("")

    dropped = int((~gl["PassesFiltering"]).sum())
    if not keep_unfiltered:
        gl = gl[gl["PassesFiltering"]].copy()

    gl = gl.merge(scope[["Source", "Contig", "Individual", "PanelLabel", "Haplotype"]],
                  on=["Source", "Contig"], how="left")
    return gl.sort_values(["Individual", "Pos"]).reset_index(drop=True), dropped


# ---------------------------------------------------------------------------
# Ig domain check
# ---------------------------------------------------------------------------

CODONS = {}
for _i, _c in enumerate(
        [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]):
    CODONS[_c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[_i]


def _translate(seq, frame):
    s = seq.upper()[frame:]
    return "".join(CODONS.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def ig_domain_filter(genes, outdir, label, pfam_hmm, hmmer_bin, min_bits, cores):
    """Drop calls that carry no immunoglobulin domain.

    gene_list.csv's `Productive` column is an ORF check, not a domain check, so
    a long non-Ig ORF inside the locus is written out as a V gene. In the
    Woodhouse's scrub-jay panel 595 of 1450 calls (41%) are like this: they are
    internally homologous (88% identity over their own 234 bp core, so not
    assembly noise) but share no core homology with the real V genes, carry 1 of
    the 29 RSS, and are not a known repeat. Clustal Omega cannot align the two
    families together, and IQ-TREE then reports the mis-alignment as 5-7
    substitutions/site stems -- which is what made the first tree unreadable.

    The test is the Pfam V-set / Ig_3 / ig models against all three forward
    reading frames (frames, not just the annotated one, so a frameshifted
    pseudogene still scores). Separation is clean rather than marginal: in that
    panel every real V element scored >= 28.6 bits and nothing else scored above
    8.1, and the result agreed with an independent tree-topology split on
    1447 of 1450 calls.
    """
    hmm = os.path.join(outdir, "ig_domains.hmm")
    prot = os.path.join(outdir, label + "_frames.faa")
    dom = os.path.join(outdir, label + "_igdomain.domtbl")
    fetch = os.path.join(hmmer_bin, "hmmfetch") if hmmer_bin else "hmmfetch"
    search = os.path.join(hmmer_bin, "hmmsearch") if hmmer_bin else "hmmsearch"

    with open(hmm, "w") as out:
        for model in ("V-set", "Ig_3", "ig"):
            res = subprocess.run([fetch, pfam_hmm, model],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if res.returncode == 0:
                out.write(res.stdout.decode())
            else:
                print(f"  warning: could not fetch {model} from {pfam_hmm}")
    if os.path.getsize(hmm) == 0:
        sys.exit(f"no Ig models fetched from {pfam_hmm}; pass --pfam-hmm or --no-ig-filter")

    with open(prot, "w") as out:
        for tip, seq in zip(genes["TipLabel"], genes["Sequence"]):
            for frame in (0, 1, 2):
                out.write(f">{tip}|f{frame}\n{_translate(str(seq), frame)}\n")

    run([search, "--max", "-E", "10", "--domtblout", dom,
         "--cpu", str(cores), hmm, prot],
        os.path.join(outdir, label + "_igdomain.log"))

    best = {}
    with open(dom) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            field = line.split()
            tip = field[0].rsplit("|f", 1)[0]
            best[tip] = max(best.get(tip, 0.0), float(field[7]))

    genes = genes.copy()
    genes["IgBits"] = [best.get(t, 0.0) for t in genes["TipLabel"]]
    keep = genes["IgBits"] >= min_bits
    report = (f"{int((~keep).sum())} of {len(genes)} calls carry no Ig domain "
              f"(bitscore < {min_bits:g}) and were dropped; "
              f"{int(keep.sum())} real V elements retained")
    return genes[keep].reset_index(drop=True), report


# ---------------------------------------------------------------------------
# D cluster orientation
# ---------------------------------------------------------------------------

def d_cluster_anchor(input_dir, source, contig, first_v, last_v):
    """Return (anchor_pos, end) for the D cluster flanking this V array.

    end is 'low' (D at lower coordinates than the V array) or 'high'. Returns
    (None, None) when IGHD.csv has no D candidates flanking this contig's V
    array -- typically a locus split across contigs, with D on the sister one.
    """
    path = os.path.join(input_dir, source, "IGHD.csv")
    if not os.path.exists(path):
        return None, None
    d = pd.read_csv(path)
    col = "Location Relative to V-Cluster"
    if col not in d.columns:
        return None, None
    d = d[(d["Contig"] == contig) & (d[col].isin(["upstream", "downstream"]))].copy()
    if d.empty:
        return None, None
    d["Pos"] = d["Pos"].astype(int)

    cands = []
    up = d[d[col] == "upstream"]
    if not up.empty:
        anchor = int(up["Pos"].max())
        cands.append((abs(first_v - anchor), anchor, "low", len(up)))
    down = d[d[col] == "downstream"]
    if not down.empty:
        anchor = int(down["Pos"].min())
        cands.append((abs(anchor - last_v), anchor, "high", len(down)))

    # with D candidates on both flanks, trust the cluster nearer the V array
    _, anchor, end, _ = min(cands)
    return anchor, end


def locus_window(input_dir, source, contig, locus):
    """(start, end) of the refined locus on this contig, in contig coordinates."""
    path = os.path.join(input_dir, source, "refined_ig_loci", "summary.csv")
    if not os.path.exists(path):
        return None
    s = pd.read_csv(path)
    s = s[(s["Locus"] == locus) & (s["Contig"] == contig)]
    if s.empty:
        return None
    return int(s["StartPos"].iloc[0]), int(s["EndPos"].iloc[0])


def _pair_anchors(pw_dir, a, b, min_len=400):
    """Long LASTZ anchors between two panel entries, as (pos_a, pos_b, length).

    Coordinates are locus-FASTA coordinates, which is what the pairwise TSVs
    carry. Returns None when the pair was not aligned.
    """
    d = os.path.join(pw_dir, "pairwise_alignments")
    for name, swap in ((f"pair_{a}_{b}.tsv", False), (f"pair_{b}_{a}.tsv", True)):
        path = os.path.join(d, name)
        if not os.path.exists(path):
            continue
        out = []
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    length = int(row["length1"])
                    m1 = (int(row["start1"]) + int(row["end1"])) / 2
                    m2 = (int(row["start2+"]) + int(row["end2+"])) / 2
                except (KeyError, ValueError):
                    continue
                if length < min_len:
                    continue
                out.append((m2, m1, length) if swap else (m1, m2, length))
        return out
    return None


def synteny_d_end(pw_dir, frames, known, min_ratio=2.0):
    """Infer the D end of every unanchored entry from the flanks of anchored ones.

    The V array itself is too repetitive to give a dot plot diagonal -- every V
    hits every other V -- but the unique sequence flanking the array is not. So
    the vote only counts alignments that start in an anchored bird's D-side
    flank, and asks which flank of the query they land in.
    """
    out, report = {}, []
    for q, qf in frames.items():
        if q in known or qf is None:
            continue
        low = high = 0
        for r, end in known.items():
            rf = frames.get(r)
            if rf is None:
                continue
            lo_r, hi_r = (0, rf["vmin"]) if end == "low" else (rf["vmax"], rf["length"])
            anchors = _pair_anchors(pw_dir, rf["sample_id"], qf["sample_id"])
            if not anchors:
                continue
            for m1, m2, length in anchors:
                if not lo_r <= m1 <= hi_r:
                    continue
                if m2 < qf["vmin"]:
                    low += length
                elif m2 > qf["vmax"]:
                    high += length
        best = max(low, high)
        other = min(low, high)
        if best and (other == 0 or best / other >= min_ratio):
            out[q] = "low" if low > high else "high"
        report.append((q, low, high, out.get(q)))
    return out, report


def add_d_proximity(genes, input_dir, n_proximal, locus="IGH", max_vd_gap=20000,
                    pw_dir=None, overrides=None):
    genes["DProxRank"] = pd.NA
    genes["DEnd"] = pd.NA
    genes["DAnchor"] = pd.NA
    genes["VDGapBp"] = pd.NA

    genes["DEndSource"] = pd.NA
    overrides = overrides or {}

    # pass 1: the D cluster, where it sits plausibly close to the array
    plan, frames, known = {}, {}, {}
    for (source, contig), g in genes.groupby(["Source", "Contig"], sort=False):
        indiv = str(g["Individual"].iloc[0])
        first_v, last_v = int(g["Pos"].min()), int(g["Pos"].max())
        anchor, end = d_cluster_anchor(input_dir, source, contig, first_v, last_v)
        gap = None
        if anchor is not None:
            gap = int((g["Pos"] - anchor).abs().min())
            if gap > max_vd_gap:          # orphan cluster, or the wrong side
                anchor, end = None, None
        plan[(source, contig)] = dict(indiv=indiv, anchor=anchor, end=end, gap=gap,
                                      src="D cluster" if end else None,
                                      first_v=first_v, last_v=last_v)
        win = locus_window(input_dir, source, contig, locus)
        if win:
            frames[indiv] = dict(sample_id=f"{os.path.basename(source)}.{contig}",
                                 vmin=first_v - win[0], vmax=last_v - win[0],
                                 length=win[1] - win[0] + 1)
        else:
            frames[indiv] = None
        if end:
            known[indiv] = end

    # pass 2: flank synteny for whatever pass 1 left unanchored
    syn_report = []
    if pw_dir and known:
        inferred, syn_report = synteny_d_end(pw_dir, frames, known)
        for key, pl in plan.items():
            if pl["end"] is None and pl["indiv"] in inferred:
                pl["end"] = inferred[pl["indiv"]]
                pl["src"] = "synteny"

    # pass 3: manual overrides win over both
    for pl in plan.values():
        if pl["indiv"] in overrides:
            pl["end"] = overrides[pl["indiv"]]
            pl["src"] = "manual"

    report = []
    for (source, contig), g in genes.groupby(["Source", "Contig"], sort=False):
        pl = plan[(source, contig)]
        indiv, end = pl["indiv"], pl["end"]
        if end is None:
            report.append((indiv, contig, len(g), None, None, None))
            continue
        if pl["src"] == "D cluster":
            anchor = pl["anchor"]
        else:
            # no usable D coordinate: rank from the array end synteny points at
            anchor = pl["first_v"] if end == "low" else pl["last_v"]
        dist = (g["Pos"] - anchor).abs()
        rank = dist.rank(method="first").astype(int)
        genes.loc[g.index, "DProxRank"] = rank
        genes.loc[g.index, "DEnd"] = end
        genes.loc[g.index, "DAnchor"] = anchor
        genes.loc[g.index, "DEndSource"] = pl["src"]
        if pl["src"] == "D cluster":
            genes.loc[g.index, "VDGapBp"] = int(dist.min())
        nearest = g.loc[rank.idxmin()]
        report.append((indiv, contig, len(g), end, anchor,
                       (int(nearest["Pos"]), bool(nearest["Productive"]),
                        bool(nearest["HasRSS"]), int(dist.min()), pl["src"])))

    genes["DProxRank"] = pd.to_numeric(genes["DProxRank"], errors="coerce").astype("Int64")
    genes["IsDProximal"] = genes["DProxRank"].notna() & (genes["DProxRank"] <= n_proximal)

    # the most D-proximal *functional* element: what the reviewer asked about
    genes["IsDProximalProd"] = False
    prod = genes[genes["Productive"] & genes["DProxRank"].notna()]
    for _, g in prod.groupby(["Source", "Contig"], sort=False):
        keep = g.nsmallest(n_proximal, "DProxRank").index
        genes.loc[keep, "IsDProximalProd"] = True
    return genes, report, syn_report


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

def add_sequence_sharing(genes):
    """Group exactly identical V sequences and count how many birds carry each.

    The cleanest answer to "can individual V elements be mapped across
    individuals?" does not need a tree at all: an element whose sequence is
    identical in several birds is the same element.
    """
    key = genes["Sequence"].astype(str).str.upper()
    groups = {s: i + 1 for i, s in enumerate(sorted(key.unique()))}
    genes["SeqGroup"] = key.map(groups)
    n_ind = genes.groupby("SeqGroup")["Individual"].nunique()
    n_cop = genes.groupby("SeqGroup")["Individual"].size()
    genes["NIndivWithSeq"] = genes["SeqGroup"].map(n_ind)
    genes["NCopiesOfSeq"] = genes["SeqGroup"].map(n_cop)
    genes["SharedAcrossIndiv"] = genes["NIndivWithSeq"] > 1

    shared = int((n_ind > 1).sum())
    report = [
        f"{len(groups)} distinct V sequences among {len(genes)} elements",
        f"  {shared} sequences are identical in 2 or more individuals "
        f"({int(genes['SharedAcrossIndiv'].sum())} elements, "
        f"{100 * genes['SharedAcrossIndiv'].mean():.1f}%)",
        f"  most widely shared sequence is identical in {int(n_ind.max())} "
        f"of {genes['Individual'].nunique()} individuals",
    ]
    return genes, report


def make_labels(genes):
    strand_tag = genes["Strand"].map(lambda s: "F" if str(s) == "+" else "R")
    genes["TipLabel"] = genes["Individual"].astype(str) + "_" + genes["Pos"].astype(str) + "_" + strand_tag
    if genes["TipLabel"].duplicated().any():
        genes["TipLabel"] = genes["TipLabel"] + "_" + genes.groupby("TipLabel").cumcount().astype(str)
    return genes


def write_fasta(genes, path):
    with open(path, "w") as fh:
        for _, r in genes.iterrows():
            fh.write(f">{r['TipLabel']}\n{str(r['Sequence']).upper()}\n")


def run(cmd, log_path):
    print("  $ " + " ".join(str(c) for c in cmd), flush=True)
    with open(log_path, "w") as log:
        res = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        sys.exit(f"command failed (exit {res.returncode}); see {log_path}")


def main():
    args = parse_args()
    gene_list = args.gene_list or os.path.join(args.input_dir, "gene_list.csv")
    os.makedirs(args.outdir, exist_ok=True)

    scope = read_scope(args.dotplot_config, args.input_dir, args.locus)
    print(f"Dot plot panel: {len(scope)} individual x contig entries", flush=True)

    genes, dropped = load_genes(gene_list, scope, args.locus, args.keep_unfiltered)
    genes = make_labels(genes)

    # Before anything positional: a call with no Ig domain is not a V element,
    # and leaving it in both wrecks the alignment and lets a non-V call be
    # ranked as the most D-proximal one.
    ig_report = None
    if not args.no_ig_filter:
        genes, ig_report = ig_domain_filter(
            genes, args.outdir, args.label, args.pfam_hmm, args.hmmer_bin,
            args.min_ig_bits, args.cores)

    pw_dir = args.patchwork_dir
    if pw_dir is None and not args.no_synteny:
        pw_dir = os.path.join(os.path.dirname(os.path.abspath(args.dotplot_config)),
                              "patchworkplot")
    if args.no_synteny or not os.path.isdir(os.path.join(pw_dir or "", "pairwise_alignments")):
        if not args.no_synteny and pw_dir:
            print(f"note: no pairwise_alignments under {pw_dir}; "
                  f"skipping the synteny fallback for the D end")
        pw_dir = None

    overrides = {}
    if args.d_end:
        for item in args.d_end.split(","):
            k, _, v = item.partition("=")
            if v.strip() not in ("low", "high"):
                sys.exit(f"--d-end: '{item}' is not IND=low or IND=high")
            overrides[k.strip()] = v.strip()

    genes, report, syn_report = add_d_proximity(
        genes, args.input_dir, args.n_proximal, locus=args.locus,
        max_vd_gap=args.max_vd_gap, pw_dir=pw_dir, overrides=overrides)
    genes, share_report = add_sequence_sharing(genes)

    print(f"\n{len(genes)} {args.locus} V elements "
          f"({int(genes['Productive'].sum())} functional, "
          f"{int(genes['HasRSS'].sum())} with an RSS heptamer)")
    if not args.keep_unfiltered:
        print(f"  {dropped} excluded by Passes Filtering "
              f"(short or low-complexity; --keep-unfiltered retains them)")
    if ig_report:
        print(f"  {ig_report}")

    print("\nIdentical sequences across individuals:")
    for line in share_report:
        print("  " + line)

    if syn_report:
        print("\nD end from flank synteny (bp of a D-side flank landing in each end):")
        for indiv, low, high, call in syn_report:
            print(f"  {indiv:10s} low {low:9d}  high {high:9d}  -> "
                  f"{call if call else 'ambiguous, left unanchored'}")

    print("\nPer individual:")
    print(f"  {'indiv':10s} {'contig':22s} {'nV':>4s} {'Dend':>5s} {'V-D gap':>9s} {'from':>10s}  most D-proximal V")
    for indiv, contig, n, end, anchor, nearest in report:
        if nearest is None:
            print(f"  {indiv:10s} {contig:22s} {n:4d} {'-':>5s} {'-':>9s} {'-':>10s}  "
                  f"no usable D end")
        else:
            pos, prod, rss, gap, src = nearest
            gap_s = f"{gap/1000:8.1f}k" if src == "D cluster" else f"{'-':>9s}"
            print(f"  {indiv:10s} {contig:22s} {n:4d} {end:>5s} {gap_s} {src:>10s}  "
                  f"pos {pos} ({'functional' if prod else 'pseudo'}"
                  f"{', RSS' if rss else ''})")

    base = os.path.join(args.outdir, args.label)
    fasta, meta = base + ".fasta", base + "_metadata.tsv"
    write_fasta(genes, fasta)
    cols = ["TipLabel", "Individual", "PanelLabel", "Haplotype", "Contig", "Pos", "Strand",
            "Productive", "HasRSS", "PassesFiltering", "DProxRank", "DEnd", "IsDProximal",
            "IsDProximalProd", "DEndSource", "VDGapBp", "SeqGroup", "NIndivWithSeq", "NCopiesOfSeq",
            "SharedAcrossIndiv"]
    if "IgBits" in genes.columns:
        cols.insert(cols.index("PassesFiltering") + 1, "IgBits")
    genes[cols].to_csv(meta, sep="\t", index=False)
    print(f"\nwrote {fasta}\nwrote {meta}", flush=True)
    if args.fasta_only:
        return

    aln = base + "_aligned.fasta"
    if args.redo or not os.path.exists(aln):
        print("\nclustalo", flush=True)
        run(["clustalo", "-i", fasta, "-o", aln, "-t", "DNA", "--force",
             "--threads", str(args.cores)], base + "_clustalo.log")
    else:
        print(f"\nclustalo: {aln} exists, skipping (--redo to force)", flush=True)

    treefile = base + "_tree.treefile"
    if args.redo or not os.path.exists(treefile):
        print("\niqtree2", flush=True)
        cmd = ["iqtree2", "-s", aln, "--prefix", base + "_tree", "--redo",
               "-m", args.model, "-T", str(args.cores)]
        if args.bootstrap:
            cmd += ["-B", str(args.bootstrap)]
        run(cmd, base + "_iqtree.log")
    else:
        print(f"\niqtree2: {treefile} exists, skipping (--redo to force)", flush=True)

    print(f"\ntree: {treefile}", flush=True)


if __name__ == "__main__":
    main()
