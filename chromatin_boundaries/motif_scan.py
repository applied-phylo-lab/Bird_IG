#!/usr/bin/env python3
"""
Scan avian IGH/IGL loci, their flanks and matched genome-background windows for
CTCF-binding elements (CBEs) and for the transcription-factor motifs that make up
the chicken DIVAC element, then summarise density, orientation and clustering.

Motivation (reviewer request):
  * do CBEs mark the boundaries of the inversion-rich region, or the transition
    into the homopolymer-rich neighbourhood?
  * do inverted duplications carry CBEs and flip their orientation, so that CBE
    orientation is randomised in IGH but not in IGL?
  * does a CBE separate the J-proximal productive V genes from the pseudogene array?
  * are there DIVAC-like motif clusters (E-box / MEF2 / NF-kB / Ets / IRF) near the loci?

Everything is scored against two nulls, because CTCF-like 15-19mers are common by
chance: (a) random windows from the same assembly, (b) a dinucleotide-preserving
shuffle of each scanned region.

Inputs, all under INPUT_DIR (see docs/data_layout.md):
  summary_features.csv                              haplotype x locus x contig index
  bird_genome_paths.csv                             haplotype -> assembly FASTA (.fai required)
  {Order}/{Species}/{Hap}/refined_ig_loci/summary.csv   locus boundaries on the contig
  {Order}/{Species}/{Hap}/combined_genes_{Locus}_clean.txt   V gene positions / strand / Productive
  {Order}/{Species}/{Hap}/{Contig}_{Locus}.tsv      LASTZ self-alignment (inverted = strand2 '-')

Outputs (all TSV, written to --outdir):
  motif_hits.tsv.gz      one row per retained motif hit
  region_summary.tsv     density per haplotype x locus x zone, with control z-scores
  bins.tsv               per-bin CBE count/orientation, homopolymer fraction, GC, genes, inversion bp
  ctcf_orientation.tsv   binomial orientation-bias test per zone
  inversion_arms.tsv     CBEs inside inverted-repeat arms + mirrored-pair orientation test
  divac_clusters.tsv     windows carrying >= --divac-min-families DIVAC motif families
  boundary_test.tsv      CBE enrichment at inversion-region / V-array / productivity boundaries
"""

import argparse
import gzip
import os
import subprocess
import sys
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import binomtest, poisson, kstest

# ---------------------------------------------------------------- motif models

# JASPAR matrix -> (label, family). Families are what the DIVAC cluster test counts.
MOTIF_FAMILY = {
    "MA0139.1": ("CTCF_19mer", "CTCF"),
    "MA0139.2": ("CTCF_15mer", "CTCF"),
    "MA1930.2": ("CTCF_ext", "CTCF"),
    "MA0522.3": ("TCF3_Ebox", "EBOX"),
    "MA0052.4": ("MEF2A", "MEF2"),
    "MA0660.1": ("MEF2B", "MEF2"),
    "MA0105.4": ("NFKB1", "NFKB"),
    "MA0107.1": ("RELA", "NFKB"),
    "MA0098.3": ("ETS1", "ETS"),
    "MA0028.2": ("ELK1", "ETS"),
    "MA0080.5": ("SPI1", "ETS"),
    "MA1419.1": ("IRF4", "IRF"),
    "MA0050.2": ("IRF1", "IRF"),
}
DIVAC_FAMILIES = ["EBOX", "MEF2", "NFKB", "ETS", "IRF"]
# CTCF model used for every orientation / boundary test (the classic 19mer).
PRIMARY_CTCF = "CTCF_19mer"

BASES = "ACGT"
_COMP = str.maketrans("ACGTN", "TGCAN")
B2I = np.full(256, 4, dtype=np.int8)
for i, b in enumerate(BASES):
    B2I[ord(b)] = i
    B2I[ord(b.lower())] = i


def read_jaspar(path):
    """Return (matrix_id, name, 4 x w count matrix) from a single-matrix JASPAR file."""
    rows, mid, name = {}, None, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                parts = line[1:].split()
                mid, name = parts[0], parts[1] if len(parts) > 1 else parts[0]
            else:
                base = line[0]
                nums = line[line.index("[") + 1: line.index("]")].split()
                rows[base] = [float(x) for x in nums]
    counts = np.array([rows[b] for b in BASES], dtype=float)
    return mid, name, counts


def load_motifs(motif_dir):
    out = []
    for fn in sorted(os.listdir(motif_dir)):
        if not fn.endswith(".jaspar"):
            continue
        mid, name, counts = read_jaspar(os.path.join(motif_dir, fn))
        if mid not in MOTIF_FAMILY:
            print(f"[motifs] skipping unregistered matrix {mid} ({fn})", file=sys.stderr)
            continue
        label, family = MOTIF_FAMILY[mid]
        out.append(dict(matrix_id=mid, tf=name, label=label, family=family, counts=counts))
    if not out:
        sys.exit(f"no usable .jaspar matrices in {motif_dir}")
    return out


def log_odds(counts, bg, pseudo=0.8):
    n = counts.sum(axis=0)
    p = (counts + pseudo * bg[:, None]) / (n + pseudo)
    return np.log2(p / bg[:, None])


def score_threshold(lom, bg, pval, scale=100.0):
    """Smallest score t with P(score >= t) <= pval under the i.i.d. background."""
    ints = np.rint(lom * scale).astype(np.int64)
    dist = {0: 1.0}
    for j in range(ints.shape[1]):
        nd = defaultdict(float)
        for s, pr in dist.items():
            for b in range(4):
                nd[s + int(ints[b, j])] += pr * bg[b]
        dist = nd
    keys = np.array(sorted(dist), dtype=np.int64)
    probs = np.array([dist[int(k)] for k in keys])
    tail = np.cumsum(probs[::-1])[::-1]          # tail[i] = P(score >= keys[i])
    ok = np.nonzero(tail <= pval)[0]
    if len(ok) == 0:
        return float(keys[-1]) / scale, float(tail[-1])
    i = ok[0]
    return float(keys[i]) / scale, float(tail[i])


def rc_pwm(counts):
    """Reverse-complement a 4 x w count matrix (rows A,C,G,T)."""
    return counts[::-1, ::-1].copy()


def scan_sequence(idx, lom, thresh):
    """Score every window; return (positions, scores) above `thresh`, N-free only."""
    w = lom.shape[1]
    n = idx.size - w + 1
    if n <= 0:
        return np.empty(0, np.int64), np.empty(0, float)
    lom5 = np.vstack([lom, np.zeros((1, w))])     # row 4 = N, contributes 0
    scores = np.zeros(n)
    valid = np.ones(n, bool)
    for j in range(w):
        sl = idx[j: j + n]
        valid &= sl < 4
        scores += lom5[sl, j]
    hit = valid & (scores >= thresh)
    pos = np.nonzero(hit)[0]
    return pos, scores[pos]


def nms(pos, score, strand, w):
    """Keep the best-scoring hit per motif footprint, across both strands."""
    if pos.size == 0:
        return pos, score, strand
    order = np.argsort(-score, kind="stable")
    kept, occupied = [], []
    for i in order:
        p = pos[i]
        if all(abs(p - q) >= w for q in occupied):
            kept.append(i)
            occupied.append(p)
    kept = np.array(sorted(kept, key=lambda i: pos[i]))
    return pos[kept], score[kept], strand[kept]


def scan_region(seq, motifs, pval, bg=None):
    """Scan both strands of `seq` with every motif. Returns a DataFrame of hits."""
    idx = B2I[np.frombuffer(seq.encode(), dtype=np.uint8)]
    if bg is None:
        cnt = np.array([(idx == i).sum() for i in range(4)], dtype=float)
        bg = cnt / cnt.sum() if cnt.sum() else np.full(4, 0.25)
        bg = np.clip(bg, 1e-3, None)
        bg = bg / bg.sum()
    recs = []
    for m in motifs:
        w = m["counts"].shape[1]
        lom_f = log_odds(m["counts"], bg)
        lom_r = log_odds(rc_pwm(m["counts"]), bg)
        thresh, _ = score_threshold(lom_f, bg, pval)
        pf, sf = scan_sequence(idx, lom_f, thresh)
        pr, sr = scan_sequence(idx, lom_r, thresh)
        pos = np.concatenate([pf, pr])
        sc = np.concatenate([sf, sr])
        st = np.array(["+"] * pf.size + ["-"] * pr.size)
        pos, sc, st = nms(pos, sc, st, w)
        for p, s, t in zip(pos, sc, st):
            # Keep the matched sequence for every motif: a tandem repeat carrying
            # one match must not be read as many independent elements. Collapsing
            # on this is what separates a real cluster from a repeat array.
            sub = seq[int(p):int(p) + w]
            site = sub if t == "+" else sub.translate(_COMP)[::-1]
            recs.append((m["label"], m["family"], m["tf"], int(p), int(p) + w,
                         t, round(float(s), 3), site))
    return pd.DataFrame(recs, columns=["motif", "family", "tf", "rel_start", "rel_end",
                                       "strand", "score", "site"])


# ---------------------------------------------------------------- sequence I/O

def faidx(fasta, contig, start, end):
    """0-based half-open fetch via samtools faidx; returns upper-case sequence."""
    reg = f"{contig}:{start + 1}-{end}"
    out = subprocess.run(["samtools", "faidx", fasta, reg],
                         capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def read_fai(fasta):
    fai = fasta + ".fai"
    if not os.path.exists(fai):
        subprocess.run(["samtools", "faidx", fasta], check=True)
    df = pd.read_csv(fai, sep="\t", header=None, usecols=[0, 1], names=["contig", "length"])
    return dict(zip(df.contig, df.length))


def dinuc_shuffle(seq, rng):
    """Altschul-Erikson dinucleotide-preserving shuffle (Eulerian walk)."""
    seq = "".join(c if c in BASES else "A" for c in seq)
    if len(seq) < 3:
        return seq
    edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    # connect-and-retry: shuffle until every vertex can reach `last`
    for _ in range(50):
        for v in edges:
            rng.shuffle(edges[v])
        # pick each vertex's last out-edge as its tree edge toward `last`
        nxt = {v: edges[v][-1] for v in edges if v != last}
        ok = True
        for v in nxt:
            seen, u = set(), v
            while u != last and u in nxt and u not in seen:
                seen.add(u)
                u = nxt[u]
            if u != last:
                ok = False
                break
        if ok:
            break
    pool = {v: list(e) for v, e in edges.items()}
    out = [seq[0]]
    cur = seq[0]
    while pool.get(cur):
        cur = pool[cur].pop(0)
        out.append(cur)
    return "".join(out)


# ---------------------------------------------------------------- annotations

def homopolymer_fraction(seq, minrun=6):
    """Fraction of bases that sit inside a homopolymer run of >= minrun."""
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    if a.size == 0:
        return np.nan
    brk = np.nonzero(np.diff(a))[0] + 1
    starts = np.concatenate([[0], brk])
    ends = np.concatenate([brk, [a.size]])
    lens = ends - starts
    return float(lens[lens >= minrun].sum()) / a.size


def load_inversions(hap_dir, contig, locus, min_len):
    """Inverted self-alignment arms, in locus-local 0-based coordinates."""
    path = os.path.join(hap_dir, f"{contig}_{locus}.tsv")
    if not os.path.exists(path):
        return pd.DataFrame(columns=["a_start", "a_end", "b_start", "b_end", "length", "pid"])
    df = pd.read_csv(path, sep="\t")
    df.columns = [c.lstrip("#").rstrip("+") for c in df.columns]
    df = df[df["strand2"] == "-"].copy()
    if df.empty:
        return pd.DataFrame(columns=["a_start", "a_end", "b_start", "b_end", "length", "pid"])
    for c in ("start1", "end1", "start2", "end2"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["start1", "end1", "start2", "end2"])
    df["length"] = df[["length1", "length2"]].max(axis=1)
    df = df[df["length"] >= min_len]
    df["pid"] = pd.to_numeric(df["id%"].astype(str).str.rstrip("%"), errors="coerce")
    out = pd.DataFrame({
        "a_start": (df["start1"] - 1).astype(int), "a_end": df["end1"].astype(int),
        "b_start": (df["start2"] - 1).astype(int), "b_end": df["end2"].astype(int),
        "length": df["length"].astype(int), "pid": df["pid"],
    })
    # drop A-B / B-A duplicates and self-overlapping diagonals of zero span
    key = out.apply(lambda r: tuple(sorted([(r.a_start, r.a_end), (r.b_start, r.b_end)])), axis=1)
    return out.loc[~key.duplicated()].reset_index(drop=True)


def load_genes(hap_dir, locus, contig, start_pos, end_pos):
    """V genes on `contig` inside the locus, in locus-local 0-based coordinates.

    The combined_genes_* files can hold calls from other contigs, so filtering on
    contig (and on the locus span) is required, not optional.
    """
    path = os.path.join(hap_dir, f"combined_genes_{locus}_clean.txt")
    if not os.path.exists(path):
        return pd.DataFrame(columns=["rel_pos", "strand", "productive"])
    df = pd.read_csv(path, sep="\t")
    df = df[(df["GeneType"] == "V") & (df["Contig"].astype(str) == str(contig))].copy()
    df = df[(df["Pos"].astype(int) >= int(start_pos)) & (df["Pos"].astype(int) <= int(end_pos))]
    df["rel_pos"] = df["Pos"].astype(int) - int(start_pos)
    df["productive"] = df["Productive"].astype(str).str.lower().eq("true")
    return df[["rel_pos", "Strand", "productive"]].rename(columns={"Strand": "strand"}) \
             .sort_values("rel_pos").reset_index(drop=True)


def divac_windows(hits, seq_len, win, min_families, step=None):
    """Sliding windows holding >= min_families distinct DIVAC motif families.

    Returns the list of (start, n_families, n_motifs, families) for a greedy
    non-overlapping set, richest window first.
    """
    step = step or win // 2
    dv = hits[hits.family.isin(DIVAC_FAMILIES)]
    if not len(dv):
        return []
    pos = dv.rel_start.to_numpy()
    fam = dv.family.to_numpy()
    cand = []
    for b0 in range(0, max(1, seq_len), step):
        sel = (pos >= b0) & (pos < b0 + win)
        if not sel.any():
            continue
        fams = sorted(set(fam[sel]))
        if len(fams) >= min_families:
            cand.append((b0, len(fams), int(sel.sum()), ",".join(fams)))
    cand.sort(key=lambda t: (-t[1], -t[2]))
    kept, taken = [], []
    for c in cand:
        if all(not (c[0] < t1 and t0 < c[0] + win) for t0, t1 in taken):
            kept.append(c)
            taken.append((c[0], c[0] + win))
    return sorted(kept)


def load_d_genes(input_dir, source_key, hap_dir, contig, start_pos,
                 d_cluster_gap=20000):
    """D genes for this haplotype, in locus-local coordinates.

    Uses the manuscript's master D table (`bird_d_genes.csv`), falling back to the
    per-haplotype `IGHD.csv`. Both are threshold-swept, so this takes the strictest
    heptamer threshold that yields a call on this contig and reports that threshold
    alongside the calls.

    No assumption is made about which side of the V genes D lies on: in IGH the V
    genes sit on both sides of the D region, so "upstream" and "downstream" do not
    pick out a boundary.
    """
    empty = (dict(d_start=np.nan, d_end=np.nan, n_d=0, n_d_all=0,
                  d_threshold=np.nan), np.array([]))
    df = None
    master = os.path.join(input_dir, "bird_d_genes.csv")
    if os.path.exists(master):
        try:
            m = pd.read_csv(master)
            df = m[m["Source"].astype(str) == str(source_key)]
        except Exception:
            df = None
    if df is None or df.empty:
        path = os.path.join(hap_dir, "IGHD.csv")
        if not os.path.exists(path):
            return empty
        try:
            df = pd.read_csv(path)
        except Exception:
            return empty
    df = df[(df["GeneType"] == "D") & (df["Contig"].astype(str) == str(contig))].copy()
    if df.empty:
        return empty
    # `Heptamer Threshold` is a mismatch allowance against the consensus heptamer,
    # so the LOWEST value is the strictest set (0 = exact match). Genome-wide the
    # table holds 1623 calls at 0 and 5293 at 2. Taking the highest would pick the
    # loosest sweep: for the peregrine that is 284 calls spread over the whole
    # locus, against 15 compact ones at threshold 0.
    thr_col = "Heptamer Threshold"
    if thr_col in df.columns and df[thr_col].notna().any():
        for thr in sorted(df[thr_col].dropna().unique()):
            sub = df[df[thr_col] == thr]
            if not sub.empty:
                break
    else:
        sub, thr = df, np.nan
    pos = np.sort(sub["Pos"].astype(int).to_numpy() - int(start_pos))
    # Take the largest cluster rather than the min-to-max span: the red-winged
    # blackbird has 10 calls inside 0.5 kb around 216 kb and one stray at 347 kb,
    # and the span would otherwise draw a 130 kb "D block" that is mostly empty.
    if pos.size > 1:
        brk = np.nonzero(np.diff(pos) > d_cluster_gap)[0]
        groups = np.split(pos, brk + 1)
        pos_main = max(groups, key=len)
    else:
        pos_main = pos
    return (dict(d_start=float(pos_main.min()), d_end=float(pos_main.max()),
                 n_d=len(pos_main), n_d_all=len(pos),
                 d_threshold=float(thr) if thr_col in df.columns else np.nan),
            pos_main)


def load_j_gene(script_dir, hap, locus, contig, start_pos):
    """J position and D override from `j_genes.tsv`, in locus-local coordinates.

    Nothing under INPUT_DIR is typed J, so J anchors are supplied by that table
    with their provenance. `pos` can be negative when the contig is truncated
    short of the J, which is the case for the red-winged blackbird's IGH.
    """
    none = dict(j_pos=np.nan, j_strand="", use_d=True, j_source="")
    path = os.path.join(script_dir, "j_genes.tsv")
    if not os.path.exists(path):
        return none
    try:
        df = pd.read_csv(path, sep="\t", comment="#")
    except Exception:
        return none
    sub = df[(df.haplotype.astype(str) == str(hap)) &
             (df.locus.astype(str) == str(locus)) &
             (df.contig.astype(str) == str(contig))]
    if sub.empty:
        return none
    r = sub.iloc[0]
    return dict(j_pos=float(r["pos"]) - float(start_pos), j_strand=str(r["strand"]),
                use_d=bool(str(r["use_d"]).strip().upper() != "FALSE"),
                j_source=str(r["source"]))


def edge_bias(points, lo, hi):
    """Are `points` pushed toward the ends of the interval [lo, hi]?

    For each point, distance to the nearer end, scaled by half the interval, so a
    uniform scatter gives values uniform on [0, 1] and an edge-loaded one gives
    values near 0. Returns the mean, the KS p against uniform, and the values.
    """
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo or len(points) == 0:
        return np.nan, np.nan, np.array([])
    p = np.asarray(points, dtype=float)
    p = p[(p >= lo) & (p <= hi)]
    if p.size == 0:
        return np.nan, np.nan, np.array([])
    d = np.minimum(p - lo, hi - p) / ((hi - lo) / 2.0)
    ks = kstest(d, "uniform") if p.size >= 3 else None
    return float(d.mean()), (float(ks.pvalue) if ks is not None else np.nan), d


def inversion_rich_span(inv_merged, locus_len, binsize=2000, min_frac=0.25):
    """First and last bin in which inverted-repeat arms cover >= min_frac of the bin.

    Taking the outermost inverted arm instead would let one stray alignment define
    the region, so the span is set from a coverage threshold and the threshold is
    reported with it.
    """
    if not inv_merged or locus_len <= 0:
        return np.nan, np.nan
    nb = max(1, int(np.ceil(locus_len / binsize)))
    cov = np.zeros(nb)
    for s, e in inv_merged:
        s, e = max(0, s), min(locus_len, e)
        for b in range(int(s // binsize), int(min(nb - 1, e // binsize)) + 1):
            lo, hi = b * binsize, min((b + 1) * binsize, locus_len)
            cov[b] += max(0, min(e, hi) - max(s, lo))
    frac = cov / binsize
    hot = np.nonzero(frac >= min_frac)[0]
    if hot.size == 0:
        return np.nan, np.nan
    return float(hot[0] * binsize), float(min(locus_len, (hot[-1] + 1) * binsize))


def merge_intervals(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def covered_bp(intervals, lo, hi):
    return sum(max(0, min(e, hi) - max(s, lo)) for s, e in intervals)


# ---------------------------------------------------------------- per-task work

def process_locus(task):
    (order, species, hap, locus, contig, start_pos, end_pos, fasta,
     ctg_len, flank, pval, binsize, min_inv_len, divac_win, divac_min, seed,
     n_controls, control_size, motif_dir, inv_rich_frac, max_d_reach) = task

    motifs = load_motifs(motif_dir)
    rng = np.random.default_rng(seed)
    tag = f"{species}/{hap}/{locus}"

    # The D block can lie well beyond the locus (the red-winged blackbird's is
    # ~130 kb past the IGH V array), so widen the window to reach it.
    want_lo, want_hi = start_pos - flank, end_pos + flank
    _jprobe = load_j_gene(os.path.dirname(os.path.abspath(__file__)), hap, locus,
                          contig, start_pos)
    if locus == "IGH" and _jprobe["use_d"]:
        _d_probe, _dp = load_d_genes(_INPUT_DIR, f"{order}/{species}/{hap}",
                                     task_hap_dir(order, species, hap),
                                     contig, start_pos)
        if _dp.size:
            # cap the reach: a stray distant D call should not turn this into a
            # multi-megabase scan
            lo_d = start_pos + int(_dp.min()) - 10000
            hi_d = start_pos + int(_dp.max()) + 10000
            want_lo = min(want_lo, max(lo_d, start_pos - max_d_reach))
            want_hi = max(want_hi, min(hi_d, end_pos + max_d_reach))
    reg_lo = max(0, want_lo)
    reg_hi = min(ctg_len, want_hi)
    seq = faidx(fasta, contig, reg_lo, reg_hi)
    if len(seq) != reg_hi - reg_lo:
        print(f"[warn] {tag}: fetched {len(seq)} bp, expected {reg_hi - reg_lo}", file=sys.stderr)
        reg_hi = reg_lo + len(seq)

    # offsets: `rel` = relative to reg_lo; `loc` = relative to locus start
    loc_lo, loc_hi = start_pos - reg_lo, end_pos - reg_lo

    hits = scan_region(seq, motifs, pval)
    hits.insert(0, "locus", locus)
    hits.insert(0, "haplotype", hap)
    hits.insert(0, "species", species)
    hits.insert(0, "order", order)
    hits["contig"] = contig
    hits["contig_start"] = hits["rel_start"] + reg_lo
    hits["locus_rel"] = hits["rel_start"] - loc_lo
    hits["zone"] = np.where(hits["rel_start"] < loc_lo, "flank_left",
                     np.where(hits["rel_start"] >= loc_hi, "flank_right", "locus"))

    # ---- nulls -----------------------------------------------------------
    shuf = dinuc_shuffle(seq, rng)
    shuf_hits = scan_region(shuf, motifs, pval)
    shuf_counts = shuf_hits.groupby("motif").size() if len(shuf_hits) else pd.Series(dtype=int)

    ctrl_rows = []
    usable = {c: L for c, L in read_fai(fasta).items() if L >= control_size and c != contig}
    if usable and n_controls > 0:
        names = np.array(sorted(usable))
        wts = np.array([usable[c] for c in names], dtype=float)
        wts /= wts.sum()
        for k in range(n_controls):
            c = rng.choice(names, p=wts)
            s0 = int(rng.integers(0, usable[c] - control_size + 1))
            cseq = faidx(fasta, c, s0, s0 + control_size)
            if cseq.count("N") > 0.2 * len(cseq):
                continue
            ch = scan_region(cseq, motifs, pval)
            cc = ch.groupby("motif").size()
            ncl = len(divac_windows(ch, len(cseq), divac_win, divac_min))
            cd = ch.groupby("motif").site.nunique()
            for m in motifs:
                ctrl_rows.append(dict(control=k, contig=c, start=s0, length=len(cseq),
                                      motif=m["label"], n=int(cc.get(m["label"], 0)),
                                      n_distinct=int(cd.get(m["label"], 0)),
                                      n_divac_clusters=ncl))
    ctrl = pd.DataFrame(ctrl_rows)

    # ---- annotations -----------------------------------------------------
    hap_dir = task_hap_dir(order, species, hap)
    inv = load_inversions(hap_dir, contig, locus, min_inv_len)
    genes = load_genes(hap_dir, locus, contig, start_pos, end_pos)

    inv_arms = []
    for _, r in inv.iterrows():
        inv_arms += [(int(r.a_start), int(r.a_end)), (int(r.b_start), int(r.b_end))]
    inv_merged = merge_intervals(inv_arms)

    # inversion-rich region, from inverted-arm coverage rather than the outermost arm
    inv_rich = inversion_rich_span(inv_merged, loc_hi - loc_lo,
                                   binsize=binsize, min_frac=inv_rich_frac)
    jinfo = load_j_gene(os.path.dirname(os.path.abspath(__file__)), hap, locus,
                        contig, start_pos)
    if locus == "IGH" and jinfo["use_d"]:
        dinfo, d_pos = load_d_genes(_INPUT_DIR, f"{order}/{species}/{hap}", hap_dir,
                                    contig, start_pos)
    else:
        dinfo = dict(d_start=np.nan, d_end=np.nan, n_d=0, n_d_all=0,
                     d_threshold=np.nan)
        d_pos = np.array([])

    # ---- bins ------------------------------------------------------------
    ctcf = hits[hits.motif == PRIMARY_CTCF]
    bins = []
    for b0 in range(0, len(seq), binsize):
        b1 = min(b0 + binsize, len(seq))
        sub = ctcf[(ctcf.rel_start >= b0) & (ctcf.rel_start < b1)]
        bs = seq[b0:b1]
        gc = (bs.count("G") + bs.count("C")) / max(1, len(bs) - bs.count("N"))
        g = genes[(genes.rel_pos >= b0 - loc_lo) & (genes.rel_pos < b1 - loc_lo)]
        bins.append(dict(
            order=order, species=species, haplotype=hap, locus=locus, contig=contig,
            bin_contig_start=b0 + reg_lo, bin_contig_end=b1 + reg_lo,
            bin_locus_start=b0 - loc_lo, bin_locus_end=b1 - loc_lo,
            zone="locus" if (b0 >= loc_lo and b0 < loc_hi) else ("flank_left" if b0 < loc_lo else "flank_right"),
            n_ctcf=len(sub), n_ctcf_plus=int((sub.strand == "+").sum()),
            n_ctcf_minus=int((sub.strand == "-").sum()),
            hp_frac=homopolymer_fraction(bs), gc=gc,
            inv_bp=covered_bp(inv_merged, b0 - loc_lo, b1 - loc_lo),
            n_v=len(g), n_v_prod=int(g.productive.sum()) if len(g) else 0))
    bins = pd.DataFrame(bins)

    # ---- region summary --------------------------------------------------
    rows = []
    zone_len = {"locus": loc_hi - loc_lo, "flank_left": loc_lo, "flank_right": len(seq) - loc_hi}
    for m in motifs:
        lab = m["label"]
        mh = hits[hits.motif == lab]
        for zone, zlen in zone_len.items():
            sub = mh[mh.zone == zone]
            n = len(sub)
            # A tandem repeat carrying one CTCF-like 19-mer inflates the hit count
            # without adding independent elements, so count distinct matched
            # sequences too and give the density both ways.
            ndist = int(sub.site.nunique()) if "site" in sub else np.nan
            rows.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                             contig=contig, motif=lab, family=m["family"], tf=m["tf"],
                             zone=zone, length_bp=zlen, n_hits=n,
                             per_10kb=np.nan if zlen == 0 else 10000.0 * n / zlen,
                             n_distinct_sites=ndist,
                             distinct_per_10kb=np.nan if (zlen == 0 or not np.isfinite(ndist))
                                               else 10000.0 * ndist / zlen))
        # nulls, expressed as hits per 10 kb
        sh = int(shuf_counts.get(lab, 0))
        rows.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                         contig=contig, motif=lab, family=m["family"], tf=m["tf"],
                         zone="null_dinuc_shuffle", length_bp=len(seq), n_hits=sh,
                         per_10kb=10000.0 * sh / len(seq)))
        if len(ctrl):
            cm = ctrl[ctrl.motif == lab]
            d = 10000.0 * cm.n / cm.length
            rows.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                             contig=contig, motif=lab, family=m["family"], tf=m["tf"],
                             zone="null_genome_windows", length_bp=int(cm.length.sum()),
                             n_hits=int(cm.n.sum()), per_10kb=float(d.mean()),
                             null_sd_per_10kb=float(d.std(ddof=1)) if len(d) > 1 else np.nan,
                             n_distinct_sites=int(cm.n_distinct.sum()),
                             distinct_per_10kb=float((10000.0 * cm.n_distinct / cm.length).mean()),
                             null_sd_distinct_per_10kb=float((10000.0 * cm.n_distinct / cm.length).std(ddof=1))
                                 if len(cm) > 1 else np.nan,
                             n_control_windows=len(cm)))
    region = pd.DataFrame(rows)

    # ---- CTCF orientation bias ------------------------------------------
    orient = []
    for zone in ["locus", "flank_left", "flank_right"]:
        sub = ctcf[ctcf.zone == zone]
        nplus, nminus = int((sub.strand == "+").sum()), int((sub.strand == "-").sum())
        n = nplus + nminus
        # One vote per distinct matched sequence, so a repeat copied 20 times does
        # not get counted as 20 independently oriented CBEs.
        u = sub.drop_duplicates("site")
        up, um = int((u.strand == "+").sum()), int((u.strand == "-").sum())
        orient.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                           zone=zone, n_plus=nplus, n_minus=nminus,
                           frac_plus=np.nan if n == 0 else nplus / n,
                           binom_p=np.nan if n == 0 else binomtest(nplus, n, 0.5).pvalue,
                           n_distinct=up + um, distinct_plus=up, distinct_minus=um,
                           distinct_frac_plus=np.nan if up + um == 0 else up / (up + um),
                           distinct_binom_p=np.nan if up + um == 0
                                            else binomtest(up, up + um, 0.5).pvalue))
    orient = pd.DataFrame(orient)

    # ---- CBEs on inverted-repeat arms, and mirrored-pair orientation -----
    arm_rows = []
    # Reviewer's question 2: an inverted duplication that carried a CBE should show
    # it again in the partner arm, at the mirrored offset and on the opposite strand.
    # LASTZ reports strand2 '-' with start2/end2 on the plus strand, so offset u from
    # a_start aligns to b_end - u. Only non-overlapping arm pairs are usable: many
    # calls are hairpin diagonals whose arms overlap, and an overlap makes both arms
    # report the same hit, which would fake a same-strand "pair".
    flip_same = flip_opp = 0
    n_pairs_testable = n_cbe_mirrored = n_cbe_unmirrored = 0
    mirror_tol = 50
    for i, r in inv.iterrows():
        armhits = {}
        for which, (s, e) in (("a", (r.a_start, r.a_end)), ("b", (r.b_start, r.b_end))):
            sub = ctcf[(ctcf.locus_rel >= s) & (ctcf.locus_rel < e)]
            armhits[which] = sub
            arm_rows.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                                 inv_id=i, arm=which, arm_start=int(s), arm_end=int(e),
                                 arm_len=int(e - s), pid=r.pid,
                                 n_ctcf=len(sub),
                                 n_plus=int((sub.strand == "+").sum()),
                                 n_minus=int((sub.strand == "-").sum())))
        overlaps = (r.a_end > r.b_start) and (r.b_end > r.a_start)
        if overlaps or not len(armhits["a"]):
            continue
        n_pairs_testable += 1
        bpos = armhits["b"].locus_rel.to_numpy()
        bstr = armhits["b"].strand.to_numpy()
        for _, ha in armhits["a"].iterrows():
            want = r.b_end - (ha.locus_rel - r.a_start)
            near = np.nonzero(np.abs(bpos - want) <= mirror_tol)[0]
            if near.size == 0:
                n_cbe_unmirrored += 1
                continue
            n_cbe_mirrored += 1
            if bstr[near[0]] == ha.strand:
                flip_same += 1
            else:
                flip_opp += 1
    arms = pd.DataFrame(arm_rows)

    # CBE density inside vs outside the inverted-repeat arms, within the locus
    arm_bp = covered_bp(inv_merged, 0, loc_hi - loc_lo)
    loc_bp = loc_hi - loc_lo
    in_arm = np.zeros(len(ctcf), bool)
    if len(ctcf) and inv_merged:
        cl = ctcf.locus_rel.to_numpy()
        for s, e in inv_merged:
            in_arm |= (cl >= s) & (cl < e)
    n_in = int(in_arm.sum())
    n_out = int(((ctcf.zone == "locus").to_numpy() & ~in_arm).sum())
    out_bp = loc_bp - arm_bp
    arm_stat = pd.DataFrame([dict(
        order=order, species=species, haplotype=hap, locus=locus,
        n_inv_pairs=len(inv), arm_bp=arm_bp, nonarm_bp=out_bp, locus_bp=loc_bp,
        n_cbe_in_arms=n_in, n_cbe_outside_arms=n_out,
        cbe_per_10kb_in_arms=np.nan if arm_bp == 0 else 10000.0 * n_in / arm_bp,
        cbe_per_10kb_outside_arms=np.nan if out_bp <= 0 else 10000.0 * n_out / out_bp,
        n_pairs_nonoverlapping_with_cbe=n_pairs_testable,
        n_cbe_mirrored_in_partner=n_cbe_mirrored,
        n_cbe_not_mirrored=n_cbe_unmirrored,
        mirrored_strand_opposite=flip_opp, mirrored_strand_same=flip_same,
        flip_binom_p=np.nan if (flip_same + flip_opp) == 0
                     else binomtest(flip_opp, flip_same + flip_opp, 0.5).pvalue)])

    # ---- DIVAC-like clusters --------------------------------------------
    cl = divac_windows(hits, len(seq), divac_win, divac_min)
    clusters = pd.DataFrame([dict(
        order=order, species=species, haplotype=hap, locus=locus, contig=contig,
        win_contig_start=b0 + reg_lo, win_contig_end=min(b0 + divac_win, len(seq)) + reg_lo,
        win_locus_start=b0 - loc_lo,
        zone="locus" if (loc_lo <= b0 < loc_hi) else ("flank_left" if b0 < loc_lo else "flank_right"),
        n_families=nf, families=fams, n_motifs=nm) for b0, nf, nm, fams in cl])

    # Cluster rate against the genome background, so the raw count means something:
    # with 5 families and a 1.9 kb window, 4-family windows are not rare by chance.
    if len(ctrl):
        per_win = ctrl.drop_duplicates("control")[["length", "n_divac_clusters"]]
        ctrl_rate = 1e6 * per_win.n_divac_clusters.sum() / per_win.length.sum()
        ctrl_sd = float((1e6 * per_win.n_divac_clusters / per_win.length).std(ddof=1)) \
            if len(per_win) > 1 else np.nan
    else:
        ctrl_rate = ctrl_sd = np.nan
    divac_rate = pd.DataFrame([dict(
        order=order, species=species, haplotype=hap, locus=locus,
        divac_window=divac_win, min_families=divac_min,
        n_clusters_locus=int((clusters.zone == "locus").sum()) if len(clusters) else 0,
        n_clusters_region=len(clusters), region_bp=len(seq), locus_bp=loc_hi - loc_lo,
        clusters_per_Mb_locus=np.nan if loc_hi == loc_lo
            else 1e6 * (int((clusters.zone == "locus").sum()) if len(clusters) else 0) / (loc_hi - loc_lo),
        clusters_per_Mb_region=1e6 * len(clusters) / len(seq),
        clusters_per_Mb_genome_null=ctrl_rate, genome_null_sd=ctrl_sd)])

    # ---- boundary tests --------------------------------------------------
    bt = []

    def nearest(points, target):
        if len(points) == 0 or not np.isfinite(target):
            return np.nan
        return float(np.min(np.abs(np.asarray(points) - target)))

    cpos = ctcf.locus_rel.to_numpy()
    anchors = {}
    if np.isfinite(inv_rich[0]):
        anchors["inv_region_start"] = inv_rich[0]
        anchors["inv_region_end"] = inv_rich[1]
    if len(genes):
        anchors["v_array_start"] = float(genes.rel_pos.min())
        anchors["v_array_end"] = float(genes.rel_pos.max())
        prod = genes[genes.productive]
        if len(prod):
            anchors["prod_v_block_start"] = float(prod.rel_pos.min())
            anchors["prod_v_block_end"] = float(prod.rel_pos.max())
    # Null: nearest-CBE distance from random positions inside the locus. The locus
    # boundaries are themselves derived from the V array, so an anchor that happens
    # to sit near a CBE only means something against this within-locus expectation.
    nperm = 10000
    if len(cpos) and loc_hi > loc_lo:
        rpos = rng.integers(0, loc_hi - loc_lo, size=nperm)
        null_d = np.min(np.abs(rpos[:, None] - cpos[None, :]), axis=1).astype(float)
    else:
        null_d = np.array([np.nan])
    n_null = int(np.isfinite(null_d).sum())
    for name, a in anchors.items():
        d = nearest(cpos, a)
        bt.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                       anchor=name, anchor_locus_pos=a,
                       nearest_ctcf_bp=d,
                       null_median_nearest_bp=float(np.nanmedian(null_d)),
                       perm_p=np.nan if (not np.isfinite(d) or n_null == 0)
                              else float((np.nansum(null_d <= d) + 1) / (n_null + 1)),
                       n_ctcf_within_5kb=int(np.sum(np.abs(cpos - a) <= 5000)) if len(cpos) else 0))
    bt = pd.DataFrame(bt)

    # ---- per-locus map, for the positional figure ------------------------
    locus_map = pd.DataFrame([dict(
        order=order, species=species, haplotype=hap, locus=locus, contig=contig,
        locus_bp=loc_hi - loc_lo,
        flank_left_bp=loc_lo, flank_right_bp=len(seq) - loc_hi,
        inv_rich_start=inv_rich[0], inv_rich_end=inv_rich[1],
        inv_rich_frac_threshold=inv_rich_frac,
        v_start=float(genes.rel_pos.min()) if len(genes) else np.nan,
        v_end=float(genes.rel_pos.max()) if len(genes) else np.nan,
        n_v=len(genes), n_v_prod=int(genes.productive.sum()) if len(genes) else 0,
        **dinfo, **jinfo)])

    # ---- boundary enrichment: are CBEs closer to the inversion-region edges
    #      than chance, counting hits within a window of each edge? -----------
    be = []
    anchors2 = {"inv_rich_start": inv_rich[0], "inv_rich_end": inv_rich[1],
                "v_array_start": locus_map.v_start.iloc[0],
                "v_array_end": locus_map.v_end.iloc[0]}
    # Each edge of the D block is a candidate V/D junction. V genes flank D on
    # both sides in IGH, so both edges are tested rather than one "gap".
    if np.isfinite(dinfo["d_start"]):
        anchors2["d_block_start"] = dinfo["d_start"]
        anchors2["d_block_end"] = dinfo["d_end"]
    if np.isfinite(jinfo["j_pos"]):
        anchors2["j_gene"] = jinfo["j_pos"]
    halfwin = 2000
    # The null is "these CBEs spread uniformly over the whole scanned window", not
    # over the locus: the D block can lie outside the locus entirely (the
    # blackbird's is ~130 kb past it), and a locus-only null gives such an anchor a
    # negative expected count. Collapse tandem copies first, so a repeat array that
    # happens to sit near an edge cannot look like a cluster of CBEs marking it.
    cl_all = ctcf.drop_duplicates("site").rel_start.to_numpy()
    cl_raw = ctcf.rel_start.to_numpy()
    span = len(seq)
    # The edge test below works inside the V array, so it needs the same positions
    # in LOCUS-local coordinates -- the two frames differ by the left flank.
    cl_locus = ctcf.drop_duplicates("site").locus_rel.to_numpy()
    for name, a_loc in anchors2.items():
        if not np.isfinite(a_loc) or span <= 0:
            continue
        a = a_loc + loc_lo                      # locus-local -> scanned-region
        if a < 0 or a > span:
            continue
        covered = max(0.0, min(a + halfwin, span) - max(a - halfwin, 0))
        obs = int(np.sum(np.abs(cl_all - a) <= halfwin))
        exp = len(cl_all) * covered / span
        be.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                       anchor=name, anchor_locus_pos=a_loc, halfwin_bp=halfwin,
                       n_cbe_region=len(cl_all), region_bp=span,
                       observed=obs, expected=round(exp, 3),
                       pois_p=np.nan if exp <= 0 else
                       float(1 - poisson.cdf(obs - 1, exp)),
                       observed_raw=int(np.sum(np.abs(cl_raw - a) <= halfwin)),
                       n_cbe_region_raw=len(cl_raw)))
    be = pd.DataFrame(be)

    # ---- are CBEs pushed to the ends of the V array? ----------------------
    eb = []
    v_lo = locus_map.v_start.iloc[0]
    v_hi = locus_map.v_end.iloc[0]
    for span_name, (lo, hi) in (("v_array", (v_lo, v_hi)),
                                ("inv_rich", (inv_rich[0], inv_rich[1]))):
        mean_d, ks_p, dvals = edge_bias(cl_locus, lo, hi)
        eb.append(dict(order=order, species=species, haplotype=hap, locus=locus,
                       span=span_name, span_start=lo, span_end=hi,
                       n_cbe_in_span=len(dvals),
                       mean_edge_dist=mean_d, ks_p_vs_uniform=ks_p))
    eb = pd.DataFrame(eb)

    # the per-CBE values, so the pooled IGH vs IGL test can be done downstream
    mean_d, ks_p, dvals = edge_bias(cl_locus, v_lo, v_hi)
    ebv = pd.DataFrame(dict(order=order, species=species, haplotype=hap,
                            locus=locus, span="v_array", edge_dist=dvals)) \
        if len(dvals) else pd.DataFrame()

    print(f"[done] {tag}: region {len(seq)/1000:.0f} kb "
          f"(flank L/R {loc_lo/1000:.0f}/{(len(seq)-loc_hi)/1000:.0f} kb), "
          f"{len(ctcf)} {PRIMARY_CTCF} hits, {len(inv)} inverted arms pairs, "
          f"{len(clusters)} DIVAC-like windows", file=sys.stderr)

    return dict(hits=hits, region=region, bins=bins, orient=orient,
                arms=arms, arm_stat=arm_stat, clusters=clusters,
                divac_rate=divac_rate, boundary=bt, locus_map=locus_map,
                boundary_enrich=be, edge_bias=eb, edge_bias_values=ebv)


# INPUT_DIR is process-global so the worker can rebuild haplotype paths cheaply.
_INPUT_DIR = None


def task_hap_dir(order, species, hap):
    return os.path.join(_INPUT_DIR, order, species, hap)


def _init(input_dir):
    global _INPUT_DIR
    _INPUT_DIR = input_dir


# ---------------------------------------------------------------------- driver

# Chosen to span the tree and the inversion gradient, and - except where noted -
# to have real flanking sequence on both sides of both loci, since a locus whose
# contig ends at the locus edge cannot answer a boundary question.
DEFAULT_PANEL = [
    # DIVAC / CTCF reference: chicken. IGH flanks 114 kb / 141 kb.
    "Landfowl/White_Leghorn_Layer_Chicken/bGalGal1_pri",
    # Requested, and the most inversion-rich IGH in the panel. Its IGH 5' flank is
    # only 1.8 kb (the contig starts there); the 3' flank is 341 kb, so the
    # locus-vs-flank contrast rests on the 3' side. No red-winged blackbird
    # haplotype has a usable IGH 5' flank.
    "Songbirds/RedWinged_Blackbird/bAgePho2_pri",
    "Doves/Rock_Dove/bColLiv1_pri",                   # IGH flanks 232 / 275 kb
    # Best available falcon: every other falcon IGH is truncated to 0 bp on one side.
    "Falcons/Peregrine_Falcon/bFalPer1_pri",          # IGH flanks  56 /  77 kb
    # Allen's, not Anna's: Anna's IGH starts at base 0 of its contig, so it has no
    # 5' flank at all. Allen's IGH flanks are 2.5 Mb / 450 kb.
    "Hummingbirds/Allens_Hummingbird/bSelSas1_pri",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input-dir", default="/local/storage/kav67/clean_birds",
                    help="INPUT_DIR holding the per-haplotype tree (default: %(default)s)")
    ap.add_argument("-s", "--summary", default=None,
                    help="summary_features.csv (default: INPUT_DIR/summary_features.csv)")
    ap.add_argument("-o", "--outdir", required=True, help="output directory")
    ap.add_argument("--motif-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "motifs"),
                    help="directory of single-matrix JASPAR files (default: %(default)s)")
    ap.add_argument("--panel", nargs="*", default=DEFAULT_PANEL,
                    help="Order/Species/Haplotype keys to scan (default: the 5-species panel)")
    ap.add_argument("--loci", nargs="*", default=["IGH", "IGL"])
    ap.add_argument("--flank", type=int, default=100000, help="bp of flank each side (clipped at contig ends)")
    ap.add_argument("--pval", type=float, default=1e-4, help="per-strand motif p-value threshold")
    ap.add_argument("--bin", type=int, default=2000, help="bin size for the density track")
    ap.add_argument("--min-inv-len", type=int, default=250, help="minimum inverted-arm length (matches the pipeline)")
    ap.add_argument("--divac-window", type=int, default=1900, help="DIVAC cluster window (bp); 1.9 kb = the minimal chicken DIVAC")
    ap.add_argument("--divac-min-families", type=int, default=4,
                    help="distinct DIVAC motif families needed to call a cluster")
    ap.add_argument("--inv-rich-frac", type=float, default=0.25,
                    help="inverted-arm coverage per bin needed to call a bin part of "
                         "the inversion-rich region (default: %(default)s)")
    ap.add_argument("--max-d-reach", type=int, default=300000,
                    help="furthest the window is widened past the locus to cover D "
                         "calls (default: %(default)s)")
    ap.add_argument("--controls", type=int, default=20, help="random genome windows per haplotype x locus")
    ap.add_argument("--control-size", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("-c", "--cores", type=int, default=4)
    args = ap.parse_args()

    input_dir = args.input_dir
    summary = args.summary or os.path.join(input_dir, "summary_features.csv")
    os.makedirs(args.outdir, exist_ok=True)

    gp = pd.read_csv(os.path.join(input_dir, "bird_genome_paths.csv"))
    genome = dict(zip(gp.Haplotype, gp.Genome))
    _ = summary  # kept for the shared -s flag; boundaries come from refined_ig_loci

    tasks = []
    for key in args.panel:
        order, species, hap = key.split("/")
        fasta = genome.get(key)
        if not fasta or not os.path.exists(fasta):
            print(f"[skip] {key}: no assembly FASTA", file=sys.stderr)
            continue
        ctg_len = read_fai(fasta)
        spath = os.path.join(input_dir, order, species, hap, "refined_ig_loci", "summary.csv")
        if not os.path.exists(spath):
            print(f"[skip] {key}: no refined_ig_loci/summary.csv", file=sys.stderr)
            continue
        loci = pd.read_csv(spath)
        for _, r in loci[loci.Locus.isin(args.loci)].iterrows():
            if r.Contig not in ctg_len:
                print(f"[skip] {key} {r.Locus}: contig {r.Contig} not in assembly", file=sys.stderr)
                continue
            tasks.append((order, species, hap, r.Locus, r.Contig, int(r.StartPos), int(r.EndPos),
                          fasta, ctg_len[r.Contig], args.flank, args.pval, args.bin,
                          args.min_inv_len, args.divac_window, args.divac_min_families,
                          args.seed + len(tasks), args.controls, args.control_size,
                          args.motif_dir, args.inv_rich_frac, args.max_d_reach))

    if not tasks:
        sys.exit("nothing to scan")
    print(f"[plan] {len(tasks)} haplotype x locus regions, {args.cores} cores", file=sys.stderr)

    if args.cores > 1:
        with Pool(args.cores, initializer=_init, initargs=(input_dir,)) as pool:
            results = pool.map(process_locus, tasks)
    else:
        _init(input_dir)
        results = [process_locus(t) for t in tasks]

    def cat(k):
        parts = [r[k] for r in results if r[k] is not None and len(r[k])]
        return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()

    out = args.outdir
    h = cat("hits")
    with gzip.open(os.path.join(out, "motif_hits.tsv.gz"), "wt") as fh:
        h.to_csv(fh, sep="\t", index=False)
    tables = [("region_summary", "region"), ("bins", "bins"),
              ("ctcf_orientation", "orient"), ("inversion_arms", "arms"),
              ("inversion_arm_summary", "arm_stat"), ("divac_clusters", "clusters"),
              ("divac_rate", "divac_rate"), ("boundary_test", "boundary"),
              ("locus_map", "locus_map"), ("boundary_enrichment", "boundary_enrich"),
              ("edge_bias", "edge_bias"), ("edge_bias_values", "edge_bias_values")]
    for name, key in tables:
        cat(key).to_csv(os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
    print(f"[ok] wrote {len(h)} motif hits and {len(tables)} summary tables to {out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
