#!/usr/bin/env python3
"""Extract HiFi read support tracks for one IG locus, for an IGV-like figure.

Answers the question "do single reads span the inversions we call?" by pairing
the LASTZ self-alignment of a locus (which is where inversion calls come from)
with the reads that built the assembly, aligned back onto it.

Inputs, all per haplotype under INPUT_DIR/{Order}/{Species}/{Haplotype}/:
  refined_ig_loci/summary.csv   locus bounds on the contig (StartPos/EndPos)
  {Contig}_{Locus}.tsv          LASTZ self-alignment of the locus FASTA
  {Contig}_{Locus}_strand.bed   V gene positions, locus-relative
plus a coordinate-sorted, indexed BAM of reads aligned to the same assembly
(CloseRead's aligned_bam/{sample}_merged_sorted_primary.bam).

Coordinates: the self-alignment TSV and the gene BED are locus-relative; the BAM
is in contig coordinates. The two are tied together by StartPos, so throughout
    contig_pos = StartPos + rel_pos
and every output table carries both (`start`/`end` on the contig, `rel_start`/
`rel_end` in the locus).

Inversion calls follow inversions/summarize_inversions.py: a self-alignment hit
with strand1 != strand2, both arms >= --minlen, pairs deduplicated A-B/B-A.
A hit with start1 == start2 and end1 == end2 is "diagonal" -- one segment that is
its own reverse complement, which is what the manuscript counts as an inversion.
Anything else is an inverted-repeat *pair*: two arms elsewhere in the locus, in
opposite orientation. Both kinds are written out, tagged by `kind`.

Support is recorded at two levels, because an inversion longer than a read is
not thereby unsupported:

  read    a single read's alignment covers the feature end to end (for a pair,
          one read holding both arms and the spacer between them)
  chain   no single read reaches across it, but every position inside it is
          crossed by reads carrying at least --anchor bp of aligned sequence on
          both sides, so an overlapping chain of reads pins the span down

`chain_depth` is the weakest link: the smallest anchored read depth at any
position in the feature. A feature with neither is `none`, a real gap in the
evidence. Only reads at or above --min-mapq count, since a read placed
ambiguously in a repetitive locus is no evidence for the structure under it.

Outputs (TSV, into --outdir, prefixed {Haplotype}_{Locus}_):
  reads.tsv        one row per read: placement, strand, MAPQ, packing row
  coverage.tsv     binned read depth: plain, anchored, split by MAPQ, and
                   per-base mismatch rate (the last needs --ref)
  inversions.tsv   one row per inversion/pair, with its spanning-read count
  alignment.tsv    every self-alignment hit, for the dot plot
  genes.tsv        V gene positions and strands
  summary.tsv      headline numbers, incl. spanned fraction by feature length

Needs `samtools` on $PATH; no Python dependencies beyond the standard library
and pandas. Run in the `snakemake` env.

Usage:
    python extract_read_support.py \
        -i /local/storage/kav67/clean_birds \
        --order Songbirds --species RedWinged_Blackbird \
        --haplotype bAgePho2_pri --locus IGH \
        --bam .../bAgePho2_merged_sorted_primary.bam
"""

import os
import re
import csv
import sys
import argparse
import subprocess

import numpy as np
import pandas as pd

CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
# CIGAR ops that advance the reference position
REF_OPS = frozenset('MDN=X')

# Feature-length bins used in the summary table, in bp. HiFi reads here run
# ~13-35 kb, so the interesting boundary sits inside the 10-20 kb bin.
LENGTH_BINS = [(0, 2000), (2000, 5000), (5000, 10000),
               (10000, 20000), (20000, 40000), (40000, None)]


# --------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------

def hap_dir(input_dir, order, species, haplotype):
    return os.path.join(input_dir, order, species, haplotype)


def read_locus_bounds(hap, locus, contig=None):
    """Return (contig, start_pos, end_pos, num_v) from refined_ig_loci/summary.csv.

    StartPos is the offset the locus FASTA was cut at, so it is also the offset
    between locus-relative and contig coordinates.
    """
    path = os.path.join(hap, 'refined_ig_loci', 'summary.csv')
    if not os.path.exists(path):
        sys.exit(f"locus summary not found: {path}")
    df = pd.read_csv(path)
    df = df[df['Locus'] == locus]
    if contig is not None:
        df = df[df['Contig'] == contig]
    if df.empty:
        sys.exit(f"no {locus} row in {path}"
                 + (f" for contig {contig}" if contig else ""))
    if len(df) > 1:
        sys.exit(f"{locus} is on several contigs in {path} "
                 f"({', '.join(df['Contig'])}); pass --contig")
    row = df.iloc[0]
    return row['Contig'], int(row['StartPos']), int(row['EndPos']), int(row['NumV'])


def read_self_alignment(path):
    """Read a LASTZ general-format self-alignment, tolerating the '#' header."""
    if not os.path.exists(path):
        sys.exit(f"self-alignment not found: {path}\n"
                 f"run alignment/self_alignment_bed.py for this haplotype first")
    with open(path) as fh:
        header = fh.readline().lstrip('#').rstrip('\n').split('\t')
    return pd.read_csv(path, sep='\t', comment='#', names=header, skiprows=1)


def read_gene_bed(path, start_pos):
    """Read {Contig}_{Locus}_strand.bed. Columns 2/3 are locus-relative."""
    if not os.path.exists(path):
        print(f"gene BED not found, genes track will be empty: {path}",
              file=sys.stderr)
        return pd.DataFrame(columns=['start', 'end', 'rel_start', 'rel_end', 'strand'])
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 6:
                continue
            rel_s, rel_e, strand = int(f[1]), int(f[2]), f[5]
            rows.append(dict(start=start_pos + rel_s, end=start_pos + rel_e,
                             rel_start=rel_s, rel_end=rel_e, strand=strand))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# reads
# --------------------------------------------------------------------------

def ref_span(cigar):
    """Reference bases consumed by a CIGAR string."""
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in REF_OPS)


def fetch_reads(bam, contig, start, end, samtools='samtools'):
    """Read alignments overlapping contig:start-end as a DataFrame.

    Supplementary and secondary alignments are dropped (-F 0x900) so each read
    contributes one interval; CloseRead's *_primary.bam is already filtered this
    way, but passing the flag makes the script safe on a full BAM too.
    """
    region = f'{contig}:{start}-{end}'
    proc = subprocess.run([samtools, 'view', '-F', '0x900', bam, region],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"samtools view failed on {region}:\n{proc.stderr.strip()}")
    rows = []
    for line in proc.stdout.splitlines():
        f = line.split('\t')
        flag, pos, mapq, cigar = int(f[1]), int(f[3]), int(f[4]), f[5]
        if cigar == '*':
            continue
        span = ref_span(cigar)
        if span == 0:
            continue
        nm = next((int(t.split(':')[-1]) for t in f[11:] if t.startswith('NM:i:')), None)
        rows.append(dict(read=f[0], start=pos, end=pos + span - 1,
                         aln_len=span, strand='-' if flag & 16 else '+',
                         mapq=mapq, nm=nm))
    df = pd.DataFrame(rows)
    if df.empty:
        sys.exit(f"no reads in {region} of {bam}")
    return df.sort_values('start').reset_index(drop=True)


def coverage(bam, contig, start, end, bin_size, samtools='samtools'):
    """Mean read depth in bins of `bin_size` bp over contig:start-end.

    `samtools depth -a` so zero-depth bases are reported rather than skipped.
    """
    region = f'{contig}:{start}-{end}'
    proc = subprocess.run([samtools, 'depth', '-a', '-r', region, bam],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"samtools depth failed on {region}:\n{proc.stderr.strip()}")
    sums, counts = {}, {}
    for line in proc.stdout.splitlines():
        _, pos, depth = line.split('\t')
        b = (int(pos) - start) // bin_size
        sums[b] = sums.get(b, 0) + int(depth)
        counts[b] = counts.get(b, 0) + 1
    rows = [dict(start=start + b * bin_size,
                 end=start + b * bin_size + bin_size - 1,
                 depth=sums[b] / counts[b])
            for b in sorted(sums)]
    return pd.DataFrame(rows)


def mapq_strata(reads, win_start, win_end, bin_size):
    """Read depth split into the MAPQ bands CloseRead uses: 60, 1-59, and 0.

    Minimap2 gives 60 only when the best alignment clearly beats the next one,
    so in a repetitive locus the 1-59 and 0 bands are where a read could have
    come from somewhere else, and they are what makes coverage there worth less
    than its number suggests.
    """
    bands = {'mapq60': lambda q: q >= 60,
             'mapq1_59': lambda q: 1 <= q < 60,
             'mapq0': lambda q: q == 0}
    n = win_end - win_start + 1
    out = {}
    for name, test in bands.items():
        diff = np.zeros(n + 1, dtype=np.int32)
        for st, en, q in zip(reads['start'], reads['end'], reads['mapq']):
            if not test(q):
                continue
            lo, hi = max(st, win_start), min(en, win_end)
            if hi < lo:
                continue
            diff[lo - win_start] += 1
            diff[hi - win_start + 1] -= 1
        out[name] = np.cumsum(diff[:-1])
    return out


INDEL_RE = re.compile(r'[+-](\d+)')


def parse_pileup_bases(col):
    """Matches, mismatches and deletion placeholders in an mpileup base column.

    The format needs real parsing: '^' is followed by a mapping-quality
    character that must not be read as a base, and an indel is written as
    +<n><seq> / -<n><seq>, so its sequence has to be skipped by length.
    """
    i = n_match = n_mis = n_del = 0
    n = len(col)
    while i < n:
        c = col[i]
        if c == '^':                      # read start, then its MAPQ char
            i += 2
        elif c == '$':
            i += 1
        elif c in '+-':
            g = INDEL_RE.match(col, i)
            i = g.end() + int(g.group(1))
        elif c in '.,':
            n_match += 1
            i += 1
        elif c == '*':
            n_del += 1
            i += 1
        elif c in 'ACGTNacgtn':
            n_mis += 1
            i += 1
        else:
            i += 1
    return n_match, n_mis, n_del


def mismatch_profile(bam, ref, contig, start, end, samtools='samtools'):
    """Per-base percent of piled-up reads disagreeing with the assembly.

    Reproduces CloseRead's {LOCUS}.base.exactmismatch.csv exactly; verified
    position by position against its output for this locus.
    """
    region = f'{contig}:{start}-{end}'
    proc = subprocess.run(
        [samtools, 'mpileup', '-aa', '-B', '-Q', '0', '-d', '0',
         '-f', ref, '-r', region, bam],
        capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"samtools mpileup failed on {region}:\n{proc.stderr.strip()}")
    pos, pct = [], []
    for line in proc.stdout.splitlines():
        f = line.split('\t')
        col = f[4] if len(f) > 4 else ''
        m, mis, dele = parse_pileup_bases(col)
        tot = m + mis + dele
        pos.append(int(f[1]))
        pct.append(100.0 * (mis + dele) / tot if tot else 0.0)
    return np.array(pos), np.array(pct)


def pack_rows(intervals, gap):
    """Assign each interval the lowest row where it clears the previous one.

    `intervals` is a list of (start, end) in any order; returns a row index per
    interval in the order given. This is the IGV read-packing layout.
    """
    order = sorted(range(len(intervals)), key=lambda i: intervals[i][0])
    row_end = []            # right edge currently occupied in each row
    out = [0] * len(intervals)
    for i in order:
        s, e = intervals[i]
        for r, occupied in enumerate(row_end):
            if s > occupied + gap:
                row_end[r] = e
                out[i] = r
                break
        else:
            row_end.append(e)
            out[i] = len(row_end) - 1
    return out


# --------------------------------------------------------------------------
# inversions
# --------------------------------------------------------------------------

def inversion_features(aln, minlen, start_pos):
    """Inverted self-alignment hits as features, deduplicated.

    Mirrors inversions/summarize_inversions.py: inverted means strand1 !=
    strand2, both arms must reach `minlen`, and a pair is counted once (A-B and
    B-A collapse to one row). `kind` is 'diagonal' when the hit is a segment
    against itself -- the manuscript's inversion -- else 'pair'.
    """
    df = aln[(aln['strand1'] != aln['strand2'])
             & (aln['length1'] >= minlen)
             & (aln['length2'] >= minlen)]
    seen, rows = set(), []
    for _, r in df.iterrows():
        s1, e1 = int(r['start1']), int(r['end1'])
        s2, e2 = int(r['start2+']), int(r['end2+'])
        key = tuple(sorted([(s1, e1), (s2, e2)]))
        if key in seen:
            continue
        seen.add(key)
        diagonal = (s1 == s2 and e1 == e2)
        rel_s, rel_e = min(s1, s2), max(e1, e2)
        rows.append(dict(
            kind='diagonal' if diagonal else 'pair',
            rel_start=rel_s, rel_end=rel_e,
            start=start_pos + rel_s, end=start_pos + rel_e,
            span_len=rel_e - rel_s,
            arm1_start=start_pos + s1, arm1_end=start_pos + e1,
            arm2_start=start_pos + s2, arm2_end=start_pos + e2,
            arm_len=int(r['length1']),
            # gap between the arms; negative when they overlap, 0 for diagonal
            arm_gap=0 if diagonal else max(s1, s2) - min(e1, e2),
            identity=float(str(r['id%']).rstrip('%')),
        ))
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    return out.sort_values(['kind', 'start']).reset_index(drop=True)


def alignment_segments(aln, minlen, start_pos, features):
    """Every self-alignment hit as a dot-plot segment.

    A hit is one line from (x1, y1) to (x2, y2) in locus-relative coordinates:
    forward hits run parallel to the main diagonal, inverted hits run against it,
    because LASTZ reports the query coordinates on the plus strand either way, so
    an inverted hit's start on one axis pairs with its end on the other.

    Inverted hits carry the `kind` and the spanning-read count of the matching
    row in `features`, so the dot plot can be coloured exactly as the inversion
    track is -- and so a diagonal inversion, which crosses the main diagonal, can
    be told apart from the lattice of inverted-repeat pairs around it. The
    self-hit of the whole locus against itself is dropped: it is the main
    diagonal and tells us nothing.
    """
    df = aln[(aln['length1'] >= minlen) & (aln['length2'] >= minlen)]

    # spanning counts, keyed the same way inversion_features deduplicates
    support = {}
    if not features.empty:
        for _, f in features.iterrows():
            a1 = (f['arm1_start'] - start_pos, f['arm1_end'] - start_pos)
            a2 = (f['arm2_start'] - start_pos, f['arm2_end'] - start_pos)
            support[tuple(sorted([a1, a2]))] = (f['kind'], int(f['n_reads_span']),
                                                bool(f['spanned']), f['support'])

    rows = []
    for _, r in df.iterrows():
        s1, e1 = int(r['start1']), int(r['end1'])
        s2, e2 = int(r['start2+']), int(r['end2+'])
        inverted = r['strand1'] != r['strand2']
        if not inverted and s1 == s2 and e1 == e2:
            continue                      # the locus against itself
        kind, n_span, spanned, sup = support.get(
            tuple(sorted([(s1, e1), (s2, e2)])), (None, None, None, None))
        rows.append(dict(
            x1=s1, x2=e1,
            # inverted hits are drawn against the diagonal
            y1=e2 if inverted else s2,
            y2=s2 if inverted else e2,
            inverted=inverted, kind=kind, length=int(r['length1']),
            identity=float(str(r['id%']).rstrip('%')),
            n_reads_span=n_span, spanned=spanned, support=sup,
        ))
    return pd.DataFrame(rows)


def anchored_depth_profile(reads, win_start, win_end, anchor):
    """Per-base count of reads crossing each position with `anchor` bp either side.

    A read supports position p with anchor A when it is aligned from at least
    p - A to at least p + A, which is the same as the plain coverage of its
    alignment shrunk by A at both ends. Returned as an array indexed from
    win_start, built with a difference array so the whole locus costs one pass.
    """
    n = win_end - win_start + 1
    diff = np.zeros(n + 1, dtype=np.int32)
    for s, e in zip(reads['start'], reads['end']):
        lo, hi = s + anchor, e - anchor
        if hi < lo:
            continue                      # too short to anchor anything
        lo = max(lo, win_start)
        hi = min(hi, win_end)
        if hi < lo:
            continue
        diff[lo - win_start] += 1
        diff[hi - win_start + 1] -= 1
    return np.cumsum(diff[:-1])


def count_spanning(features, reads, min_mapq, anchor, win_start, win_end):
    """Add spanning-read counts to `features`.

    n_reads_span   reads covering the whole feature (both arms, for a pair)
    n_reads_arm1 / n_reads_arm2   reads covering one arm end to end
    chain_depth    weakest anchored read depth inside the feature, at `anchor`
    chain_depth_0  the same with no anchor, i.e. plain continuity of coverage
    support        'read', 'chain' or 'none' -- see the module docstring
    Only reads at or above `min_mapq` count, since a read placed ambiguously in
    a repetitive locus is no evidence for the structure under it.
    """
    if features.empty:
        return features
    ok = reads[reads['mapq'] >= min_mapq]
    r_start = ok['start'].to_numpy()
    r_end = ok['end'].to_numpy()

    def n_covering(a, b):
        return int(((r_start <= a) & (r_end >= b)).sum())

    prof_a = anchored_depth_profile(ok, win_start, win_end, anchor)
    prof_0 = anchored_depth_profile(ok, win_start, win_end, 0)

    def weakest(prof, a, b):
        lo = max(a, win_start) - win_start
        hi = min(b, win_end) - win_start
        return int(prof[lo:hi + 1].min()) if hi >= lo else 0

    features = features.copy()
    features['n_reads_span'] = [n_covering(a, b) for a, b
                                in zip(features['start'], features['end'])]
    features['n_reads_arm1'] = [n_covering(a, b) for a, b
                                in zip(features['arm1_start'], features['arm1_end'])]
    features['n_reads_arm2'] = [n_covering(a, b) for a, b
                                in zip(features['arm2_start'], features['arm2_end'])]
    features['chain_depth'] = [weakest(prof_a, a, b) for a, b
                               in zip(features['start'], features['end'])]
    features['chain_depth_0'] = [weakest(prof_0, a, b) for a, b
                                 in zip(features['start'], features['end'])]
    features['spanned'] = features['n_reads_span'] > 0
    features['support'] = np.where(
        features['spanned'], 'read',
        np.where(features['chain_depth'] > 0, 'chain', 'none'))
    return features


# --------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------

def summarize(features, reads, locus_len, min_mapq, minlen, anchor):
    """Headline numbers, plus the spanned fraction per feature-length bin."""
    rows = [
        dict(metric='locus_length_bp', group='', value=locus_len),
        dict(metric='n_reads', group='', value=len(reads)),
        dict(metric='n_reads_mapq_pass', group=f'mapq>={min_mapq}',
             value=int((reads['mapq'] >= min_mapq).sum())),
        dict(metric='read_aln_len_median', group='',
             value=float(reads['aln_len'].median())),
        dict(metric='read_aln_len_max', group='', value=int(reads['aln_len'].max())),
        dict(metric='mean_depth', group='',
             value=float(reads['aln_len'].sum() / locus_len)),
        dict(metric='minlen', group='', value=minlen),
        dict(metric='anchor', group='', value=anchor),
    ]
    for kind in ('diagonal', 'pair'):
        sel = features[features['kind'] == kind] if not features.empty else features
        n = len(sel)
        rows.append(dict(metric='n_features', group=kind, value=n))
        if n == 0:
            rows.append(dict(metric='n_spanned', group=kind, value=0))
            rows.append(dict(metric='frac_spanned', group=kind, value=float('nan')))
            continue
        spanned = int(sel['spanned'].sum())
        rows += [
            dict(metric='n_spanned', group=kind, value=spanned),
            dict(metric='frac_spanned', group=kind, value=spanned / n),
            dict(metric='n_chain_supported', group=kind,
                 value=int((sel['support'] == 'chain').sum())),
            dict(metric='n_unsupported', group=kind,
                 value=int((sel['support'] == 'none').sum())),
            dict(metric='min_chain_depth', group=kind,
                 value=int(sel['chain_depth'].min())),
            dict(metric='median_span_support', group=kind,
                 value=float(sel['n_reads_span'].median())),
            dict(metric='feature_len_median', group=kind,
                 value=float(sel['span_len'].median())),
            dict(metric='feature_len_max', group=kind,
                 value=int(sel['span_len'].max())),
        ]
        for lo, hi in LENGTH_BINS:
            bin_sel = sel[(sel['span_len'] >= lo)
                          & (True if hi is None else sel['span_len'] < hi)]
            if bin_sel.empty:
                continue
            label = f'{kind}:{lo}-{hi if hi is not None else "inf"}'
            rows += [
                dict(metric='n_features_bin', group=label, value=len(bin_sel)),
                dict(metric='n_spanned_bin', group=label,
                     value=int(bin_sel['spanned'].sum())),
                dict(metric='frac_spanned_bin', group=label,
                     value=float(bin_sel['spanned'].mean())),
                dict(metric='median_support_bin', group=label,
                     value=float(bin_sel['n_reads_span'].median())),
            ]
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(
        description="Extract read-support tracks for one IG locus",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('-i', '--input_dir', required=True,
                   help="Top-level input directory (clean_birds)")
    p.add_argument('--bam', required=True,
                   help="Coordinate-sorted, indexed BAM of reads vs this assembly")
    p.add_argument('--order', required=True)
    p.add_argument('--species', required=True)
    p.add_argument('--haplotype', required=True)
    p.add_argument('--locus', required=True, choices=['IGH', 'IGL'])
    p.add_argument('--contig', default=None,
                   help="Only needed when the locus is on several contigs")
    p.add_argument('-o', '--outdir', default=None,
                   help="Output directory (default: {haplotype_dir}/read_support)")
    p.add_argument('--minlen', type=int, default=250,
                   help="Minimum arm length for an inversion call, as in "
                        "inversion_stats.tsv")
    p.add_argument('--min-mapq', type=int, default=20,
                   help="Reads below this MAPQ do not count as support")
    p.add_argument('--anchor', type=int, default=5000,
                   help="For chain support: aligned bp a read must carry either "
                        "side of a position to count as crossing it")
    p.add_argument('--pad', type=int, default=10000,
                   help="Flank in bp fetched either side of the locus")
    p.add_argument('--cov-bin', type=int, default=50,
                   help="Bin size in bp for the coverage track")
    p.add_argument('--read-gap', type=int, default=500,
                   help="Minimum gap in bp between two reads in a packing row")
    p.add_argument('--max-reads', type=int, default=0,
                   help="Thin the reads track to at most this many reads, so a "
                        "deep locus still fits on a page. 0 keeps all. Coverage "
                        "and spanning counts always use every read")
    p.add_argument('--seed', type=int, default=0,
                   help="Seed for --max-reads thinning, so the figure is stable")
    p.add_argument('--ref', default=None,
                   help="Assembly FASTA the BAM was aligned to. Needed for the "
                        "per-base mismatch track; skipped if not given")
    p.add_argument('--samtools', default='samtools')
    args = p.parse_args()

    hap = hap_dir(args.input_dir, args.order, args.species, args.haplotype)
    if not os.path.isdir(hap):
        sys.exit(f"haplotype directory not found: {hap}")

    contig, start_pos, end_pos, num_v = read_locus_bounds(hap, args.locus, args.contig)
    locus_len = end_pos - start_pos
    outdir = args.outdir or os.path.join(hap, 'read_support')
    os.makedirs(outdir, exist_ok=True)
    prefix = os.path.join(outdir, f'{args.haplotype}_{args.locus}_')

    print(f"{args.haplotype} {args.locus} on {contig}: "
          f"{start_pos}-{end_pos} ({locus_len} bp, {num_v} V genes)")

    # reads and coverage over the locus plus flanks
    win_start = max(1, start_pos - args.pad)
    win_end = end_pos + args.pad
    all_reads = fetch_reads(args.bam, contig, win_start, win_end, args.samtools)
    print(f"  {len(all_reads)} reads, median alignment "
          f"{int(all_reads['aln_len'].median())} bp, "
          f"{int((all_reads['mapq'] >= args.min_mapq).sum())} at MAPQ >= {args.min_mapq}")

    cov = coverage(args.bam, contig, win_start, win_end, args.cov_bin, args.samtools)
    # second coverage line: reads crossing each base with --anchor bp of
    # alignment either side. This is the chain itself -- where it stays well
    # above zero, an overlapping run of reads holds the sequence together even
    # if nothing spans the whole feature. Interval-based, so it is not exactly
    # samtools depth, which counts aligned bases.
    ok_reads = all_reads[all_reads['mapq'] >= args.min_mapq]
    prof = anchored_depth_profile(ok_reads, win_start, win_end, args.anchor)
    cov['anchor_depth'] = [
        float(prof[max(s, win_start) - win_start:
                   min(e, win_end) - win_start + 1].mean())
        for s, e in zip(cov['start'], cov['end'])]
    cov['anchor'] = args.anchor

    # CloseRead-style tracks: depth split by MAPQ band, and per-base mismatch
    strata = mapq_strata(all_reads, win_start, win_end, args.cov_bin)
    for name, band in strata.items():
        cov[f'depth_{name}'] = [
            float(band[max(st, win_start) - win_start:
                       min(en, win_end) - win_start + 1].mean())
            for st, en in zip(cov['start'], cov['end'])]

    if args.ref:
        mpos, mpct = mismatch_profile(args.bam, args.ref, contig,
                                      win_start, win_end, args.samtools)
        idx = {p_: i for i, p_ in enumerate(mpos)}
        means, maxes = [], []
        for st, en in zip(cov['start'], cov['end']):
            lo, hi = idx.get(st), idx.get(en)
            if lo is None or hi is None:
                means.append(float('nan')); maxes.append(float('nan')); continue
            seg = mpct[lo:hi + 1]
            means.append(float(seg.mean())); maxes.append(float(seg.max()))
        cov['pct_mismatch'] = means
        cov['pct_mismatch_max'] = maxes
        inside = (mpos >= start_pos) & (mpos <= end_pos)
        print(f"  mismatch rate over the locus: mean {mpct[inside].mean():.2f}%, "
              f"{int((mpct[inside] > 20).sum())} bases above 20%")
    else:
        print("  no --ref given, skipping the mismatch track")
    print(f"  anchored depth (>= {args.anchor} bp either side) over the locus: "
          f"min {int(prof[start_pos - win_start:end_pos - win_start].min())}, "
          f"median {int(np.median(prof[start_pos - win_start:end_pos - win_start]))}")

    # inversions from the self-alignment; support is counted against every read,
    # before any thinning, so --max-reads never changes the numbers
    aln = read_self_alignment(os.path.join(hap, f'{contig}_{args.locus}.tsv'))
    feats = inversion_features(aln, args.minlen, start_pos)
    feats = count_spanning(feats, all_reads, args.min_mapq, args.anchor,
                           win_start, win_end)

    # the reads track itself may be thinned, then packed
    reads = all_reads
    if args.max_reads and len(reads) > args.max_reads:
        reads = (reads.sample(n=args.max_reads, random_state=args.seed)
                 .sort_values('start').reset_index(drop=True))
        print(f"  reads track thinned to {len(reads)} for plotting")
    reads = reads.copy()
    reads['rel_start'] = reads['start'] - start_pos
    reads['rel_end'] = reads['end'] - start_pos
    reads['row'] = pack_rows(list(zip(reads['start'], reads['end'])), args.read_gap)
    print(f"  packed into {reads['row'].max() + 1} rows")
    if feats.empty:
        print(f"  no inverted alignments >= {args.minlen} bp in this locus")
        feats = pd.DataFrame(columns=[
            'kind', 'rel_start', 'rel_end', 'start', 'end', 'span_len',
            'arm1_start', 'arm1_end', 'arm2_start', 'arm2_end', 'arm_len',
            'arm_gap', 'identity', 'n_reads_span', 'n_reads_arm1',
            'n_reads_arm2', 'chain_depth', 'chain_depth_0', 'spanned',
            'support', 'row'])
    else:
        # pack each kind separately so the two tracks stack independently
        feats['row'] = 0
        for kind in feats['kind'].unique():
            m = feats['kind'] == kind
            feats.loc[m, 'row'] = pack_rows(
                list(zip(feats.loc[m, 'start'], feats.loc[m, 'end'])), args.read_gap)
        for kind, sel in feats.groupby('kind'):
            n_read = int((sel['support'] == 'read').sum())
            n_chain = int((sel['support'] == 'chain').sum())
            n_none = int((sel['support'] == 'none').sum())
            print(f"  {len(sel)} {kind} inversions: {n_read} spanned by one read, "
                  f"{n_chain} by a read chain (>= {args.anchor} bp anchors), "
                  f"{n_none} unsupported")
            if n_chain:
                ch = sel[sel['support'] == 'chain']['chain_depth']
                print(f"    chain depth over those {n_chain}: "
                      f"min {int(ch.min())}, median {int(ch.median())}")

    segs = alignment_segments(aln, args.minlen, start_pos, feats)
    if not segs.empty:
        print(f"  {len(segs)} self-alignment hits >= {args.minlen} bp for the dot plot "
              f"({int(segs['inverted'].sum())} inverted)")

    # The IGH V caller writes nearly every gene twice, once per strand, so the
    # plain strand BED draws each one as an overlapping black/grey pair and the
    # gene count is inflated (162 raw entries against 93 real genes for
    # bAgePho2_pri). alignment/self_alignment_bed.py --demirrored writes the
    # collapsed BED alongside the original, so prefer it wherever it exists.
    gene_bed = os.path.join(hap, f'{contig}_{args.locus}_strand_demirrored.bed')
    if not os.path.exists(gene_bed):
        gene_bed = os.path.join(hap, f'{contig}_{args.locus}_strand.bed')
    print(f"  genes from {os.path.basename(gene_bed)}")
    genes = read_gene_bed(gene_bed, start_pos)

    summary = summarize(feats, all_reads, locus_len, args.min_mapq, args.minlen,
                        args.anchor)
    for df, name in ((reads, 'reads'), (cov, 'coverage'), (feats, 'inversions'),
                     (segs, 'alignment'), (genes, 'genes'), (summary, 'summary')):
        # locus bounds travel with every table so the plot needs no other input
        if name != 'summary':
            df = df.assign(contig=contig, locus=args.locus,
                           haplotype=args.haplotype,
                           locus_start=start_pos, locus_end=end_pos,
                           win_start=win_start, win_end=win_end)
        df.to_csv(f'{prefix}{name}.tsv', sep='\t', index=False,
                  quoting=csv.QUOTE_MINIMAL)
        print(f"  wrote {prefix}{name}.tsv ({len(df)} rows)")


if __name__ == '__main__':
    main()
