#!/usr/bin/env python3
"""Extract an inverted repeat's two arms and align them at nucleotide resolution.

Answers the reviewer question the dot plots cannot: how similar are the two arms
of an inverted repeat really, and how many V genes sit inside each one? A dot
plot shows a line; this shows the bases.

An inverted repeat here is one LASTZ self-alignment hit with strand1 != strand2,
the same signal `inversions/summarize_inversions.py` counts. Arm A is
start1..end1, arm B is start2+..end2+, and arm B is reverse complemented before
alignment so the two read in the same direction. A hit with start1 == start2 and
end1 == end2 is the "diagonal" (self-palindromic) case; it has no second arm to
line up against, so it is reported in the candidate list but cannot be aligned
and is skipped unless --diagonal-halves splits it at its midpoint.

Two alignments come out, because they answer the two halves of the question:

  arms    the whole repeat, arm A against revcomp(arm B), every base. This is
          the "how similar are the repeats" answer. Printable while the arms are
          a few kb; a 20 kb arm pair is ~20 pages, so check `aln_columns` in
          summary.tsv before promising a figure.
  V pairs  each V gene in arm A against its best-matching V gene in arm B. This
          is the "how many V elements, and are they the same gene twice" answer,
          and it stays one page however long the arms are.

Inputs, per haplotype under INPUT_DIR/{Order}/{Species}/{Haplotype}/, all
already produced by the pipeline or the gene calling:
  refined_ig_loci/summary.csv          locus bounds on the contig (StartPos)
  refined_ig_loci/igloci_fasta/{Locus}_{Contig}_{NumV}Vs.fasta   the locus
  {Contig}_{Locus}.tsv                 LASTZ self-alignment
  combined_genes_{Locus}_clean.txt     V gene calls (falls back to the raw file)

Coordinates are a trap here, so they are stated once and used everywhere.
The locus FASTA string is indexed from 0. LASTZ start/end are 1-based and
inclusive, so arm A is `locus[start1 - 1 : end1]`. Gene `Pos` is on the contig,
so its 0-based offset in the locus is `Pos - StartPos - 1`. Every output table
carries `rel_start`/`rel_end` as 0-based half-open offsets into the locus FASTA,
which is what the self-alignment TSV and the gene BED files are relative to.

Picking a repeat:
  --arms A_START-A_END,B_START-B_END   exactly this pair, LASTZ coordinates
  --auto                               best scoring pair within the filters
  --list                               write candidates.tsv and stop
`--auto` scores by identity first and arm length second, inside --min-arm /
--max-arm / --min-identity / --min-genes, which default to a pair that will fit
on a printed page. The dot plots in the manuscript are drawn with PatchWorkPlot
at --min-len 15000, so the repeats visible there are far longer than the default
--max-arm; raise it to find them and expect a many-page alignment.

Outputs (TSV unless noted, into --outdir -- by default a repeat_alignment/
folder under the haplotype directory -- prefixed {Haplotype}_{Locus}_{label}_):
  arms.fa           arm A and revcomp(arm B), the alignment input
  arms.aln          Clustal Omega alignment of the two arms (CLUSTAL format)
  arm_columns.tsv   one row per alignment column: both bases, both offsets, match
  arm_genes.tsv     V genes in each arm, mapped onto alignment columns
  v_pairs.tsv       each arm-A V gene, its best arm-B partner, and identity
  v_pairs.fa        the paired V genes, the second alignment's input
  v_pairs.aln       Clustal Omega alignment of them (CLUSTAL format)
  v_pair_columns.tsv  one row per column of that alignment, per sequence
  dotplot.tsv       self-alignment hits in a window around the repeat, as
                    dot-plot segments, for the zoomed dot plot
  window_genes.tsv  V genes in that window, tagged by which arm they fall in
  zoom.tsv          the 60-100 column slice of the arm alignment that gets
                    printed with readable nucleotides, beside the dot plot
  gene_positions.tsv  V calls collapsed into V gene positions, per arm
  arm_gene_pairs.tsv  each arm-A position and the arm-B position facing it in
                    the alignment, with the identity over the columns they
                    share. This is the authoritative pairing; `v_pairs.tsv`
                    answers a different and weaker question (see below)
  summary.tsv       headline numbers for the figure legend
  candidates.tsv    every repeat that passed the filters, with --auto or --list

Needs `clustalo` on $PATH. Run in the `snakemake` env.

Usage:
    python extract_repeat_alignment.py \
        -i /local/storage/kav67/clean_birds \
        --order Songbirds --species House_Finch --haplotype bHaeMex1.pri \
        --locus IGH --arms 61434-63850,68352-70943 --label hf
"""

import os
import re
import sys
import argparse
import subprocess
import tempfile

import pandas as pd

COMPLEMENT = str.maketrans("ACGTacgtNnRrYyKkMmSsWwBbVvDdHh",
                           "TGCAtgcaNnYyRrMmKkSsWwVvBbHhDd")


# ---------------------------------------------------------------- sequence ----

def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta_seq(path):
    """The locus FASTA holds one record; return it uppercased, as one string."""
    parts = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith('>'):
                parts.append(line.strip())
    return ''.join(parts).upper()


# ------------------------------------------------------------------ inputs ----

def locus_paths(input_dir, order, species, haplotype, locus, contig, numv):
    hap_dir = os.path.join(input_dir, order, species, haplotype)
    genes = os.path.join(hap_dir, f'combined_genes_{locus}_clean.txt')
    if not os.path.exists(genes):
        genes = os.path.join(hap_dir, f'combined_genes_{locus}.txt')
    return {
        'hap_dir': hap_dir,
        'fasta': os.path.join(hap_dir, 'refined_ig_loci', 'igloci_fasta',
                              f'{locus}_{contig}_{numv}Vs.fasta'),
        'summary': os.path.join(hap_dir, 'refined_ig_loci', 'summary.csv'),
        'selfaln': os.path.join(hap_dir, f'{contig}_{locus}.tsv'),
        'selfaln_text': os.path.join(hap_dir, f'{contig}_{locus}_text.tsv'),
        'genes': genes,
        'dgenes': os.path.join(hap_dir, f'{locus}D.csv'),
    }


def pick_contig(input_dir, order, species, haplotype, locus, contig):
    """Resolve contig and NumV from refined_ig_loci/summary.csv.

    A locus split across contigs gives several rows; without --contig take the
    one with the most V genes, as dotplots/make_config_strand.py does.
    """
    path = os.path.join(input_dir, order, species, haplotype,
                        'refined_ig_loci', 'summary.csv')
    df = pd.read_csv(path)
    df = df[df['Locus'] == locus]
    if contig is not None:
        df = df[df['Contig'] == contig]
    if df.empty:
        raise SystemExit(f"no {locus} row in {path}"
                         + (f" for contig {contig}" if contig else ""))
    row = df.sort_values('NumV', ascending=False).iloc[0]
    return row['Contig'], int(row['NumV']), int(row['StartPos'])


def read_self_alignment(path):
    """LASTZ self-alignment: the whole table, and the inverted hits alone.

    The inverted hits are what an inverted repeat is called from; the whole
    table is what the dot plot draws, since a dot plot without its main diagonal
    is unreadable.
    """
    df = pd.read_csv(path, sep='\t')
    df.columns = [c.lstrip('#') for c in df.columns]
    df = df.rename(columns={'start2+': 'start2', 'end2+': 'end2',
                            'id%': 'identity'})
    df['identity'] = df['identity'].astype(str).str.rstrip('%').astype(float)
    inv = df[df['strand2'] == '-'].copy()
    inv['arm_len'] = inv['end1'] - inv['start1'] + 1
    inv['diagonal'] = ((inv['start1'] == inv['start2'])
                       & (inv['end1'] == inv['end2']))
    return df, inv


def read_text_alignment(path, a0, a1, b0, b1):
    """The LASTZ alignment of one hit, with its gaps, from {Contig}_IGH_text.tsv.

    Preferred over re-aligning the arms, because it IS the alignment the
    inversion calls and the dot plot come from, so the identity in the figure is
    the identity in `inversion_details.tsv` rather than a second opinion.

    For an inverted hit LASTZ already reports `text2` in the alignment's own
    orientation, so `text1` and `text2` compare column by column with no further
    reverse complementing. Returns (text1, text2) or None if the hit is absent.
    """
    if not os.path.exists(path):
        return None
    want = (str(a0), str(a1), str(b0), str(b1))
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        try:
            i1, i2 = header.index('start1'), header.index('end1')
            i3 = header.index('start2+')
            i4 = header.index('end2+')
            t1, t2 = header.index('text1'), header.index('text2')
        except ValueError:
            return None
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) <= max(t1, t2):
                continue
            if (f[i1], f[i2], f[i3], f[i4]) == want:
                return f[t1].upper(), f[t2].upper()
    return None


def alignment_identity(a, b):
    """Identity two ways, because the two numbers differ and both get quoted.

    `over_aligned` is LASTZ's convention -- identities over the columns where
    both sequences have a base -- and is what `id%` in the self-alignment and
    `inversion_details.tsv` report. `over_columns` divides by every column, gaps
    included, which is what a reader counts off a printed alignment. For the
    tawny owl arms they are 89.0% and 77.7% of the same alignment.
    """
    cols = len(a)
    same = sum(1 for x, y in zip(a, b) if x == y and x != '-')
    gap = sum(1 for x, y in zip(a, b) if x == '-' or y == '-')
    aligned = cols - gap
    return dict(columns=cols, identical=same, gap_columns=gap,
                over_aligned=100 * same / aligned if aligned else float('nan'),
                over_columns=100 * same / cols if cols else float('nan'))


def hairpin_row(path, haplotype, contig, start, end):
    """The palindromes.tsv row for the fold-back this repeat came from.

    hairpin.py scores the centre of each *diagonal* inversion -- a region
    aligned to its own reverse complement -- against a random window of the
    same width. When the two arms here are the halves of such an inversion,
    that row is the same structure seen a different way, and the figure can
    show both. Matched on the span the two arms cover together, which is the
    diagonal hit's own Start..End.
    """
    if not path or not os.path.exists(path):
        return None
    pal = pd.read_csv(path, sep='\t')
    hit = pal[(pal['Haplotype'] == haplotype) & (pal['Contig'] == contig)
              & (pal['Start'] == start) & (pal['End'] == end)]
    if not len(hit):
        return None, pal
    return hit.iloc[0].to_dict(), pal


def dotplot_segments(aln, lo, hi, min_len, min_pi=0.0):
    """Self-alignment hits as dot-plot segments, clipped to a square window.

    Each hit becomes one segment. A forward hit runs (start1, start2) to
    (end1, end2); an inverted hit runs (start1, end2) to (end1, start2), which
    is what puts it on the antidiagonal. A hit is kept when either end of it is
    inside the window on both axes, so a repeat straddling the edge still draws.

    `min_pi` is the identity floor, and it is there to match the published dot
    plots: PatchWorkPlot is run with --min-pi 75, so the figure's colour scale
    starts at 75 and nothing below it is drawn.
    """
    d = aln[((aln['end1'] - aln['start1'] + 1) >= min_len)
            & (aln['identity'] >= min_pi)].copy()
    d = d[(d['end1'] >= lo) & (d['start1'] <= hi)
          & (d['end2'] >= lo) & (d['start2'] <= hi)]
    inverted = d['strand2'] == '-'
    out = pd.DataFrame({
        'x1': d['start1'], 'x2': d['end1'],
        'y1': d['start2'].where(~inverted, d['end2']),
        'y2': d['end2'].where(~inverted, d['start2']),
        'strand': d['strand2'],
        'inverted': inverted,
        'identity': d['identity'],
        'length': d['end1'] - d['start1'] + 1,
    })
    # Drop the locus-against-itself hit, which is just the main diagonal and
    # swamps the colour scale.
    whole = (out['x1'] <= lo) & (out['x2'] >= hi) & (~out['inverted'])
    return out[~whole].reset_index(drop=True)


def pick_zoom(cols, width, how, genes_in_aln=None, at=None,
              min_ungapped=0.95, edge_margin=0.03):
    """Choose the nucleotide window to print, and say why.

    "representative" is the default and the honest one: the window whose
    identity is closest to the identity of the whole arm alignment, so the
    printed bases are typical rather than cherry-picked. "best" and "worst" are
    the extremes, for showing the range. "gene" centres on the longest V gene
    that lies inside the alignment.
    """
    import numpy as np
    n = len(cols)
    width = min(width, n)
    match = cols['match'].to_numpy().astype(float)
    nogap = (~cols['gap'].to_numpy()).astype(float)
    # Score windows the way LASTZ reports identity -- matches over the columns
    # where both arms have a base -- so the number printed on the figure is on
    # the same footing as the id% behind the dot plot.
    csum = np.concatenate([[0.0], match.cumsum()])
    gsum = np.concatenate([[0.0], nogap.cumsum()])
    starts = np.arange(0, n - width + 1)
    hits = csum[starts + width] - csum[starts]
    aligned = gsum[starts + width] - gsum[starts]
    with np.errstate(invalid='ignore', divide='ignore'):
        ident = np.where(aligned > 0, hits / np.maximum(aligned, 1), np.nan)
    overall = match.sum() / max(nogap.sum(), 1)
    # A window that is mostly gap prints almost no bases, so only consider
    # windows that are at least `min_ungapped` real alignment. Keep away from
    # the ends too: the first and last columns of a local alignment are where it
    # is least reliable, and a window taken off the edge invites the question of
    # whether it was chosen for being there.
    margin = int(edge_margin * n)
    ok = ((aligned >= min_ungapped * width)
          & (starts >= margin) & (starts + width <= n - margin))
    if not ok.any():
        ok = aligned >= min_ungapped * width
    if not ok.any():
        ok = np.ones_like(starts, dtype=bool)
    cand = starts[ok]
    cand_ident = ident[ok]
    if at is not None:
        start = max(0, min(at - 1, n - width))
        how = 'explicit'
    elif how == 'best':
        start = int(cand[int(np.nanargmax(cand_ident))])
    elif how == 'worst':
        start = int(cand[int(np.nanargmin(cand_ident))])
    elif how == 'gene' and genes_in_aln is not None and len(genes_in_aln):
        g = genes_in_aln.sort_values('length', ascending=False).iloc[0]
        mid = int((g['column_start'] + g['column_end']) / 2)
        start = max(0, min(mid - width // 2, n - width))
    else:
        start = int(cand[int(np.nanargmin(np.abs(cand_ident - overall)))])
        how = 'representative'
    win = cols.iloc[start:start + width].copy()
    return win, start + 1, how


def read_d_genes(path, contig, locus_start):
    """D gene calls for one contig, as 0-based locus offsets.

    The D cluster sits at one end of the V cluster and fixes the polarity of
    the locus: a V gene in germline orientation transcribes towards D. The
    caller mirrors D calls onto both strands exactly as it does V calls, so
    only the positions are used here, never the strands.
    """
    if not os.path.exists(path):
        return pd.DataFrame(columns=['rel_pos'])
    df = pd.read_csv(path)
    df = df[(df['Contig'] == contig) & (df['GeneType'] == 'D')].copy()
    if df.empty:
        return pd.DataFrame(columns=['rel_pos'])
    df['rel_pos'] = df['Pos'] - locus_start - 1
    return df[['rel_pos']].sort_values('rel_pos').reset_index(drop=True)


def d_polarity(d_df, rep):
    """Which way along the locus the D cluster lies from the repeat.

    Returns ('+', n, offset) when D is at higher locus coordinates than the
    repeat -- so a germline-oriented V gene in the repeat points '+' -- and
    ('-', n, offset) when it is at lower ones. With no D calls the polarity is
    unknown and the strand the caller reported is used as it stands.
    """
    if d_df.empty:
        return None, 0, float('nan')
    mid_d = float(d_df['rel_pos'].median())
    mid_r = (int(rep['arm_a_start']) + int(rep['arm_b_end'])) / 2.0
    return ('+' if mid_d > mid_r else '-'), len(d_df), mid_d


def read_genes(path, contig, locus_start):
    """V gene calls for one contig, as 0-based half-open locus offsets.

    `Sequence` is already in gene orientation -- reverse complemented for minus
    strand calls -- so it is compared across arms as it stands.
    """
    df = pd.read_csv(path, sep='\t')
    df = df[(df['Contig'] == contig) & (df['GeneType'] == 'V')].copy()
    df['Sequence'] = df['Sequence'].str.upper()
    df['rel_start'] = df['Pos'] - locus_start - 1
    df['length'] = df['Sequence'].str.len()
    df['rel_end'] = df['rel_start'] + df['length']
    keep = ['rel_start', 'rel_end', 'length', 'Strand', 'Sequence']
    if 'Productive' in df.columns:
        keep.append('Productive')
    return df[keep].sort_values('rel_start').reset_index(drop=True)


# -------------------------------------------------------------- candidates ----

def candidate_repeats(inv, genes, args):
    """Inverted repeats passing the filters, de-duplicated A-B / B-A."""
    gs = genes['rel_start'].values
    ge = genes['rel_end'].values
    rows = []
    for _, h in inv.iterrows():
        if h['diagonal'] and not args.diagonal_halves:
            continue
        a0, a1 = int(h['start1']), int(h['end1'])
        b0, b1 = int(h['start2']), int(h['end2'])
        if h['diagonal']:
            # Split the palindrome at its midpoint: the two halves are each
            # other's reverse complement, which is what makes it a hairpin.
            mid = (a0 + a1) // 2
            a0, a1, b0, b1 = a0, mid, mid + 1, a1
        # Always call the leftmost arm A, so `spacer` is positive and the
        # figure draws the repeat in locus order whichever way LASTZ reported it
        if b0 < a0:
            a0, a1, b0, b1 = b0, b1, a0, a1
        la, lb = a1 - a0 + 1, b1 - b0 + 1
        if not (args.min_arm <= la <= args.max_arm):
            continue
        if h['identity'] < args.min_identity:
            continue
        # genes wholly inside each arm, in 0-based locus offsets
        n1 = int(((gs >= a0 - 1) & (ge <= a1)).sum())
        n2 = int(((gs >= b0 - 1) & (ge <= b1)).sum())
        if min(n1, n2) < args.min_genes:
            continue
        rows.append(dict(arm_a_start=a0, arm_a_end=a1, arm_b_start=b0,
                         arm_b_end=b1, arm_a_len=la, arm_b_len=lb,
                         spacer=b0 - a1 - 1, identity=h['identity'],
                         diagonal=bool(h['diagonal']), n_genes_a=n1,
                         n_genes_b=n2))
    if not rows:
        return pd.DataFrame(columns=['arm_a_start', 'arm_a_end', 'arm_b_start',
                                     'arm_b_end', 'arm_a_len', 'arm_b_len',
                                     'spacer', 'identity', 'diagonal',
                                     'n_genes_a', 'n_genes_b'])
    df = pd.DataFrame(rows)
    # A-B and B-A are the same repeat reported twice; keep one.
    df['key'] = [
        '|'.join(sorted([f"{r.arm_a_start}-{r.arm_a_end}",
                         f"{r.arm_b_start}-{r.arm_b_end}"]))
        for r in df.itertuples()]
    df = (df.sort_values(['identity', 'arm_a_len'], ascending=False)
            .drop_duplicates('key')
            .drop(columns='key')
            .reset_index(drop=True))
    return df


# --------------------------------------------------------------- alignment ----

def clustalo(records, clustalo_bin, outfmt='clu', wrap=None):
    """Align `records` [(name, seq)] and return the output text."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, 'in.fa')
        out = os.path.join(tmp, 'out.aln')
        with open(fa, 'w') as fh:
            for name, seq in records:
                fh.write(f'>{name}\n{seq}\n')
        cmd = [clustalo_bin, '-i', fa, '-o', out, '--force',
               f'--outfmt={outfmt}']
        if wrap:
            cmd.append(f'--wrap={wrap}')
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        with open(out) as fh:
            return fh.read()


def to_clustal(name_a, sa, name_b, sb, wrap):
    """Write two already-aligned strings as CLUSTAL, so the .aln file looks the
    same whether the alignment came from LASTZ or from Clustal Omega."""
    width = max(len(name_a), len(name_b)) + 4
    out = ['CLUSTAL O(1.2.3) multiple sequence alignment', '', '']
    for i in range(0, len(sa), wrap):
        ca, cb = sa[i:i + wrap], sb[i:i + wrap]
        stars = ''.join('*' if x == y and x != '-' else ' '
                        for x, y in zip(ca, cb))
        out.append(f'{name_a:<{width}}{ca}')
        out.append(f'{name_b:<{width}}{cb}')
        out.append(f'{"":<{width}}{stars}')
        out.append('')
    return '\n'.join(out)


def parse_clustal(text):
    """CLUSTAL text -> {name: aligned sequence}, order preserved."""
    seqs = {}
    order = []
    for line in text.split('\n')[1:]:
        if not line.strip() or line[0].isspace():
            continue
        parts = line.split()
        if len(parts) != 2:
            continue
        name, chunk = parts
        if name not in seqs:
            seqs[name] = []
            order.append(name)
        seqs[name].append(chunk)
    return {n: ''.join(seqs[n]) for n in order}


def column_offsets(aligned):
    """For each alignment column, the 0-based offset into the ungapped sequence.

    Gap columns get the offset of the next real base, flagged by `is_gap`.
    """
    offs = []
    i = 0
    for ch in aligned:
        if ch == '-':
            offs.append((i, True))
        else:
            offs.append((i, False))
            i += 1
    return offs


def pairwise_identity(a, b, clustalo_bin):
    """Percent identity of two sequences over the longer one.

    Normalising by the longer sequence rather than by alignment length keeps a
    short partial gene from scoring as a perfect match to a full-length one.
    """
    if a == b:
        return 100.0
    aln = parse_clustal(clustalo(
        [('a', a), ('b', b)], clustalo_bin, outfmt='clu'))
    x, y = list(aln.values())
    same = sum(1 for p, q in zip(x, y) if p == q and p != '-')
    return 100.0 * same / max(len(a), len(b))


# ------------------------------------------------------------------- arms  ----

def arm_tables(locus_seq, rep, genes, clustalo_bin, wrap, text_path=None):
    """Align the two arms and map both arms' V genes onto the columns.

    Arm A is taken forward. Arm B is reverse complemented, so a position `p` in
    the locus lands at column offset `b_end0 - p` inside the arm-B string, and a
    gene's start and end swap places. Strands flip with it.
    """
    a0, a1 = int(rep['arm_a_start']), int(rep['arm_a_end'])
    b0, b1 = int(rep['arm_b_start']), int(rep['arm_b_end'])
    # LASTZ coordinates are 1-based inclusive; the locus string is 0-based.
    a_lo, a_hi = a0 - 1, a1            # half-open, 0-based
    b_lo, b_hi = b0 - 1, b1
    arm_a = locus_seq[a_lo:a_hi]
    arm_b_rc = revcomp(locus_seq[b_lo:b_hi])

    name_a = f'armA_{a0}_{a1}'
    name_b = f'armB_{b1}_{b0}_rc'

    # Prefer LASTZ's own alignment of this hit -- it is the one the inversion
    # calls and the dot plot come from -- and fall back to re-aligning.
    lastz_text = read_text_alignment(text_path, a0, a1, b0, b1) if text_path else None
    if lastz_text is not None:
        sa, sb = lastz_text
        source = 'lastz'
        text = to_clustal(name_a, sa, name_b, sb, wrap)
    else:
        source = 'clustalo'
        text = clustalo([(name_a, arm_a), (name_b, arm_b_rc)],
                        clustalo_bin, outfmt='clu', wrap=wrap)
        aln = parse_clustal(text)
        sa, sb = aln[name_a], aln[name_b]

    off_a = column_offsets(sa)
    off_b = column_offsets(sb)
    cols = pd.DataFrame({
        'column': range(1, len(sa) + 1),
        'base_a': list(sa),
        'base_b': list(sb),
        'arm_a_offset': [o for o, _ in off_a],
        'arm_b_offset': [o for o, _ in off_b],
        'rel_a': [a_lo + o for o, _ in off_a],
        'rel_b': [b_hi - 1 - o for o, _ in off_b],
    })
    cols['match'] = (cols['base_a'] == cols['base_b']) & (cols['base_a'] != '-')
    cols['gap'] = (cols['base_a'] == '-') | (cols['base_b'] == '-')

    # arm offset -> alignment column, for placing the gene tracks
    col_of_a = {}
    col_of_b = {}
    for c, (o, is_gap) in enumerate(off_a, start=1):
        if not is_gap:
            col_of_a.setdefault(o, c)
    for c, (o, is_gap) in enumerate(off_b, start=1):
        if not is_gap:
            col_of_b.setdefault(o, c)

    # Homology reference for the whole locus, not just these arms: a short arm
    # may hold too few certain genes to seed a pool of its own.
    pool = build_v_kmer_pool(genes['Sequence'])
    hom = {g.Index: homology_scores(g.Sequence, pool)
           for g in genes.itertuples()}

    gene_rows = []
    for arm, lo, hi, col_of, rc in (('A', a_lo, a_hi, col_of_a, False),
                                    ('B', b_lo, b_hi, col_of_b, True)):
        inside = genes[(genes['rel_start'] >= lo) & (genes['rel_end'] <= hi)]
        for n, g in enumerate(inside.itertuples(), start=1):
            if rc:
                o_start = hi - g.rel_end          # arm-string offsets after rc
                o_end = hi - g.rel_start
                strand = '-' if g.Strand == '+' else '+'
            else:
                o_start = g.rel_start - lo
                o_end = g.rel_end - lo
                strand = g.Strand
            gene_rows.append(dict(
                arm=arm, gene_id=f'{arm}{n}', sequence=g.Sequence,
                hom_fwd=hom.get(g.Index, (0.0, 0.0))[0],
                hom_rev=hom.get(g.Index, (0.0, 0.0))[1],
                rel_start=g.rel_start,
                rel_end=g.rel_end, length=g.length, strand=g.Strand,
                strand_in_alignment=strand,
                productive=getattr(g, 'Productive', None),
                arm_offset_start=o_start, arm_offset_end=o_end,
                column_start=col_of.get(o_start),
                column_end=col_of.get(max(o_end - 1, o_start)),
            ))
    gene_df = pd.DataFrame(gene_rows)
    if not gene_df.empty:
        gene_df = gene_df.sort_values(['arm', 'arm_offset_start'])
        # renumber within each arm along the alignment, so A1 pairs with B1
        gene_df['gene_id'] = [f"{r.arm}{i}" for r, i in zip(
            gene_df.itertuples(),
            gene_df.groupby('arm').cumcount() + 1)]
    return (text, cols, gene_df, arm_a, arm_b_rc, name_a, name_b, source,
            alignment_identity(sa, sb))


# ------------------------------------------------- V gene positions & pairs ----

CODON_TABLE = {}
for _i, _c in enumerate(
        'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'):
    CODON_TABLE[('TCAG'[_i // 16] + 'TCAG'[_i // 4 % 4] + 'TCAG'[_i % 4])] = _c

# Framework motifs of an avian IGHV: FR1 at the start, FR2 around the first
# conserved Trp, FR3 at the conserved Cys that opens CDR3. They only read in
# the gene's own orientation, which is what makes them a strand test.
V_MOTIFS = (re.compile(r'[LV]ESGG'), re.compile(r'W[IV][RK]Q'),
            re.compile(r'Y[FY]C[AG]'))


def translate(seq):
    seq = seq.upper()
    return ''.join(CODON_TABLE.get(seq[i:i + 3], 'X')
                   for i in range(0, len(seq) - 2, 3))


def v_motif_score(seq):
    """How many V framework motifs a call shows, in its best reading frame.

    `Sequence` is stored in the call's own orientation, so a call that really
    is a V gene translates into the frameworks and a call of the opposite
    strand at the same place does not. Across a whole IGH locus about half of
    all V calls score 0 in every frame -- those are the mirrored ones.
    """
    if not isinstance(seq, str) or len(seq) < 60:
        return 0
    return max(sum(bool(m.search(translate(seq[f:]))) for m in V_MOTIFS)
               for f in (0, 1, 2))


KMER_K = 12
KMER_MIN = 0.20          # a call must share this much with real V sequence
KMER_RATIO = 3.0         # ... and this many times more than its mirror does


def kmer_set(seq, k=KMER_K):
    seq = seq.upper()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def build_v_kmer_pool(sequences, k=KMER_K, min_motif=2):
    """K-mers of the calls that are certainly V genes, as a homology reference.

    Seeded only from calls carrying at least `min_motif` framework motifs, so
    the pool cannot be contaminated by the mirrors it is meant to detect --
    which is exactly what went wrong in `iterative_search`, whose own
    reference set is about half mirror sequence by the final iteration.
    """
    pool = set()
    for s in sequences:
        if isinstance(s, str) and v_motif_score(s) >= min_motif:
            pool |= kmer_set(s, k)
    return pool


def homology_scores(seq, pool, k=KMER_K):
    """How much of a call is real V sequence, read forwards and backwards.

    Returns (as stored, reverse complemented). This is the test that matters
    for PSEUDOGENES: a truncated, frameshifted or stop-ridden donor gene is
    still homologous to the functional V genes at the DNA level, so it scores
    here even when it translates into nothing. Its mirror does not.
    """
    if not pool or not isinstance(seq, str) or len(seq) < k + 1:
        return 0.0, 0.0
    f = kmer_set(seq, k)
    r = kmer_set(revcomp(seq.upper()), k)
    return ((len(f & pool) / len(f)) if f else 0.0,
            (len(r & pool) / len(r)) if r else 0.0)


def _hom(c):
    return (getattr(c, 'hom_fwd', 0.0) or 0.0,
            getattr(c, 'hom_rev', 0.0) or 0.0)


def resolve_strand(p, d_strand):
    """One orientation for a merged V gene position (see merge_calls_to_positions).

    The caller mirrors nearly every V call onto the opposite strand, so a
    position's `Strand` values are usually one '+' and one '-'. Two tests tell
    them apart, in this order:

    1. HOMOLOGY (`hom_fwd` / `hom_rev`, set by `homology_scores()` when a
       k-mer pool was built). Does the call share k-mers with the locus's
       certain V genes as stored, or only once reverse complemented? This is
       the test to trust, because many avian V genes are PSEUDOGENES -- in
       chicken most of the locus is truncated, frameshifted donors used for
       gene conversion, which never translate into a clean framework but are
       still unmistakably V sequence.

    2. MOTIFS, as a fallback where no pool could be built (too few certain
       genes in the locus to seed one).

    A lone call that is clearly a MIRROR is not discarded: it still marks a
    gene, just on the other strand, so the strand is flipped and the position
    counted (`flipped`). Only a call that matches nothing either way is left
    undecided.
    """
    calls = p['calls']
    strands = {c.strand for c in calls}
    flip = {'+': '-', '-': '+'}
    have_pool = any(sum(_hom(c)) > 0 for c in calls)

    if have_pool:
        if len(strands) > 1:
            # mirrored pair: whichever call is V sequence as stored is the gene
            fwd = [_hom(c)[0] for c in calls]
            best = max(fwd)
            if best >= KMER_MIN and fwd.count(best) == 1:
                return _strand_row(p, calls[fwd.index(best)].strand, 'homology')
        else:
            f, r = max((_hom(c) for c in calls), key=sum)
            s_called = next(iter(strands))
            if f >= KMER_MIN and f > KMER_RATIO * r:
                return _strand_row(p, s_called, 'called')
            if r >= KMER_MIN and r > KMER_RATIO * f:
                # the call is the mirror; the gene is on the other strand
                return _strand_row(p, flip[s_called], 'flipped')

    # ---- fallback: the framework motifs ------------------------------
    if len(strands) == 1:
        hit = any(v_motif_score(getattr(c, 'sequence', None)) > 0 for c in calls)
        return _strand_row(p, strands.pop(),
                           'called' if hit else 'called_nomotif')
    scores = [v_motif_score(getattr(c, 'sequence', None)) for c in calls]
    best = max(scores)
    if best > 0 and scores.count(best) == 1:
        return _strand_row(p, calls[scores.index(best)].strand, 'motif')
    if d_strand is not None:
        return _strand_row(p, d_strand if p['arm'] == 'A' else flip[d_strand],
                           'polarity')
    return _strand_row(p, calls[0].strand, 'ambiguous')


def _strand_row(p, s_locus, source):
    # arm B is drawn reverse complemented, so its arrow flips in that frame
    in_aln = s_locus if p['arm'] == 'A' else {'+': '-', '-': '+'}[s_locus]
    return dict(strand_locus=s_locus, strand_in_alignment=in_aln,
                strand_source=source)


def merge_calls_to_positions(gene_df, min_overlap=50, d_strand=None):
    """Collapse overlapping V calls into V gene positions, per arm.

    The gene caller mirrors nearly every V call onto the opposite strand: of
    the 90 chickadee IGH positions that carry two calls, all 90 carry one '+'
    and one '-' (house finch 64/64, tawny owl likewise). Half of all V calls
    translate with no V framework motif in any reading frame, so one call of
    each mirrored pair is spurious -- but `Productive` does not say which, and
    IgDetective, which would decide it on RSS grounds, produced no IGH output
    anywhere in this dataset (all 361 `predicted_genes_IGH` directories are
    empty). Counting both calls makes an arm look twice as gene-rich as it is
    and gives a figure two labels where a reader sees one gene, so calls whose
    spans overlap by more than `min_overlap` bp are merged into one position,
    keeping every call in `calls` without claiming each is a separate gene.

    `strand_locus` is the single orientation drawn for the position, and
    `strand_source` says where it came from:

      called    one call only and it translates as a V gene, so its strand
                stands.
      called_nomotif
                one call only and it does NOT translate as a V gene -- most
                likely a mirror whose partner went uncalled. The strand is
                recorded but should not be counted.
      polarity  the calls mirror each other, so the strand is taken from the
                locus polarity instead: `d_strand` is the strand that points
                towards the D cluster, arm A is drawn in that orientation and
                arm B opposite to it, since the arms of an inverted repeat
                necessarily point opposite ways. Which arm is the germline
                one is a convention here, not a measurement.
      ambiguous mirrored calls with no D cluster to orient them; the first
                call's strand is used.
    """
    out = []
    for arm, sub in gene_df.groupby('arm'):
        sub = sub.sort_values('rel_start')
        cur = None
        for r in sub.itertuples():
            if cur is not None and r.rel_start < cur['rel_end'] - min_overlap:
                cur['rel_end'] = max(cur['rel_end'], r.rel_end)
                cur['calls'].append(r)
            else:
                if cur is not None:
                    out.append(cur)
                cur = dict(arm=arm, rel_start=r.rel_start, rel_end=r.rel_end,
                           calls=[r])
        if cur is not None:
            out.append(cur)
    rows = []
    counters = {}
    for p in out:
        arm = p['arm']
        counters[arm] = counters.get(arm, 0) + 1
        cs = [c for c in p['calls'] if c.column_start == c.column_start]
        rows.append(dict(
            arm=arm, position_id=f"{arm}{counters[arm]}",
            rel_start=p['rel_start'], rel_end=p['rel_end'],
            length=p['rel_end'] - p['rel_start'],
            n_calls=len(p['calls']),
            calls=','.join(c.gene_id for c in p['calls']),
            strands=','.join(c.strand for c in p['calls']),
            **resolve_strand(p, d_strand),
            n_productive=int(sum(1 for c in p['calls']
                                 if getattr(c, 'productive', False) is True)),
            column_start=min(c.column_start for c in cs) if cs else None,
            column_end=max(c.column_end for c in cs) if cs else None,
        ))
    df = pd.DataFrame(rows)
    # arm B is reverse complemented in the alignment, so numbering it along the
    # locus runs opposite to the alignment; renumber B along the locus anyway
    # and let the pairing show the mirror.
    return df.sort_values(['arm', 'rel_start']).reset_index(drop=True)


def pair_positions(positions, cols):
    """Match arm-A V positions to arm-B ones by where they sit in the alignment.

    This is the only correspondence that means anything. Pairing by best
    sequence identity picks the most similar gene anywhere in the other arm,
    which in a locus where every V gene resembles every other V gene is not the
    same question, and it gets the answer wrong: in the tawny owl it paired A1
    with B1 at 66% when A1 and B8 occupy the same alignment columns. Because
    arm B is reverse complemented, the alignment pairs the first position of
    arm A with the last of arm B, which is what an inverted repeat means.

    Identity is read off the arm alignment over the columns the two positions
    share, so it is on the same footing as every other identity in the figure.
    """
    A = positions[positions['arm'] == 'A']
    B = positions[positions['arm'] == 'B']
    match = cols['match'].to_numpy()
    gap = cols['gap'].to_numpy()
    rows = []
    for a in A.itertuples():
        if a.column_start != a.column_start:
            continue
        best, best_ov = None, 0
        for b in B.itertuples():
            if b.column_start != b.column_start:
                continue
            ov = (min(a.column_end, b.column_end)
                  - max(a.column_start, b.column_start) + 1)
            if ov > best_ov:
                best, best_ov = b, ov
        if best is None or best_ov <= 0:
            # No arm-B position is aligned to this one. That is a real finding
            # -- the arms differ in gene content -- so keep the row complete
            # rather than dropping the gene's details with its partner.
            rows.append(dict(
                a_position=a.position_id, a_rel_start=a.rel_start,
                a_rel_end=a.rel_end, a_calls=a.calls, a_strands=a.strands,
                a_n_calls=a.n_calls, a_n_productive=a.n_productive,
                a_column_start=a.column_start, a_column_end=a.column_end,
                b_position=None, overlap_columns=0, aligned_columns=0,
                identity=float('nan')))
            continue
        lo = int(max(a.column_start, best.column_start)) - 1
        hi = int(min(a.column_end, best.column_end))
        seg_match = match[lo:hi]
        seg_gap = gap[lo:hi]
        aligned = int((~seg_gap).sum())
        ident = 100 * int(seg_match.sum()) / aligned if aligned else float('nan')
        rows.append(dict(
            a_position=a.position_id, a_rel_start=a.rel_start,
            a_rel_end=a.rel_end, a_calls=a.calls, a_strands=a.strands,
            a_n_calls=a.n_calls, a_n_productive=a.n_productive,
            a_column_start=a.column_start, a_column_end=a.column_end,
            b_position=best.position_id, b_rel_start=best.rel_start,
            b_rel_end=best.rel_end, b_calls=best.calls,
            b_strands=best.strands, b_n_calls=best.n_calls,
            b_n_productive=best.n_productive,
            b_column_start=best.column_start, b_column_end=best.column_end,
            overlap_columns=int(best_ov), aligned_columns=aligned,
            identity=round(ident, 2)))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------- V pairs ----

def v_pair_tables(rep, genes, clustalo_bin, wrap, min_pair_identity):
    """Match each arm-A V gene to its best arm-B V gene and align the pairs.

    Best match, not mirror position: a repeat that has gained or lost a gene
    puts the mirror partner one gene out, and the identity then understates the
    similarity. The mirror-position partner is reported alongside so the two can
    be compared.
    """
    a0, a1 = int(rep['arm_a_start']), int(rep['arm_a_end'])
    b0, b1 = int(rep['arm_b_start']), int(rep['arm_b_end'])
    a_lo, a_hi, b_lo, b_hi = a0 - 1, a1, b0 - 1, b1

    ga = genes[(genes['rel_start'] >= a_lo) & (genes['rel_end'] <= a_hi)
               ].reset_index(drop=True)
    gb = genes[(genes['rel_start'] >= b_lo) & (genes['rel_end'] <= b_hi)
               ].reset_index(drop=True)
    if ga.empty or gb.empty:
        return pd.DataFrame(), '', pd.DataFrame(), []

    rows = []
    for i, a in enumerate(ga.itertuples()):
        best = None
        for j, b in enumerate(gb.itertuples()):
            ident = pairwise_identity(a.Sequence, b.Sequence, clustalo_bin)
            if best is None or ident > best[0]:
                best = (ident, j, b)
        ident, j, b = best
        # mirror partner: arm B is reversed, so gene i from A faces gene
        # (n_b - 1 - i) from B
        mi = len(gb) - 1 - i
        mirror = gb.iloc[mi] if 0 <= mi < len(gb) else None
        rows.append(dict(
            arm_a_gene=f'A{i + 1}', a_rel_start=a.rel_start,
            a_strand=a.Strand, a_length=a.length,
            a_productive=getattr(a, 'Productive', None),
            arm_b_gene=f'B{j + 1}', b_rel_start=b.rel_start,
            b_strand=b.Strand, b_length=b.length,
            b_productive=getattr(b, 'Productive', None),
            identity=round(ident, 2),
            mirror_b_gene=None if mirror is None else f'B{mi + 1}',
            mirror_is_best=None if mirror is None else bool(mi == j),
        ))
    pairs = pd.DataFrame(rows)

    # Align only the pairs worth printing, in arm order, each pair adjacent.
    chosen = pairs[pairs['identity'] >= min_pair_identity]
    records = []
    for r in chosen.itertuples():
        a = ga[ga['rel_start'] == r.a_rel_start].iloc[0]
        b = gb[gb['rel_start'] == r.b_rel_start].iloc[0]
        records.append((f'{r.arm_a_gene}_{r.a_rel_start}_{a.Strand}',
                        a['Sequence']))
        records.append((f'{r.arm_b_gene}_{r.b_rel_start}_{b.Strand}',
                        b['Sequence']))
    if len(records) < 2:
        return pairs, '', pd.DataFrame(), records

    text = clustalo(records, clustalo_bin, outfmt='clu', wrap=wrap)
    aln = parse_clustal(text)
    long_rows = []
    for name, seq in aln.items():
        gene_id, rel, strand = name.split('_')
        offs = column_offsets(seq)
        for c, (base, (o, is_gap)) in enumerate(zip(seq, offs), start=1):
            long_rows.append(dict(sequence=name, gene_id=gene_id,
                                  arm=gene_id[0], rel_start=int(rel),
                                  strand=strand, column=c, base=base,
                                  gene_offset=None if is_gap else o))
    return pairs, text, pd.DataFrame(long_rows), records


# -------------------------------------------------------------------- main ----

def main():
    p = argparse.ArgumentParser(
        description="Align the two arms of an inverted repeat at nucleotide "
                    "resolution, and the V genes inside them.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('-i', '--input_dir', required=True,
                   help="Top-level input directory")
    p.add_argument('--order', required=True)
    p.add_argument('--species', required=True)
    p.add_argument('--haplotype', required=True)
    p.add_argument('--locus', default='IGH', choices=['IGH', 'IGL'])
    p.add_argument('--contig', default=None,
                   help="Contig to use; default is the one with the most V genes")
    p.add_argument('-o', '--outdir', default=None,
                   help="Where the tables go; default is a repeat_alignment/ "
                        "folder under the haplotype directory, so nothing but "
                        "code lands in the repo")
    p.add_argument('--label', default=None,
                   help="Short tag in the output filenames; default is the "
                        "arm A start")

    g = p.add_argument_group('choosing the repeat')
    g.add_argument('--arms', default=None,
                   help="Exactly this pair, as A_START-A_END,B_START-B_END in "
                        "LASTZ (1-based) locus coordinates")
    g.add_argument('--auto', action='store_true',
                   help="Take the best-scoring pair passing the filters")
    g.add_argument('--list', action='store_true',
                   help="Write candidates.tsv and stop")
    g.add_argument('--min-arm', type=int, default=1000,
                   help="Shortest arm to consider")
    g.add_argument('--max-arm', type=int, default=4000,
                   help="Longest arm to consider; the default keeps the arm "
                        "alignment to a few printed pages")
    g.add_argument('--min-identity', type=float, default=85.0,
                   help="Lowest LASTZ identity to consider")
    g.add_argument('--merge-overlap', type=int, default=50,
                   help="V calls whose spans overlap by more than this many bp "
                        "are one V gene position, not two genes")
    g.add_argument('--min-genes', type=int, default=3,
                   help="Fewest V genes in either arm")
    g.add_argument('--palindromes',
                   help="palindromes.tsv from inversions/hairpin.py. When the "
                        "two arms are the halves of a diagonal inversion that "
                        "appears there, its row is written out as hairpin.tsv "
                        "so the figure can show the fold-back test beside the "
                        "alignment. Default: INPUT_DIR/palindromes.tsv")
    g.add_argument('--diagonal-halves', action='store_true',
                   help="Also consider diagonal (self-palindromic) hits, split "
                        "at their midpoint")

    z = p.add_argument_group('the zoom figure')
    z.add_argument('--window', type=int, default=20000,
                   help="Span of the dot plot window, centred on the repeat")
    z.add_argument('--dot-minlen', type=int, default=1000,
                   help="Shortest self-alignment hit to draw in the dot plot. "
                        "A V gene matches every other V gene, so at the 250 bp "
                        "used for counting inversions the plot is a solid "
                        "lattice; 1 kb keeps the structure and drops the "
                        "gene-on-gene hits, as plot_read_support.R does")
    z.add_argument('--dot-minpi', type=float, default=75.0,
                   help="Identity floor for the dot plot, in percent. The "
                        "default matches the --min-pi 75 the published "
                        "PatchWorkPlot figures use, so this panel and those "
                        "share a colour scale; 0 draws everything")
    z.add_argument('--zoom-width', type=int, default=80,
                   help="Columns of nucleotide to print beside the dot plot")
    z.add_argument('--zoom-pick',
                   choices=['representative', 'best', 'worst', 'gene'],
                   default='representative',
                   help="Which window to print: the one whose identity is "
                        "closest to the whole alignment's, the most or least "
                        "similar, or one centred on the longest V gene")
    z.add_argument('--zoom-min-ungapped', type=float, default=0.95,
                   help="Smallest fraction of the printed window that must be "
                        "real alignment rather than gap. A gap column shows a "
                        "reader nothing, so a window full of them wastes the "
                        "panel")
    z.add_argument('--zoom-edge-margin', type=float, default=0.03,
                   help="Fraction of the alignment at each end that --zoom-pick "
                        "will not take the window from")
    z.add_argument('--zoom-at', type=int, default=None,
                   help="Start the printed window at this alignment column, "
                        "overriding --zoom-pick")

    a = p.add_argument_group('alignment')
    a.add_argument('--wrap', type=int, default=60,
                   help="Columns per block in the CLUSTAL output")
    a.add_argument('--min-pair-identity', type=float, default=90.0,
                   help="Lowest identity for a V pair to enter v_pairs.aln")
    a.add_argument('--no-lastz-text', action='store_true',
                   help="Re-align the arms with Clustal Omega instead of using "
                        "LASTZ's own alignment from {Contig}_{Locus}_text.tsv")
    a.add_argument('--clustalo', default='clustalo',
                   help="Path to the clustalo executable")

    args = p.parse_args()

    contig, numv, locus_start = pick_contig(
        args.input_dir, args.order, args.species, args.haplotype,
        args.locus, args.contig)
    paths = locus_paths(args.input_dir, args.order, args.species,
                        args.haplotype, args.locus, contig, numv)
    for key in ('fasta', 'selfaln', 'genes'):
        if not os.path.exists(paths[key]):
            raise SystemExit(f"missing input: {paths[key]}")

    locus_seq = read_fasta_seq(paths['fasta'])
    aln, inv = read_self_alignment(paths['selfaln'])
    genes = read_genes(paths['genes'], contig, locus_start)
    d_genes = read_d_genes(paths['dgenes'], contig, locus_start)
    print(f"{args.order}/{args.species}/{args.haplotype} {args.locus} "
          f"{contig}: locus {len(locus_seq):,} bp, {len(genes)} V calls, "
          f"{len(inv)} inverted self-alignment hits")

    outdir = args.outdir or os.path.join(paths['hap_dir'], 'repeat_alignment')
    os.makedirs(outdir, exist_ok=True)

    cands = candidate_repeats(inv, genes, args)
    print(f"{len(cands)} inverted repeats pass the filters "
          f"(arm {args.min_arm:,}-{args.max_arm:,} bp, "
          f"identity >= {args.min_identity}%, >= {args.min_genes} V per arm)")

    if args.list or args.auto:
        cpath = os.path.join(
            outdir, f'{args.haplotype}_{args.locus}_candidates.tsv')
        cands.to_csv(cpath, sep='\t', index=False)
        print(f"  wrote {cpath}")
        if not cands.empty:
            print(cands.head(15).to_string(index=False))
    if args.list:
        return

    if args.arms:
        try:
            aa, bb = args.arms.split(',')
            a0, a1 = (int(x) for x in aa.split('-'))
            b0, b1 = (int(x) for x in bb.split('-'))
        except ValueError:
            raise SystemExit("--arms wants A_START-A_END,B_START-B_END")
        gs, ge = genes['rel_start'].values, genes['rel_end'].values
        hit = inv[(inv['start1'] == a0) & (inv['end1'] == a1)
                  & (inv['start2'] == b0) & (inv['end2'] == b1)]
        if not len(hit):
            hit = inv[(inv['start1'] == b0) & (inv['end1'] == b1)
                      & (inv['start2'] == a0) & (inv['end2'] == a1)]
        if b0 < a0:   # same normalisation as the candidate list
            a0, a1, b0, b1 = b0, b1, a0, a1
        rep = dict(arm_a_start=a0, arm_a_end=a1, arm_b_start=b0, arm_b_end=b1,
                   arm_a_len=a1 - a0 + 1, arm_b_len=b1 - b0 + 1,
                   spacer=b0 - a1 - 1,
                   identity=float(hit['identity'].iloc[0]) if len(hit) else float('nan'),
                   diagonal=bool(a0 == b0 and a1 == b1),
                   n_genes_a=int(((gs >= a0 - 1) & (ge <= a1)).sum()),
                   n_genes_b=int(((gs >= b0 - 1) & (ge <= b1)).sum()))
        if not len(hit):
            print("  note: that pair is not a LASTZ hit in this locus; "
                  "identity will be reported from the alignment only")
    elif args.auto:
        if cands.empty:
            raise SystemExit("nothing passed the filters; loosen them or "
                             "pass --arms")
        rep = cands.iloc[0].to_dict()
    else:
        raise SystemExit("pass one of --arms, --auto or --list")

    label = args.label or str(int(rep['arm_a_start']))
    prefix = os.path.join(
        outdir, f'{args.haplotype}_{args.locus}_{label}_')
    print(f"\nrepeat: arm A {int(rep['arm_a_start']):,}-{int(rep['arm_a_end']):,} "
          f"({int(rep['arm_a_len']):,} bp, {rep['n_genes_a']} V)  "
          f"arm B {int(rep['arm_b_start']):,}-{int(rep['arm_b_end']):,} "
          f"({int(rep['arm_b_len']):,} bp, {rep['n_genes_b']} V)  "
          f"spacer {int(rep['spacer']):,} bp  LASTZ {rep['identity']}%")

    (text, cols, gene_df, arm_a, arm_b_rc, name_a, name_b, aln_source,
     ident) = arm_tables(locus_seq, rep, genes, args.clustalo, args.wrap,
                         text_path=None if args.no_lastz_text
                         else paths['selfaln_text'])
    with open(prefix + 'arms.fa', 'w') as fh:
        fh.write(f'>{name_a}\n{arm_a}\n>{name_b}\n{arm_b_rc}\n')
    with open(prefix + 'arms.aln', 'w') as fh:
        fh.write(text)
    cols.to_csv(prefix + 'arm_columns.tsv', sep='\t', index=False)
    gene_df.to_csv(prefix + 'arm_genes.tsv', sep='\t', index=False)

    n_col = len(cols)
    n_match = int(cols['match'].sum())
    n_gap = int(cols['gap'].sum())
    print(f"  arm alignment ({aln_source}): {n_col:,} columns, "
          f"{n_match:,} identical -- {ident['over_aligned']:.1f}% of aligned "
          f"bases (LASTZ's id%), {ident['over_columns']:.1f}% of all columns; "
          f"{n_gap:,} gap columns -> {-(-n_col // args.wrap)} blocks "
          f"of {args.wrap}")

    pairs, ptext, pcols, precs = v_pair_tables(
        rep, genes, args.clustalo, args.wrap, args.min_pair_identity)
    if not pairs.empty:
        pairs.to_csv(prefix + 'v_pairs.tsv', sep='\t', index=False)
        with open(prefix + 'v_pairs.fa', 'w') as fh:
            for name, seq in precs:
                fh.write(f'>{name}\n{seq}\n')
        if ptext:
            with open(prefix + 'v_pairs.aln', 'w') as fh:
                fh.write(ptext)
            pcols.to_csv(prefix + 'v_pair_columns.tsv', sep='\t', index=False)
        top = pairs.sort_values('identity', ascending=False)
        print(f"  V pairs: {len(pairs)} arm-A genes matched; "
              f"{int((pairs['identity'] >= args.min_pair_identity).sum())} at "
              f">= {args.min_pair_identity}%, best {top['identity'].iloc[0]:.1f}%")
        print(top.head(8)[['arm_a_gene', 'a_rel_start', 'a_strand',
                           'arm_b_gene', 'b_rel_start', 'b_strand',
                           'identity']].to_string(index=False))

    # ---- locus polarity from the D cluster, which orients the arrows ----
    d_strand, n_d, d_mid = d_polarity(d_genes, rep)
    if d_strand is None:
        print("  D cluster: none called on this contig -- mirrored V calls "
              "keep the strand the caller reported")
    else:
        side = 'downstream' if d_strand == '+' else 'upstream'
        print(f"  D cluster: {n_d} call(s) at ~{int(d_mid):,} ({side} of the "
              f"repeat), so a germline-oriented V gene here points "
              f"'{d_strand}'")

    # ---- V gene positions, and which faces which across the repeat -----
    positions = pd.DataFrame()
    gene_pairs = pd.DataFrame()
    if not gene_df.empty:
        positions = merge_calls_to_positions(gene_df, args.merge_overlap,
                                             d_strand)
        positions.to_csv(prefix + 'gene_positions.tsv', sep='\t', index=False)
        gene_pairs = pair_positions(positions, cols)
        gene_pairs.to_csv(prefix + 'arm_gene_pairs.tsv', sep='\t', index=False)
        na = int((positions['arm'] == 'A').sum())
        nb = int((positions['arm'] == 'B').sum())
        print(f"  V gene positions: arm A {na} (from {rep['n_genes_a']} calls), "
              f"arm B {nb} (from {rep['n_genes_b']} calls)")
        if not gene_pairs.empty:
            paired = gene_pairs['b_position'].notna().sum()
            print(f"  paired by alignment column ({paired} of "
                  f"{len(gene_pairs)} arm-A positions):")
            for r in gene_pairs.itertuples():
                if r.b_position is None or r.b_position != r.b_position:
                    print(f"    {r.a_position:>3} [{r.a_calls}] <-> "
                          f"  no arm-B position is aligned to it")
                    continue
                print(f"    {r.a_position:>3} [{r.a_calls}] <-> "
                      f"{str(r.b_position):>3} [{r.b_calls}]  "
                      f"{r.overlap_columns:>5} shared columns  "
                      f"{r.identity:6.1f}%")

    # ---- the zoom figure's two tables ---------------------------------
    # dot plot: a square window centred on the repeat, so both arms are in it
    centre = (rep['arm_a_start'] + rep['arm_b_end']) / 2
    lo = max(0, int(centre - args.window / 2))
    hi = min(len(locus_seq), int(centre + args.window / 2))
    dots = dotplot_segments(aln, lo, hi, args.dot_minlen, args.dot_minpi)
    dots.to_csv(prefix + 'dotplot.tsv', sep='\t', index=False)

    win_genes = genes[(genes['rel_end'] >= lo) & (genes['rel_start'] <= hi)
                      ].copy()
    win_genes['in_arm'] = ''
    for arm, s0, s1 in (('A', int(rep['arm_a_start']) - 1, int(rep['arm_a_end'])),
                        ('B', int(rep['arm_b_start']) - 1, int(rep['arm_b_end']))):
        inside = ((win_genes['rel_start'] >= s0) & (win_genes['rel_end'] <= s1))
        win_genes.loc[inside, 'in_arm'] = arm
    win_genes = win_genes.drop(columns=['Sequence'])
    win_genes.to_csv(prefix + 'window_genes.tsv', sep='\t', index=False)
    print(f"  dot plot window: {lo:,}-{hi:,} ({hi - lo:,} bp), "
          f"{len(dots)} hits >= {args.dot_minlen} bp and "
          f"{args.dot_minpi:g}% identity "
          f"({int(dots['inverted'].sum())} inverted), "
          f"{len(win_genes)} V calls")

    # printed nucleotide window
    genes_in_aln = gene_df[gene_df['column_start'].notna()] \
        if not gene_df.empty else None
    zoom, zoom_start, zoom_how = pick_zoom(
        cols, args.zoom_width, args.zoom_pick, genes_in_aln, args.zoom_at,
        min_ungapped=args.zoom_min_ungapped,
        edge_margin=args.zoom_edge_margin)
    z_aligned = int((~zoom['gap']).sum())
    zoom_ident = 100 * int(zoom['match'].sum()) / max(z_aligned, 1)
    zoom.to_csv(prefix + 'zoom.tsv', sep='\t', index=False)
    print(f"  printed window: columns {zoom_start:,}-"
          f"{zoom_start + len(zoom) - 1:,} ({zoom_how}), "
          f"{zoom_ident:.1f}% identical vs {ident['over_aligned']:.1f}% "
          f"over the whole alignment")

    summary = pd.DataFrame([dict(
        order=args.order, species=args.species, haplotype=args.haplotype,
        locus=args.locus, contig=contig, label=label,
        locus_start=locus_start, locus_length=len(locus_seq),
        arm_a_start=int(rep['arm_a_start']), arm_a_end=int(rep['arm_a_end']),
        arm_b_start=int(rep['arm_b_start']), arm_b_end=int(rep['arm_b_end']),
        arm_a_length=int(rep['arm_a_len']), arm_b_length=int(rep['arm_b_len']),
        spacer=int(rep['spacer']), lastz_identity=rep['identity'],
        diagonal=bool(rep['diagonal']),
        n_genes_a=int(rep['n_genes_a']), n_genes_b=int(rep['n_genes_b']),
        n_genes_a_productive=int(gene_df.query("arm == 'A'")['productive'].sum())
            if 'productive' in gene_df and not gene_df.empty else None,
        n_genes_b_productive=int(gene_df.query("arm == 'B'")['productive'].sum())
            if 'productive' in gene_df and not gene_df.empty else None,
        aln_source=aln_source, aln_columns=n_col, aln_identical=n_match,
        aln_percent_identity=round(ident['over_aligned'], 2),
        aln_percent_identity_all_columns=round(ident['over_columns'], 2),
        aln_gap_columns=n_gap, aln_blocks=-(-n_col // args.wrap),
        wrap=args.wrap,
        n_v_pairs=0 if pairs.empty else len(pairs),
        n_v_pairs_shown=0 if pairs.empty else int(
            (pairs['identity'] >= args.min_pair_identity).sum()),
        best_v_pair_identity=None if pairs.empty else float(
            pairs['identity'].max()),
        window_start=lo, window_end=hi, window_span=hi - lo,
        window_hits=len(dots), window_hits_inverted=int(dots['inverted'].sum()),
        window_genes=len(win_genes), dot_minlen=args.dot_minlen,
        d_strand=d_strand, n_d_genes=n_d, d_midpoint=d_mid,
        dot_minpi=args.dot_minpi,
        n_positions_a=int((positions['arm'] == 'A').sum())
            if not positions.empty else None,
        n_positions_b=int((positions['arm'] == 'B').sum())
            if not positions.empty else None,
        n_position_pairs=0 if gene_pairs.empty else int(
            gene_pairs['b_position'].notna().sum()),
        best_position_identity=None if gene_pairs.empty else float(
            gene_pairs['identity'].max()),
        zoom_start=zoom_start, zoom_width=len(zoom), zoom_pick=zoom_how,
        zoom_percent_identity=round(zoom_ident, 2),
        zoom_aligned_columns=z_aligned,
    )])
    summary.to_csv(prefix + 'summary.tsv', sep='\t', index=False)

    # The fold-back test for this same repeat, when it is one. Both the row
    # itself and the whole table go out: the figure plots this inversion
    # against the distribution of every other one, which is the only way to
    # say whether its centre is unusual.
    pal_path = args.palindromes or os.path.join(args.input_dir,
                                                'palindromes.tsv')
    found = hairpin_row(pal_path, args.haplotype, contig,
                        int(rep['arm_a_start']), int(rep['arm_b_end']))
    if found is None:
        print(f"  no palindromes.tsv at {pal_path}; no hairpin test written")
    else:
        row, pal = found
        if row is None:
            print(f"  this repeat is not a diagonal inversion in "
                  f"{os.path.basename(pal_path)}; no hairpin test written")
        else:
            pd.DataFrame([row]).to_csv(prefix + 'hairpin.tsv', sep='\t',
                                       index=False)
            pal.to_csv(prefix + 'hairpin_all.tsv', sep='\t', index=False)
            print(f"  hairpin test: whole {row['WholeIdentity']}%, "
                  f"centre 15 bp {row['MiddleIdentity15bp']}%, "
                  f"random 15 bp {row['RandomIdentity15bp']}% "
                  f"(against {len(pal):,} diagonal inversions)")

    print(f"\ntables written to {outdir} with prefix "
          f"{os.path.basename(prefix)}")


if __name__ == '__main__':
    main()
