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
        'genes': genes,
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
    """LASTZ self-alignment, inverted hits only, identity as a number."""
    df = pd.read_csv(path, sep='\t')
    df.columns = [c.lstrip('#') for c in df.columns]
    df = df.rename(columns={'start2+': 'start2', 'end2+': 'end2',
                            'id%': 'identity'})
    df['identity'] = df['identity'].astype(str).str.rstrip('%').astype(float)
    inv = df[df['strand2'] == '-'].copy()
    inv['arm_len'] = inv['end1'] - inv['start1'] + 1
    inv['diagonal'] = ((inv['start1'] == inv['start2'])
                       & (inv['end1'] == inv['end2']))
    return inv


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

def arm_tables(locus_seq, rep, genes, clustalo_bin, wrap):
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
                arm=arm, gene_id=f'{arm}{n}', rel_start=g.rel_start,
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
    return text, cols, gene_df, arm_a, arm_b_rc, name_a, name_b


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
    g.add_argument('--min-genes', type=int, default=3,
                   help="Fewest V genes in either arm")
    g.add_argument('--diagonal-halves', action='store_true',
                   help="Also consider diagonal (self-palindromic) hits, split "
                        "at their midpoint")

    a = p.add_argument_group('alignment')
    a.add_argument('--wrap', type=int, default=60,
                   help="Columns per block in the CLUSTAL output")
    a.add_argument('--min-pair-identity', type=float, default=90.0,
                   help="Lowest identity for a V pair to enter v_pairs.aln")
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
    inv = read_self_alignment(paths['selfaln'])
    genes = read_genes(paths['genes'], contig, locus_start)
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

    text, cols, gene_df, arm_a, arm_b_rc, name_a, name_b = arm_tables(
        locus_seq, rep, genes, args.clustalo, args.wrap)
    with open(prefix + 'arms.fa', 'w') as fh:
        fh.write(f'>{name_a}\n{arm_a}\n>{name_b}\n{arm_b_rc}\n')
    with open(prefix + 'arms.aln', 'w') as fh:
        fh.write(text)
    cols.to_csv(prefix + 'arm_columns.tsv', sep='\t', index=False)
    gene_df.to_csv(prefix + 'arm_genes.tsv', sep='\t', index=False)

    n_col = len(cols)
    n_match = int(cols['match'].sum())
    n_gap = int(cols['gap'].sum())
    print(f"  arm alignment: {n_col:,} columns, {n_match:,} identical "
          f"({100 * n_match / n_col:.1f}%), {n_gap:,} gap columns "
          f"-> {-(-n_col // args.wrap)} blocks of {args.wrap}")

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
        aln_columns=n_col, aln_identical=n_match,
        aln_percent_identity=round(100 * n_match / n_col, 2),
        aln_gap_columns=n_gap, aln_blocks=-(-n_col // args.wrap),
        wrap=args.wrap,
        n_v_pairs=0 if pairs.empty else len(pairs),
        n_v_pairs_shown=0 if pairs.empty else int(
            (pairs['identity'] >= args.min_pair_identity).sum()),
        best_v_pair_identity=None if pairs.empty else float(
            pairs['identity'].max()),
    )])
    summary.to_csv(prefix + 'summary.tsv', sep='\t', index=False)
    print(f"\ntables written to {outdir} with prefix "
          f"{os.path.basename(prefix)}")


if __name__ == '__main__':
    main()
