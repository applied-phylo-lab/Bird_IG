#!/usr/bin/env python3
"""Strand mirroring in the V gene calls, across every bird in the manuscript.

The gene caller writes nearly every V gene twice, once per strand. Two real V
genes cannot overlap by most of a ~300 bp gene, so where two calls sit on top
of each other one of them is an artefact. This script measures how far that
goes across the dataset, picks the real call of each pair, and reports MinDir
both before and after -- so the MinDir figure can be remade on genes rather
than on calls.

It reads the SAME table the MinDir figure reads (`gene_list.csv`), so the two
numbers are directly comparable, and it reuses `merge_calls_to_positions()` and
`v_motif_score()` from `extract_repeat_alignment.py` rather than restating them.

  python repeat_alignment/scan_strand_mirroring.py -i /local/storage/kav67/clean_birds
  python repeat_alignment/scan_strand_mirroring.py -i ... --locus all --write-genes

HOW A GENE'S STRAND IS CHOSEN. Calls overlapping by more than --merge-overlap
bp are one position. If the position has one call, its strand stands. If it has
calls on both strands, each is translated in its own orientation and scored for
the avian IGHV framework motifs (FR1 [LV]ESGG, FR2 W[IV][RK]Q, FR3 Y[FY]C[AG]),
which only read one way; the one that scores higher is the gene. If neither
scores, or they tie, the position is left undecided and is excluded from
mindir_genes -- guessing there would manufacture the very pattern being
measured.

COLUMNS in the per-contig output:

  source, contig, locus, order, species, haplotype
  n_calls             V calls on this contig, as gene_list.csv has them
  n_positions         calls merged into positions (one position = one gene)
  n_positions_multi   positions built from two or more calls
  n_multi_opposite    ... of those, how many carry BOTH strands (the mirroring)
  n_multi_same        ... how many carry only one strand (real tandem overlap)
  frac_multi_opposite n_multi_opposite / n_positions_multi
  n_no_motif          calls that translate with no V framework in any frame
  frac_no_motif       n_no_motif / n_calls -- expect ~0.5 if mirroring is real
  n_decided           positions that are a gene with a known strand, i.e.
                      strand_source 'motif' (mirrored pair, one call translates)
                      or 'called' (lone call that translates). Only these count
                      towards mindir_genes.
  n_undecided         positions that are not countable: 'called_nomotif' (lone
                      call that does not translate -- a mirror whose partner
                      went uncalled) and 'ambiguous' (neither call translates)
  n_src_motif, n_src_called, n_src_called_nomotif, n_src_ambiguous
                      the four above, counted
  n_plus, n_minus     decided genes per strand

  mindir_calls        MAJORITY STRAND FRACTION over raw calls: max(n+,n-)/total.
                      0.5 = evenly split, 1.0 = every call one way. This is what
                      plots/manuscript/mindir_tree.R computes today.
  mindir_genes        the same fraction over decided genes, mirrors removed.
  mindir_delta        mindir_genes - mindir_calls

  frac_alternating    of adjacent decided genes along the contig, the fraction
                      reading opposite ways. 0.5 is the coin-flip null.

--write-genes writes the de-mirrored calls back out with gene_list.csv's own
columns, so mindir_tree.R can be pointed at it (set GENE_LIST_FILE) and the
figure remade. Undecided positions keep every call, flagged in `StrandSource`,
so nothing is silently dropped.

Per-contig numbers are descriptive. Do not read a clade signal off them without
the phylogenetic correction the manuscript uses elsewhere.
"""

import os
import sys
import argparse
import glob
import multiprocessing as mp
from functools import partial

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_repeat_alignment import (        # noqa: E402
    merge_calls_to_positions, v_motif_score, build_v_kmer_pool,
    homology_scores,
)

GENE_LIST_COLS = ['Source', 'GeneType', 'Contig', 'Pos', 'Strand', 'Sequence',
                  'Productive', 'Locus', 'Heptamer', 'Nonamer',
                  'Number of bp Downstream (RSS)', 'Passes Filtering']


def majority_frac(plus, minus):
    """Fraction of genes on the majority strand -- MinDir, as mindir_tree.R has it.

    0.5 when the two strands are even, 1.0 when every gene reads the same way.
    It cannot fall below 0.5, which is why the figure's colour scale starts there.
    """
    tot = plus + minus
    return (max(plus, minus) / tot) if tot else np.nan


def scan_contig(sub, merge_overlap, pool):
    """One contig's V calls: merge, resolve strands, measure both MinDirs."""
    df = sub.sort_values('Pos').reset_index(drop=True).copy()
    df['rel_start'] = df['Pos'].astype(int)
    df['rel_end'] = df['rel_start'] + df['Sequence'].str.len()
    df['strand'] = df['Strand']
    df['sequence'] = df['Sequence']
    df['productive'] = df.get('Productive', False)
    df['arm'] = 'L'
    df['gene_id'] = [f'V{i}' for i in range(1, len(df) + 1)]
    df['column_start'] = np.nan
    df['column_end'] = np.nan
    hs = df['sequence'].map(lambda q: homology_scores(q, pool))
    df['hom_fwd'] = [h[0] for h in hs]
    df['hom_rev'] = [h[1] for h in hs]

    # d_strand=None: the D cluster only sets which way '+' points on a figure,
    # it never picks a strand, and letting it fall back here would invent data.
    pos = merge_calls_to_positions(df, merge_overlap, None)
    pos = pos.sort_values('rel_start').reset_index(drop=True)

    multi = pos[pos['n_calls'] >= 2]
    sets = multi['strands'].str.split(',').map(set)
    n_multi = len(multi)
    n_opp = int(sum(s == {'+', '-'} for s in sets))
    n_same = n_multi - n_opp

    scores = df['sequence'].map(v_motif_score)
    n_no_motif = int((scores == 0).sum())

    # 'called_nomotif' is a lone call that does not translate as a V gene --
    # a mirror whose partner went uncalled -- and 'ambiguous' is a pair where
    # neither call does. Neither is a gene, so neither counts.
    decided = pos[pos['strand_source'].isin(
        ['homology', 'flipped', 'motif', 'called'])]
    n_plus_g = int((decided['strand_locus'] == '+').sum())
    n_minus_g = int((decided['strand_locus'] == '-').sum())
    n_plus_c = int((df['strand'] == '+').sum())
    n_minus_c = int((df['strand'] == '-').sum())

    s = decided['strand_locus'].tolist()
    n_adj = len(s) - 1
    n_alt = sum(1 for i in range(n_adj) if s[i] != s[i + 1])

    md_calls = majority_frac(n_plus_c, n_minus_c)
    md_genes = majority_frac(n_plus_g, n_minus_g)
    row = dict(
        n_calls=len(df), n_positions=len(pos), n_positions_multi=n_multi,
        n_multi_opposite=n_opp, n_multi_same=n_same,
        frac_multi_opposite=(n_opp / n_multi) if n_multi else np.nan,
        n_no_motif=n_no_motif, frac_no_motif=n_no_motif / len(df),
        n_decided=len(decided), n_undecided=len(pos) - len(decided),
        n_src_homology=int((pos['strand_source'] == 'homology').sum()),
        n_src_flipped=int((pos['strand_source'] == 'flipped').sum()),
        n_src_motif=int((pos['strand_source'] == 'motif').sum()),
        n_src_called=int((pos['strand_source'] == 'called').sum()),
        n_src_called_nomotif=int((pos['strand_source'] == 'called_nomotif').sum()),
        n_src_ambiguous=int((pos['strand_source'] == 'ambiguous').sum()),
        n_plus=n_plus_g, n_minus=n_minus_g,
        mindir_calls=md_calls, mindir_genes=md_genes,
        mindir_delta=md_genes - md_calls,
        n_adjacent=n_adj, n_alternating=n_alt,
        frac_alternating=(n_alt / n_adj) if n_adj else np.nan,
    )
    return row, pos, df


def scan_source(args_tuple, merge_overlap, want_genes, keep_undecided):
    """Every contig x locus of one haplotype."""
    source, sub = args_tuple
    order, species, haplotype = source.split('/')
    rows, genes = [], []
    # one homology pool per haplotype x locus: a short contig may hold too few
    # certain V genes to seed one, and the locus can be split across contigs
    pools = {loc: build_v_kmer_pool(gg['Sequence'])
             for loc, gg in sub.groupby('Locus')}
    for (contig, locus), g in sub.groupby(['Contig', 'Locus'], sort=True):
        try:
            row, pos, df = scan_contig(g, merge_overlap, pools.get(locus, set()))
        except BaseException as exc:
            rows.append(dict(source=source, order=order, species=species,
                             haplotype=haplotype, contig=contig, locus=locus,
                             error=f'{type(exc).__name__}: {exc}'))
            continue
        row.update(source=source, order=order, species=species,
                   haplotype=haplotype, contig=contig, locus=locus, error=None)
        rows.append(row)
        if want_genes:
            genes.append(demirror(df, pos, keep_undecided))
    return rows, (pd.concat(genes, ignore_index=True) if genes else None)


def demirror(df, pos, keep_undecided=False):
    """The surviving call of each position, in gene_list.csv's own columns.

    By default only positions that are a gene with a known strand are written,
    one row each, so the file can go straight into the MinDir figure. With
    `keep_undecided` the rest come too, every call they had, tagged in
    `StrandSource` -- useful for auditing, wrong for counting.
    """
    keep_idx, source_of, flipped_to = [], {}, {}
    by_id = {r.gene_id: i for i, r in enumerate(df.itertuples())}
    for p in pos.itertuples():
        ids = str(p.calls).split(',')
        if p.strand_source in ('homology', 'flipped', 'motif', 'called'):
            # the call on the decided strand; if several, the first of them.
            # A 'flipped' position has no call on that strand -- the gene was
            # only ever called as its own mirror -- so its one call is kept
            # and its Strand corrected below.
            chosen = [g for g in ids
                      if df.iloc[by_id[g]]['strand'] == p.strand_locus]
            ids = chosen[:1] or ids[:1]
            if p.strand_source == 'flipped':
                flipped_to[by_id[ids[0]]] = p.strand_locus
        elif not keep_undecided:
            continue        # not a gene: leave it out of the MinDir input
        for g in ids:
            keep_idx.append(by_id[g])
            source_of[by_id[g]] = p.strand_source
    idx = sorted(set(keep_idx))
    out = df.iloc[idx].copy()
    out['StrandSource'] = [source_of[i] for i in idx]
    if flipped_to:
        out['Strand'] = [flipped_to.get(i, st)
                         for i, st in zip(idx, out['Strand'])]
    cols = [c for c in GENE_LIST_COLS if c in out.columns] + ['StrandSource']
    return out[cols]



# --------------------------------------------- per-haplotype clean files ----

def clean_one(job):
    """De-mirror one haplotype's combined_genes_{locus}_clean.txt.

    Writes `combined_genes_{locus}_demirrored.txt` beside it: the same columns
    in the same order, one row per gene instead of one per call, plus a
    trailing `StrandSource` saying how each gene's strand was decided. The
    original file is never touched.
    """
    path, locus, merge_overlap, keep_undecided, dry = job
    out_path = path.replace(f'_{locus}_clean.txt', f'_{locus}_demirrored.txt')
    rec = dict(path=path, out=out_path, ok=False, error=None)
    try:
        df0 = pd.read_csv(path, sep='\t')
    except BaseException as exc:
        rec['error'] = f'{type(exc).__name__}: {exc}'
        return rec
    v = df0[(df0.get('GeneType') == 'V') & df0['Sequence'].notna()].copy()
    if v.empty:
        rec['error'] = 'no V calls'
        return rec

    pool = build_v_kmer_pool(v['Sequence'])
    parts, n_pos, n_dec = [], 0, 0
    for contig, sub in v.groupby('Contig', sort=True):
        d = sub.sort_values('Pos').reset_index(drop=True).copy()
        d['rel_start'] = d['Pos'].astype(int)
        d['rel_end'] = d['rel_start'] + d['Sequence'].str.len()
        d['strand'] = d['Strand']
        d['sequence'] = d['Sequence']
        d['productive'] = d.get('Productive', False)
        d['arm'] = 'L'
        d['gene_id'] = [f'V{i}' for i in range(1, len(d) + 1)]
        d['column_start'] = np.nan
        d['column_end'] = np.nan
        hs = [homology_scores(q, pool) for q in d['sequence']]
        d['hom_fwd'] = [h[0] for h in hs]
        d['hom_rev'] = [h[1] for h in hs]
        pos = merge_calls_to_positions(d, merge_overlap, None)
        n_pos += len(pos)
        n_dec += int(pos['strand_source'].isin(
            ['homology', 'flipped', 'motif', 'called']).sum())
        parts.append(demirror(d, pos, keep_undecided))

    out = pd.concat(parts, ignore_index=True).sort_values(['Contig', 'Pos'])
    rec.update(ok=True, n_calls=len(v), n_positions=n_pos, n_genes=n_dec,
               n_written=len(out), n_contigs=v['Contig'].nunique())
    if not dry:
        out.to_csv(out_path, sep='\t', index=False)
    return rec


def write_clean_files(args):
    """Walk every haplotype under INPUT_DIR and de-mirror its clean gene file."""
    pattern = os.path.join(args.input_dir, '*', '*', '*',
                           f'combined_genes_{args.locus}_clean.txt')
    paths = sorted(glob.glob(pattern))
    print(f"{len(paths)} haplotypes have combined_genes_{args.locus}_clean.txt")
    if not paths:
        return
    jobs = [(p, args.locus, args.merge_overlap, args.keep_undecided,
             args.dry_run) for p in paths]
    with mp.Pool(args.cores) as pool:
        recs = pool.map(clean_one, jobs)

    df = pd.DataFrame(recs)
    good, bad = df[df['ok']], df[~df['ok']]
    print(f"written {len(good)}, skipped {len(bad)}"
          + ("   (DRY RUN -- nothing written)" if args.dry_run else ""))
    for r in bad.head(8).itertuples():
        print(f"  skipped {os.path.relpath(r.path, args.input_dir)}: {r.error}")
    if not len(good):
        return
    c, p_, g_ = (int(good['n_calls'].sum()), int(good['n_positions'].sum()),
                 int(good['n_genes'].sum()))
    print(f"\n  {c:,} V calls -> {p_:,} positions -> {g_:,} genes "
          f"({100 * g_ / c:.1f}% of calls kept)")
    print(f"  per haplotype: median {int(good['n_genes'].median())} genes "
          f"from {int(good['n_calls'].median())} calls")
    print(f"\n  files named combined_genes_{args.locus}_demirrored.txt, "
          f"beside each original (never overwritten)")
    idx = os.path.join(args.input_dir,
                       f'combined_genes_{args.locus}_demirrored_index.tsv')
    good.drop(columns=['ok', 'error']).to_csv(idx, sep='\t', index=False)
    print(f"  index of what was written -> {idx}")


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-i', '--input_dir', required=True,
                   help='root of the per-haplotype tree (INPUT_DIR)')
    p.add_argument('-g', '--gene-list', default=None,
                   help='gene table; default INPUT_DIR/gene_list.csv, the same '
                        'file plots/manuscript/mindir_tree.R reads')
    p.add_argument('-s', '--summary', default=None,
                   help='species table that defines the manuscript set; '
                        'default INPUT_DIR/IGH_VGP_table_v2.tsv')
    p.add_argument('--locus', default='IGH',
                   help="IGH, IGL, or 'all' for every locus in the table")
    p.add_argument('--all-sources', action='store_true',
                   help='every haplotype in the gene table, not just the '
                        'manuscript species')
    p.add_argument('--merge-overlap', type=int, default=50,
                   help='bp of overlap above which two calls are one position '
                        '(default 50, as in extract_repeat_alignment.py)')
    p.add_argument('--write-genes', action='store_true',
                   help='also write the de-mirrored gene table, with '
                        "gene_list.csv's columns, for remaking the MinDir figure")
    p.add_argument('--keep-undecided', action='store_true',
                   help='with --write-genes, also write the positions that are '
                        'not countable, tagged in StrandSource')
    p.add_argument('-o', '--out', default=None,
                   help='per-contig TSV; default '
                        'INPUT_DIR/strand_mirroring_{locus}.tsv')
    p.add_argument('--clean-files', action='store_true',
                   help='different job: walk every haplotype under INPUT_DIR '
                        'and write a de-mirrored combined_genes_{locus}_'
                        'demirrored.txt beside each combined_genes_{locus}_'
                        'clean.txt, same columns, one row per gene')
    p.add_argument('--dry-run', action='store_true',
                   help='with --clean-files, report without writing anything')
    p.add_argument('-c', '--cores', type=int, default=8)
    args = p.parse_args()

    if args.clean_files:
        return write_clean_files(args)

    gl = args.gene_list or os.path.join(args.input_dir, 'gene_list.csv')
    gene = pd.read_csv(gl, low_memory=False)
    gene = gene[gene['GeneType'] == 'V']
    if args.locus.lower() != 'all':
        gene = gene[gene['Locus'] == args.locus]
    gene = gene[gene['Sequence'].notna()]

    if not args.all_sources:
        tab = pd.read_csv(args.summary or os.path.join(
            args.input_dir, 'IGH_VGP_table_v2.tsv'), sep='\t')
        keep = {f'{r.Order}/{r.Species}/{r.Haplotype}' for r in tab.itertuples()}
        before = gene['Source'].nunique()
        gene = gene[gene['Source'].isin(keep)]
        print(f"manuscript set: {gene['Source'].nunique()} of {before} "
              f"haplotypes in {os.path.basename(gl)}")

    print(f"{len(gene):,} {args.locus} V calls across "
          f"{gene['Source'].nunique()} haplotypes, "
          f"{gene.groupby(['Source', 'Contig', 'Locus']).ngroups} contig x locus groups")

    groups = list(gene.groupby('Source', sort=True))
    fn = partial(scan_source, merge_overlap=args.merge_overlap,
                 want_genes=args.write_genes,
                 keep_undecided=args.keep_undecided)
    with mp.Pool(args.cores) as pool:
        results = pool.map(fn, groups)

    rows = [r for rs, _ in results for r in rs]
    df = pd.DataFrame(rows)
    lead = ['source', 'order', 'species', 'haplotype', 'contig', 'locus']
    df = df[lead + [c for c in df.columns if c not in lead]]
    out = args.out or os.path.join(
        args.input_dir, f'strand_mirroring_{args.locus}.tsv')
    df.to_csv(out, sep='\t', index=False)

    if args.write_genes:
        gparts = [g for _, g in results if g is not None]
        gout = os.path.splitext(out)[0] + '_genes.csv'
        pd.concat(gparts, ignore_index=True).to_csv(gout, index=False)
        print(f"\nde-mirrored gene table -> {gout}")
        print("  point mindir_tree.R's GENE_LIST_FILE at it to remake the figure")

    sp = rollup(df)
    spout = os.path.splitext(out)[0] + '_species.tsv'
    sp.to_csv(spout, sep='\t', index=False)
    report(df, sp, out, spout)


def rollup(df):
    """Per haplotype, the way mindir_tree.R aggregates: weighted by gene count.

    A locus split over several contigs gives several rows, and a contig with
    one gene scores 1.0 by construction, so the weighting matters. This uses
    the same "weighted" rule the figure is set to.
    """
    good = df[df['error'].isna()].copy()
    good['w_genes'] = good['n_decided'].clip(lower=1)
    good['md_genes'] = good['mindir_genes'].fillna(0.5)

    def one(d):
        return pd.Series(dict(
            n_contigs=len(d),
            n_calls=int(d['n_calls'].sum()),
            n_genes=int(d['n_decided'].sum()),
            mindir_calls=np.average(d['mindir_calls'], weights=d['n_calls']),
            mindir_genes=np.average(d['md_genes'], weights=d['w_genes'])))

    sp = (good.groupby(['order', 'species', 'haplotype', 'locus'])
              .apply(one).reset_index())
    sp['mindir_delta'] = sp['mindir_genes'] - sp['mindir_calls']
    return sp.sort_values(['order', 'species'])


def report(df, sp, out, spout):
    good = df[df['error'].isna()]
    bad = df[df['error'].notna()]
    print(f"\nscanned {len(good)} contig x locus groups, skipped {len(bad)}")
    for r in bad.head(5).itertuples():
        print(f"  skipped {r.source} {r.contig}: {r.error}")
    if not len(good):
        return

    def pct(x):
        return f"{100 * x:.1f}%"

    tm = int(good['n_positions_multi'].sum())
    to = int(good['n_multi_opposite'].sum())
    ts = int(good['n_multi_same'].sum())
    print(f"\n1. MIRRORING")
    print(f"   {int(good['n_calls'].sum()):,} V calls -> "
          f"{int(good['n_positions'].sum()):,} positions")
    print(f"   positions built from 2+ calls: {tm:,}")
    print(f"     carrying both strands      : {to:,} ({pct(to / tm)})")
    print(f"     one strand only            : {ts:,} ({pct(ts / tm)})")

    f = good['frac_no_motif']
    print(f"\n2. CALLS THAT TRANSLATE WITH NO V FRAMEWORK, IN ANY FRAME")
    print(f"   overall {pct(good['n_no_motif'].sum() / good['n_calls'].sum())}")
    print(f"   per contig: median {pct(f.median())}, "
          f"IQR {pct(f.quantile(.25))}-{pct(f.quantile(.75))}")

    print(f"\n3. WHAT EACH POSITION TURNED OUT TO BE")
    for c, lab in (('n_src_homology', 'gene, mirror removed by homology      '),
                   ('n_src_called',   'gene, lone call, homologous as stored  '),
                   ('n_src_flipped',  'gene, lone call WAS the mirror: flipped'),
                   ('n_src_motif',    'gene, resolved by motifs (no pool)     '),
                   ('n_src_called_nomotif', 'undecided: lone call, matches nothing  '),
                   ('n_src_ambiguous',      'undecided: pair, matches nothing       ')):
        n = int(good[c].sum())
        print(f"   {lab}  {n:6,} ({pct(n / good['n_positions'].sum())})")
    print(f"   -> {int(good['n_decided'].sum()):,} genes counted of "
          f"{int(good['n_calls'].sum()):,} calls")

    big = good[good['n_decided'] >= 10]
    print(f"\n4. MAJORITY STRAND FRACTION (MinDir), contigs with >=10 genes "
          f"(n={len(big)})")
    for col, lab in (('mindir_calls', 'on raw calls   '),
                     ('mindir_genes', 'on genes       ')):
        v = big[col].dropna()
        print(f"   {lab} median {v.median():.3f}  "
              f"IQR {v.quantile(.25):.3f}-{v.quantile(.75):.3f}  "
              f"range {v.min():.3f}-{v.max():.3f}")
    d = big['mindir_delta'].dropna()
    print(f"   change         median {d.median():+.3f}  "
          f"mean {d.mean():+.3f}  "
          f"rose {int((d > 0.01).sum())}, fell {int((d < -0.01).sum())}, "
          f"flat {int((d.abs() <= 0.01).sum())}")

    a = big['frac_alternating'].dropna()
    print(f"\n5. ALTERNATION along the contig (same contigs)")
    print(f"   median {a.median():.3f}, IQR {a.quantile(.25):.3f}-"
          f"{a.quantile(.75):.3f}; 0.5 is the coin-flip null")
    print(f"   above 0.5: {int((a > 0.5).sum())} of {len(a)} contigs")
    print(f"\n6. PER SPECIES, aggregated as the MinDir figure aggregates")
    for col, lab in (('mindir_calls', 'on raw calls (what the figure shows now)'),
                     ('mindir_genes', 'on genes    (mirrors removed)          ')):
        v = sp[col]
        print(f"   {lab}  median {v.median():.3f}  "
              f"range {v.min():.3f}-{v.max():.3f}")
    solid = sp[sp['n_genes'] >= 30]
    print(f"   restricted to the {len(solid)} species left with >=30 genes:")
    print(f"     calls  median {solid['mindir_calls'].median():.3f}  "
          f"range {solid['mindir_calls'].min():.3f}-{solid['mindir_calls'].max():.3f}")
    print(f"     genes  median {solid['mindir_genes'].median():.3f}  "
          f"range {solid['mindir_genes'].min():.3f}-{solid['mindir_genes'].max():.3f}")
    few = int((sp['n_genes'] < 10).sum())
    print(f"   CAUTION: de-mirroring costs genes (median "
          f"{int(sp['n_genes'].median())} kept of {int(sp['n_calls'].median())} "
          f"calls); {few} species drop below 10 genes, where this fraction is "
          f"noise -- weight or filter before reading anything off them.")
    print(f"\nper-contig rows -> {out}")
    print(f"per-species rows -> {spout}")


if __name__ == '__main__':
    main()
