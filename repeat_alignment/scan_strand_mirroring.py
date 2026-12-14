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
figure remade. --undecided says what happens to the positions no motif could
decide: 'drop' (the default, one row per decided gene), 'one' (keep them too,
still one row per position) or 'all' (every call they had, flagged in
`StrandSource`, for auditing). The policy can differ per locus --
`--undecided drop,IGL=one` -- because IGH's undecided positions are mirroring
wreckage while IGL's are mostly genes the IGHV motif panel cannot score.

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
    homology_scores, translate, V_MOTIFS,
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


def scan_source(args_tuple, merge_overlap, want_genes, undecided):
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
            genes.append(demirror(df, pos, undecided_for(locus, undecided)))
    return rows, (pd.concat(genes, ignore_index=True) if genes else None)


UNDECIDED_MODES = ('drop', 'one', 'all')


def parse_undecided(spec):
    """Parse --undecided into (default mode, {locus: mode}).

    The policy is per locus because the two loci are not the same problem. IGH
    is 62.7% mirrored, and its undecided positions are mostly the wreckage of
    that -- lone calls whose partner went uncalled -- so dropping them is right.
    IGL is 1.8% mirrored, and its ~4,000 undecided positions are overwhelmingly
    single calls that simply did not score against an IGHV framework panel.
    Dropping those would cut a quarter of IGL for a reason unrelated to
    mirroring.

      'drop'          every locus drops undecided positions (the default)
      'one'           every locus keeps them, one call per position
      'drop,IGL=one'  IGL keeps them, everything else drops them
    """
    default, per_locus = 'drop', {}
    for part in str(spec).split(','):
        part = part.strip()
        if not part:
            continue
        locus, _, mode = part.rpartition('=')
        mode = mode.strip().lower()
        if mode not in UNDECIDED_MODES:
            raise argparse.ArgumentTypeError(
                f"--undecided: {mode!r} is not one of {'/'.join(UNDECIDED_MODES)}")
        if locus:
            per_locus[locus.strip()] = mode
        else:
            default = mode
    return default, per_locus


def undecided_for(locus, undecided):
    """The mode for one locus, from parse_undecided()'s pair."""
    default, per_locus = undecided
    return per_locus.get(locus, default)


def choose_calls(df, pos, undecided='drop'):
    """Which calls of each position survive, as row numbers into `df`.

    `undecided` says what to do with a position whose strand could not be
    decided: 'drop' leaves it out, 'one' keeps a single call for it, 'all'
    keeps every call it had. See parse_undecided().

    Returns (row numbers in order, {row: strand_source}, {row: corrected
    strand}). Split out of `demirror()` so that anything else wanting to label
    a call kept or dropped -- `--examples`, for the figure -- reads the same
    decision instead of re-deriving it and drifting away from it.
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
        elif undecided == 'drop':
            continue        # not a gene: leave it out of the MinDir input
        elif undecided == 'one':
            # Still one row per position, so a mirrored pair that nothing could
            # decide collapses like any other -- the strand stays as called.
            ids = ids[:1]
        for g in ids:
            keep_idx.append(by_id[g])
            source_of[by_id[g]] = p.strand_source
    return sorted(set(keep_idx)), source_of, flipped_to


def demirror(df, pos, undecided='drop'):
    """The surviving call of each position, in gene_list.csv's own columns.

    By default ('drop') only positions that are a gene with a known strand are
    written, one row each, so the file can go straight into the MinDir figure.
    'all' adds the undecided positions with every call they had, tagged in
    `StrandSource` -- useful for auditing, wrong for counting. 'one' adds them
    with a single call each, which is what a count wants when the undecided
    positions are real genes the motif panel could not score.
    """
    idx, source_of, flipped_to = choose_calls(df, pos, undecided)
    out = df.iloc[idx].copy()
    out['StrandSource'] = [source_of[i] for i in idx]
    if flipped_to:
        out['Strand'] = [flipped_to.get(i, st)
                         for i, st in zip(idx, out['Strand'])]
    cols = [c for c in GENE_LIST_COLS if c in out.columns] + ['StrandSource']
    return out[cols]



# ------------------------------------------- tables for the figure ----

def best_frame(seq):
    """The reading frame to print: most framework motifs, then fewest stops.

    Printing a DROPPED call in its own best frame is deliberate. That frame is
    the most generous reading the call has, so a panel showing it still carries
    no framework cannot be accused of having picked the frame that made the
    point. Returns (frame, protein, motifs found).
    """
    if not isinstance(seq, str) or len(seq) < 60:
        return 0, '', 0
    best = None
    for f in (0, 1, 2):
        aa = translate(seq[f:])
        score = sum(bool(m.search(aa)) for m in V_MOTIFS)
        key = (score, -aa.count('*'))
        if best is None or key > best[0]:
            best = (key, f, aa, score)
    _, f, aa, score = best
    return f, aa, score


def residue_rows(gene_id, seq):
    """One row per residue of a call's translation, framework motifs marked."""
    f, aa, score = best_frame(seq)
    motif_of = [''] * len(aa)
    for i, m in enumerate(V_MOTIFS):
        for hit in m.finditer(aa):
            for j in range(hit.start(), hit.end()):
                motif_of[j] = f'FR{i + 1}'
    return pd.DataFrame(dict(
        gene_id=gene_id, frame=f, motif_score=score,
        aa_index=list(range(1, len(aa) + 1)), residue=list(aa),
        motif=motif_of, is_stop=[c == '*' for c in aa]))


def pick_examples(calls, n):
    """The clearest mirrored pairs to print, best first.

    A pair qualifies when it is two calls on opposite strands at one position.
    It is ranked on the gap in framework motifs between them, then on whether
    only the surviving call carries an RSS heptamer, then on how far they
    overlap. The RSS is the tie-breaker worth having: the motifs and the k-mer
    homology both read the call's own sequence, so they are two views of one
    test, while the heptamer downstream of the gene is independent of both.
    """
    rank = []
    for pid, g in calls.groupby('position_id'):
        if len(g) != 2 or g['strand'].nunique() != 2:
            continue
        keep = g[g['kept']]
        drop = g[~g['kept']]
        if len(keep) != 1 or len(drop) != 1:
            continue
        k, d = keep.iloc[0], drop.iloc[0]
        ov = (min(k['rel_end'], d['rel_end'])
              - max(k['rel_start'], d['rel_start']))
        rss_only_kept = int(isinstance(k['Heptamer'], str)
                            and not isinstance(d['Heptamer'], str))
        rank.append((k['motif_score'] - d['motif_score'], rss_only_kept, ov,
                     pid))
    rank.sort(reverse=True)
    return [pid for _, _, _, pid in rank[:n]]


def write_examples(args):
    """Tidy tables for the before/after figure, from one haplotype's contig.

    The figure is `repeat_alignment/plot_demirroring_example.R`. Two tables:

      {hap}_{locus}_demirror_calls.tsv      every V call on the contig, with
          the position it merged into, the diagnostics the strand decision was
          made on, and whether it survived
      {hap}_{locus}_demirror_residues.tsv   the translation of each call at the
          example positions, residue by residue, framework motifs marked

    Both go into the haplotype's repeat_alignment/ folder, the same place
    extract_repeat_alignment.py writes, so no data lands in the repo.
    """
    gl = args.gene_list or os.path.join(args.input_dir, 'gene_list.csv')
    gene = pd.read_csv(gl, low_memory=False)
    gene = gene[(gene['GeneType'] == 'V') & gene['Sequence'].notna()
                & (gene['Source'] == args.examples)]
    if args.locus.lower() != 'all':
        gene = gene[gene['Locus'] == args.locus]
    if gene.empty:
        sys.exit(f"no V calls for {args.examples} {args.locus} in "
                 f"{os.path.basename(gl)}")
    contig = args.example_contig or gene['Contig'].value_counts().idxmax()
    gene = gene[gene['Contig'] == contig]
    if gene.empty:
        sys.exit(f"contig {contig} has no V calls for {args.examples}")
    locus = gene['Locus'].iloc[0]

    # the pool is seeded per haplotype x locus in the scan, so seed it the same
    # way here even though only one contig is written out
    pool = build_v_kmer_pool(gene['Sequence'])
    _, pos, df = scan_contig(gene, args.merge_overlap, pool)

    pos_of = {g: p for p in pos.itertuples()
              for g in str(p.calls).split(',')}
    idx, source_of, flipped_to = choose_calls(df, pos, keep_undecided=False)
    kept = set(idx)

    fr = [best_frame(s) for s in df['sequence']]
    calls = pd.DataFrame(dict(
        species=args.examples.split('/')[1], haplotype=args.examples.split('/')[2],
        locus=locus, contig=contig,
        gene_id=df['gene_id'].to_numpy(),
        rel_start=df['rel_start'].to_numpy(), rel_end=df['rel_end'].to_numpy(),
        length=(df['rel_end'] - df['rel_start']).to_numpy(),
        strand=df['strand'].to_numpy(),
        frame=[f for f, _, _ in fr],
        motif_score=[s for _, _, s in fr],
        n_stops=[a.count('*') for _, a, _ in fr],
        hom_fwd=df['hom_fwd'].round(4).to_numpy(),
        hom_rev=df['hom_rev'].round(4).to_numpy(),
        Heptamer=df['Heptamer'].to_numpy() if 'Heptamer' in df else None,
        Nonamer=df['Nonamer'].to_numpy() if 'Nonamer' in df else None,
        Productive=df['Productive'].to_numpy() if 'Productive' in df else None,
        position_id=[pos_of[g].position_id for g in df['gene_id']],
        n_calls_at_position=[pos_of[g].n_calls for g in df['gene_id']],
        strand_locus=[pos_of[g].strand_locus for g in df['gene_id']],
        strand_source=[pos_of[g].strand_source for g in df['gene_id']],
        kept=[i in kept for i in range(len(df))],
        strand_corrected=[flipped_to.get(i, '') for i in range(len(df))],
    ))

    pids = ([p.strip() for p in args.example_positions.split(',')]
            if args.example_positions
            else pick_examples(calls, args.example_n))
    unknown = [p for p in pids if p not in set(calls['position_id'])]
    if unknown:
        sys.exit(f"no such position on {contig}: {', '.join(unknown)}")
    calls['is_example'] = calls['position_id'].isin(pids)
    calls['example_rank'] = [pids.index(p) + 1 if p in pids else 0
                             for p in calls['position_id']]

    ex = calls[calls['is_example']]
    res = pd.concat(
        [residue_rows(g, s) for g, s in zip(df['gene_id'], df['sequence'])
         if g in set(ex['gene_id'])], ignore_index=True)
    res = res.merge(calls[['gene_id', 'position_id', 'example_rank', 'strand',
                           'kept']], on='gene_id', how='left')

    outdir = os.path.join(args.input_dir, *args.examples.split('/'),
                          'repeat_alignment')
    os.makedirs(outdir, exist_ok=True)
    hap = args.examples.split('/')[2]
    p_calls = os.path.join(outdir, f'{hap}_{locus}_demirror_calls.tsv')
    p_res = os.path.join(outdir, f'{hap}_{locus}_demirror_residues.tsv')
    calls.to_csv(p_calls, sep='\t', index=False)
    res.to_csv(p_res, sep='\t', index=False)

    n_pair = int((calls['n_calls_at_position'] >= 2).sum())
    print(f"{args.examples} {locus} {contig}")
    print(f"  {len(calls)} V calls -> {len(pos)} positions, "
          f"{int(calls['kept'].sum())} kept; {n_pair} calls sit in a "
          f"multi-call position")
    print(f"  V span {calls['rel_start'].min():,}-{calls['rel_end'].max():,} "
          f"({(calls['rel_end'].max() - calls['rel_start'].min()) / 1000:.1f} kb)")
    print(f"  examples: {', '.join(pids)}")
    for p in pids:
        g = calls[calls['position_id'] == p]
        for r in g.itertuples():
            print(f"    {p} {r.gene_id} {r.strand} {r.rel_start:,}-"
                  f"{r.rel_end:,}  motifs {r.motif_score}  stops {r.n_stops}  "
                  f"hom {r.hom_fwd:.2f}/{r.hom_rev:.2f}  "
                  f"RSS {'yes' if isinstance(r.Heptamer, str) else 'no '}  "
                  f"{'KEPT' if r.kept else 'dropped'}")
    print(f"\n  {p_calls}\n  {p_res}")


# --------------------------------------------- per-haplotype clean files ----

def clean_one(job):
    """De-mirror one haplotype's combined_genes_{locus}_clean.txt.

    Writes `combined_genes_{locus}_demirrored.txt` beside it: the same columns
    in the same order, one row per gene instead of one per call, plus a
    trailing `StrandSource` saying how each gene's strand was decided. The
    original file is never touched.
    """
    path, locus, merge_overlap, undecided, dry = job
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
        parts.append(demirror(d, pos, undecided))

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
    jobs = [(p, args.locus, args.merge_overlap,
             undecided_for(args.locus, args.undecided), args.dry_run)
            for p in paths]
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
    p.add_argument('--undecided', default=('drop', {}), type=parse_undecided,
                   metavar='SPEC',
                   help="with --write-genes, what to do with positions whose "
                        "strand could not be decided: 'drop' (default), 'one' "
                        "(keep, one call each) or 'all' (keep every call). "
                        "Per-locus overrides are comma-separated, e.g. "
                        "'drop,IGL=one'")
    p.add_argument('--keep-undecided', action='store_true',
                   help='deprecated alias for --undecided all')
    p.add_argument('-o', '--out', default=None,
                   help='per-contig TSV; default '
                        'INPUT_DIR/strand_mirroring_{locus}.tsv')
    e = p.add_argument_group(
        'tables for the before/after figure (plot_demirroring_example.R)')
    e.add_argument('--examples', default=None,
                   metavar='Order/Species/Haplotype',
                   help='different job: dump one haplotype\'s calls and the '
                        'translations of a couple of mirrored pairs, for the '
                        'figure that shows what de-mirroring changed')
    e.add_argument('--example-contig', default=None,
                   help='which contig; default the one with the most V calls')
    e.add_argument('--example-positions', default=None,
                   help='comma-separated position ids (L2,L6) to print in '
                        'full; default the clearest pairs, see pick_examples()')
    e.add_argument('--example-n', type=int, default=2,
                   help='how many pairs to pick when --example-positions is '
                        'not given (default 2)')
    p.add_argument('--clean-files', action='store_true',
                   help='different job: walk every haplotype under INPUT_DIR '
                        'and write a de-mirrored combined_genes_{locus}_'
                        'demirrored.txt beside each combined_genes_{locus}_'
                        'clean.txt, same columns, one row per gene')
    p.add_argument('--dry-run', action='store_true',
                   help='with --clean-files, report without writing anything')
    p.add_argument('-c', '--cores', type=int, default=8)
    args = p.parse_args()
    if args.keep_undecided:
        if args.undecided != ('drop', {}):
            p.error('--keep-undecided and --undecided set the same thing')
        args.undecided = ('all', {})

    if args.clean_files:
        return write_clean_files(args)
    if args.examples:
        return write_examples(args)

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
                 undecided=args.undecided)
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
