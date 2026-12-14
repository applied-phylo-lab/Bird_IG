#!/usr/bin/env python3
"""Audit the displayed orientation of every sample in a PatchWorkPlot config.

PatchWorkPlot does not reverse-complement anything: `Strand` is a display flag,
applied when the alignments are redirected for drawing. Where the column is
blank it picks a value itself, by majority strand over the 15 longest blocks
against the FIRST config row (`py/data_utils.py` `_RedefineStrands`).

On IGH that is close to a coin flip. The V array is a large inverted
duplication, so between any two loci the long blocks come in both orientations
in near-equal mass, and the majority can fall either way. The majority V strand
is no better -- it is ~50:50 for the same reason, even after de-mirroring.

What does settle it is the ~8-10 kb of single-copy sequence the locus
extraction leaves outside the first and last V gene. Align the reference
locus's left and right flank against each other locus: if the reference's left
flank lands at the far END of that locus, the locus is reversed. A sample is
only called when both flanks anchor within the outer --edge fraction of the
target and agree; otherwise it is reported as no-anchor and nothing is claimed.

Read-only: it reports, it does not rewrite the config.

Usage:
    python dotplots/check_panel_orientation.py -i config_IGH_demirrored.csv \
        -a patchworkplot_IGH_demirrored/pairwise_alignments
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
from collections import Counter

LASTZ_PARAMS = ['--step=20', '--notransition']
LASTZ_FORMAT = '--format=general:strand2,start2+,end2+,length1,id%'


def read_seq(fasta):
    return ''.join(l.strip() for l in open(fasta) if not l.startswith('>'))


def displayed_strands(config_rows, align_dir, min_len):
    """What PatchWorkPlot actually draws: the config value where one is given,
    otherwise its own heuristic replayed from the alignment files."""
    ids = [r['SampleID'] for r in config_rows]
    out = ['+']                       # sample 0 is pinned to '+'
    for i, row in enumerate(config_rows[1:], 1):
        if row.get('Strand', '').strip():
            out.append(row['Strand'].strip())
            continue
        path = os.path.join(align_dir, f'pair_{ids[0]}_{ids[i]}.tsv')
        if not os.path.exists(path):
            out.append('+')
            continue
        blocks = []
        with open(path) as fh:
            for a in csv.DictReader(fh, delimiter='\t'):
                if int(a['length1']) >= min_len and int(a['length2']) >= min_len:
                    blocks.append((int(a['length1']), a['strand2']))
        if not blocks:
            out.append('+')
            continue
        blocks.sort(reverse=True)
        counts = Counter(s for _, s in blocks[:15])
        out.append(sorted(counts, key=lambda k: counts[k], reverse=True)[0])
    return out


def best_hit(query_fa, target_fa, min_block):
    """The longest lastz block of query in target, or None."""
    res = subprocess.run(['lastz', query_fa, target_fa, *LASTZ_PARAMS,
                          LASTZ_FORMAT], capture_output=True, text=True)
    best = None
    for line in res.stdout.splitlines()[1:]:
        f = line.split('\t')
        length = int(f[3])
        if length >= min_block and (best is None or length > best[0]):
            best = (length, f[0], int(f[1]), int(f[2]))
    return best


def flank_strand(ref_dir, ref_id, sid, target_len, flank, min_block, edge):
    """'+'/'-' from the two flanks, or None when they do not both anchor."""
    calls = []
    for side in ('L', 'R'):
        hit = best_hit(os.path.join(ref_dir, f'{ref_id}.{side}.fa'),
                       os.path.join(ref_dir, f'{sid}.full.fa'), min_block)
        if not hit:
            continue
        midpoint = (hit[2] + hit[3]) / 2 / target_len
        if midpoint < edge:
            near = 'start'
        elif midpoint > 1 - edge:
            near = 'end'
        else:
            continue          # landed mid-locus: not an anchor, says nothing
        calls.append('+' if (side == 'L') == (near == 'start') else '-')
    if calls and len(set(calls)) == 1:
        return calls[0]
    return None


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-i', '--config', required=True,
                   help='PatchWorkPlot config CSV to audit')
    p.add_argument('-a', '--align-dir', required=True,
                   help="The panel's pairwise_alignments directory, for "
                        'replaying the heuristic on blank Strand values')
    p.add_argument('--flank', type=int, default=8000,
                   help='bp taken from each end as the anchor (default 8000)')
    p.add_argument('--min-block', type=int, default=2000,
                   help='shortest lastz block to trust (default 2000)')
    p.add_argument('--edge', type=float, default=0.2,
                   help='an anchor must land within this fraction of either '
                        'end of the target (default 0.2)')
    p.add_argument('--min-len', type=int, default=15000,
                   help="PatchWorkPlot's --min-len, to replay its heuristic "
                        'on the same blocks it saw (default 15000)')
    args = p.parse_args()

    with open(args.config) as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f'No rows in {args.config}')

    tmp = tempfile.mkdtemp()
    lengths = {}
    for r in rows:
        seq = read_seq(r['Fasta'])
        sid = r['SampleID']
        lengths[sid] = len(seq)
        open(os.path.join(tmp, f'{sid}.full.fa'), 'w').write(f'>{sid}\n{seq}\n')
        open(os.path.join(tmp, f'{sid}.L.fa'), 'w').write(
            f'>{sid}_L\n{seq[:args.flank]}\n')
        open(os.path.join(tmp, f'{sid}.R.fa'), 'w').write(
            f'>{sid}_R\n{seq[-args.flank:]}\n')

    ref = rows[0]['SampleID']
    shown = displayed_strands(rows, args.align_dir, args.min_len)

    bad, unanchored = [], []
    for i, r in enumerate(rows[1:], 1):
        sid = r['SampleID']
        call = flank_strand(tmp, ref, sid, lengths[sid],
                            args.flank, args.min_block, args.edge)
        if call is None:
            unanchored.append(sid)
        elif call != shown[i]:
            bad.append((sid, call, shown[i],
                        r.get('Strand', '').strip() or 'auto'))

    print(f'{args.config}')
    print(f'  reference (pinned to +): {ref}')
    print(f'  {len(rows)} samples, mis-oriented {len(bad)}, '
          f'no anchor {len(unanchored)}')
    for sid, call, disp, src in bad:
        print(f'    {sid:45s} flanks say {call}, drawn as {disp}  ({src})')
    for sid in unanchored:
        print(f'    {sid:45s} no flank anchor, not called')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
