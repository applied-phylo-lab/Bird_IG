#!/usr/bin/env python3
"""Compose CloseRead's QC panels and the read-support panels into one figure.

CloseRead draws each of its panels as a separate PNG, one per locus and contig.
This puts them in a single figure, one column per haplotype x locus, every panel
on the same x axis, with the read tiling and the inversion calls underneath.

The CloseRead rows are drawn to match its own output exactly: same inputs, same
colours, same fill steps, same alphas, taken from
closeread/scripts/CloseRead_plot.py. That is why this script is matplotlib
rather than R like the rest of plots/ -- reproducing another tool's figures in a
different plotting library would drift. Constants that came from CloseRead are
marked CR below; do not "tidy" them.

Rows, top to bottom:
  Coverage by Reads      depth by MAPQ band (60 / 1-59 / 0), CloseRead's
                         readcoverage.all
  Basepair view          a strip of per-kb poorly-supported fraction over the
                         per-position mismatch fill, CloseRead's
                         basecoverage.PerCorrect
  Mapping quality        \\
  Mismatch rate           |  the position-wise panels of CloseRead's
  Long indels (>2)        |  summary.allreads, one read per point
  Soft clipped bases     /
  reads                  the read tiling, packed as IGV does
  inversions             coloured by how each one is supported
  V genes

CloseRead's own MAPQ histogram and locus-length bar are not here: neither is a
function of genomic position, so neither can share the x axis.

Inputs: a CloseRead run directory (its errorStats/ and errorPlots/ output) and
the read_support tracks built by extract_read_support.py.

Usage:
    python read_support/plot_closeread_combined.py \
        --closeread /local/storage/kav67/RedwingedBlackbird_new/closeread \
        --sample bAgePho2 \
        -i /local/storage/kav67/clean_birds \
        --order Songbirds --species RedWinged_Blackbird \
        --column bAgePho2_pri:IGH --column bAgePho2_pri:IGL \
        --column bAgePho2_alt:IGL
"""

import os
import sys
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ---- CR: straight out of closeread/scripts/CloseRead_plot.py ----------------
CR_COLOR60 = "#BBBBBB"          # MapQ = 60
CR_COLORMID = "#EECC66"         # MapQ = 1~59
CR_COLOR0 = "#BB5566"           # MapQ = 0
CR_CHR1_COLOR = "#6AABD7"       # primary haplotype
CR_CHR2_COLOR = "#F0DDB8"       # alternate haplotype
CR_HEATMAP = LinearSegmentedColormap.from_list(
    'custom', [(1, 1, 1), (0.6, 0.6, 0.6), (0.2, 0.2, 0.2), (0, 0, 0)], N=100)
CR_HEATMAP_VMAX = 50            # vmin=0, vmax=50
CR_BIN_SIZE = 1000              # calculate_bin_counts bin_size
CR_BASEVIEW_THRESHOLD = 80      # calculate_bin_counts baseview_correct_threshold
CR_READ_COLUMNS = [
    'read_name', 'chromosome', 'start', 'read_length', 'mapping_quality',
    'mismatches', 'mismatch_rate', 'longindels', 'total_indel_length',
    'indel_rate', 'soft_clipping', 'hard_clipping']
# -----------------------------------------------------------------------------

# read-support colours, matching plot_read_support.R
SPANNED = "#2a7f62"
CHAINED = "#3f7ea8"
UNSUPPORTED = "#c44536"
READ_GREY = "grey"
SUPPORT_COLS = {'read': SPANNED, 'chain': CHAINED, 'none': UNSUPPORTED}
SUPPORT_LABS = {'read': 'spanned by one read',
                'chain': 'held by an overlapping read chain',
                'none': 'unsupported'}

# short y labels: CloseRead's own wrap onto three lines, which collides with
# the next panel once several are stacked in a column
ROWS = [
    ('coverage', 1.30),
    ('strip',    0.22),          # the heatmap bar sits directly on the mismatch panel
    ('mismatch', 1.10),
    ('mapq',     0.70),
    ('mmrate',   0.70),
    ('indels',   0.70),
    ('softclip', 0.70),
    ('reads',    3.00),
    ('inv',      2.00),
    ('genes',    0.75),
]


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------

def load_closeread(cr_home, sample, locus, contig):
    """CloseRead's per-position pileup table and per-read stats for one contig."""
    plots = os.path.join(cr_home, 'errorPlots', sample)
    stats = os.path.join(cr_home, 'errorStats', sample)

    base_csv = os.path.join(plots, f'{locus}.base.exactmismatch.csv')
    read_txt = os.path.join(stats, f'{locus}.txt')
    for p in (base_csv, read_txt):
        if not os.path.exists(p):
            sys.exit(f"CloseRead output not found: {p}")

    pileup = pd.read_csv(base_csv)
    pileup = pileup[pileup['Chrom'] == contig].sort_values('Pos')
    if pileup.empty:
        sys.exit(f"no rows for {contig} in {base_csv}")

    reads = pd.read_csv(read_txt, sep='\t', names=CR_READ_COLUMNS)
    reads = reads[reads['chromosome'] == contig].copy()
    reads['end'] = reads['start'] + reads['read_length'] - 1

    # CR: the rosybrown and purple spans. Both files are usually empty.
    spans_mismatch = read_regions(os.path.join(plots, f'{locus}.read.mismatch.txt'), contig)
    spans_break = read_regions(os.path.join(plots, f'{locus}.break.txt'), contig)
    return pileup, reads, spans_mismatch, spans_break


def read_regions(path, contig):
    """Parse 'contig:start-end' lines, skipping anything for another contig."""
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.strip()
        if not line or ':' not in line:
            continue
        c, rng = line.rsplit(':', 1)
        if c != contig or '-' not in rng:
            continue
        a, b = rng.split('-', 1)
        try:
            out.append((int(a), int(b)))
        except ValueError:
            continue
    return out


def load_tracks(input_dir, order, species, haplotype, locus):
    """The read_support tables for one haplotype x locus."""
    d = os.path.join(input_dir, order, species, haplotype, 'read_support')
    def one(name):
        p = os.path.join(d, f'{haplotype}_{locus}_{name}.tsv')
        if not os.path.exists(p):
            sys.exit(f"track not found, run extract_read_support.py first: {p}")
        return pd.read_csv(p, sep='\t')
    return one('reads'), one('inversions'), one('genes')


def mapq_coverage(reads, lo, hi):
    """CR: coverage() -- per-base depth in the three MAPQ bands, not stacked."""
    n = hi - lo + 1
    bands = {'c60': np.zeros(n, dtype=int),
             'cmid': np.zeros(n, dtype=int),
             'c0': np.zeros(n, dtype=int)}
    for _, r in reads.iterrows():
        a = max(int(r['start']), lo) - lo
        b = min(int(r['end']), hi) - lo
        if b < a:
            continue
        q = r['mapping_quality']
        key = 'c60' if q == 60 else ('c0' if q == 0 else 'cmid')
        bands[key][a:b + 1] += 1
    return np.arange(lo, hi + 1), bands


def bin_counts(pileup):
    """CR: calculate_bin_counts -- % of each kb whose positions are well supported.

    Bins with no qualifying position are absent from CloseRead's table and so
    are absent from its heatmap too; they are filled with 0 here so the strip
    stays aligned to genomic position.
    """
    kept = pileup[pileup['PercentCorrect'] > CR_BASEVIEW_THRESHOLD]
    counts = ((kept['Pos'] // CR_BIN_SIZE) * CR_BIN_SIZE).value_counts()
    lo = (pileup['Pos'].min() // CR_BIN_SIZE) * CR_BIN_SIZE
    hi = (pileup['Pos'].max() // CR_BIN_SIZE) * CR_BIN_SIZE
    edges = np.arange(lo, hi + CR_BIN_SIZE, CR_BIN_SIZE)
    pct = np.array([counts.get(e, 0) / CR_BIN_SIZE * 100 for e in edges])
    return edges, 100 - pct          # CR plots 100 - wellCount percent


def pack(intervals, gap=500):
    """Lowest row where each interval clears the previous one (IGV packing)."""
    order = sorted(range(len(intervals)), key=lambda i: intervals[i][0])
    ends, out = [], [0] * len(intervals)
    for i in order:
        s, e = intervals[i]
        for r, occupied in enumerate(ends):
            if s > occupied + gap:
                ends[r] = e
                out[i] = r
                break
        else:
            ends.append(e)
            out[i] = len(ends) - 1
    return out


# --------------------------------------------------------------------------
# drawing
# --------------------------------------------------------------------------

def draw_spans(ax, spans_mismatch, spans_break, zorder_mm, zorder_br):
    """CR: rosybrown for read-view high-mismatch, purple for coverage breaks."""
    for a, b in spans_mismatch:
        ax.axvspan(a, b, facecolor='rosybrown', alpha=0.2, zorder=zorder_mm)
    for a, b in spans_break:
        # CR: widen a short break so it stays visible
        if b - a < 5000:
            ax.axvspan(a - 4000, b + 4000, facecolor='purple', alpha=0.7, zorder=zorder_br)
        else:
            ax.axvspan(a, b, facecolor='purple', alpha=0.7, zorder=zorder_br)


def panel_coverage(ax, positions, bands, spans_mm, spans_br):
    draw_spans(ax, spans_mm, spans_br, 0, 1)
    # CR: three independent fills, step="pre", alphas 0.8 / 0.9 / 0.5
    ax.fill_between(positions, bands['c60'], step="pre", alpha=0.8,
                    label='MapQ = 60', facecolor=CR_COLOR60, zorder=0.5)
    ax.fill_between(positions, bands['cmid'], step="pre", alpha=0.9,
                    label='MapQ = 1~59', facecolor=CR_COLORMID, zorder=0.5)
    ax.fill_between(positions, bands['c0'], step="pre", alpha=0.5,
                    label='MapQ = 0', facecolor=CR_COLOR0, zorder=0.5)
    ax.set_ylabel('Coverage')


def panel_strip(ax, edges, poor_pct, lo, hi):
    """CR: the heatmap bar above the basepair view, vmin 0 vmax 50.

    CloseRead draws this with sns.heatmap, which lays the bins out as equal
    cells across the whole axis with no reference to genomic position. That is
    reproduced here rather than corrected, so the strip matches CloseRead cell
    for cell. With every bin present, as it is here, the two differ only in the
    partial bins at each end of the locus -- under one bin width.
    """
    ax.imshow(poor_pct[np.newaxis, :], aspect='auto', cmap=CR_HEATMAP,
              vmin=0, vmax=CR_HEATMAP_VMAX, extent=(lo, hi, 0, 1))
    ax.set_xlim(lo, hi)
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)


def panel_mismatch(ax, pileup, colour, spans_mm, spans_br):
    draw_spans(ax, spans_mm, spans_br, 3, 3)
    # CR: fill_between(Pos, 100 - PercentCorrect, step="mid", alpha=1), ylim 0-101
    ax.fill_between(pileup['Pos'], 100 - pileup['PercentCorrect'], step="mid",
                    alpha=1, color=colour, zorder=2)
    ax.set_ylim(0, 101)
    ax.set_ylabel('% of mismatch\nper position')


def panel_scatter(ax, reads, column, colour, ylabel):
    # CR: plot_summary uses s=10, linewidth=0, one point per read at its start
    ax.scatter(reads['start'], reads[column], color=colour, s=10, linewidth=0)
    ax.set_ylabel(ylabel, fontsize=8)


def panel_reads(ax, reads, lo, hi):
    sel = reads[(reads['end'] >= lo) & (reads['start'] <= hi)].copy()
    rows = pack(list(zip(sel['start'], sel['end'])))
    for (a, b), r in zip(zip(sel['start'], sel['end']), rows):
        ax.plot([a, b], [r, r], color=READ_GREY, linewidth=1.0,
                solid_capstyle='butt')
    ax.set_ylim(max(rows) + 1 if rows else 1, -1)
    ax.set_yticks([])
    ax.set_ylabel('reads')


def panel_inversions(ax, inv, lo, hi):
    sel = inv[inv['kind'] == 'diagonal'] if len(inv) else inv
    if len(sel) == 0:
        ax.text(0.5, 0.5, 'no inverted self-alignments', ha='center', va='center',
                transform=ax.transAxes, color='0.4', fontsize=8, fontweight='normal')
        ax.set_yticks([])
        ax.set_ylabel('inversions')
        return
    rows = pack(list(zip(sel['start'], sel['end'])))
    for (a, b, sup), r in zip(zip(sel['start'], sel['end'], sel['support']), rows):
        ax.plot([a, b], [r, r], color=SUPPORT_COLS.get(sup, '0.5'),
                linewidth=1.4, solid_capstyle='butt')
    ax.set_ylim(max(rows) + 1, -1)
    ax.set_yticks([])
    ax.set_ylabel('inversions')


def panel_genes(ax, genes):
    for _, g in genes.iterrows():
        up = g['strand'] == '+'
        # Both strands black. The grey was there to tell the two halves of a
        # mirror pair apart while the track was drawn from the un-collapsed
        # BED; on the de-mirrored BED every tick is a real gene, so strand is
        # carried by direction alone.
        ax.plot([g['start'], g['start']], [0.12, 0.9] if up else [-0.12, -0.9],
                color='0.1', linewidth=0.7)
    ax.axhline(0, color='0.75', linewidth=0.4)
    ax.set_ylim(-1, 1)
    ax.set_yticks([])
    ax.set_ylabel('V genes')
    ax.set_xlabel('Genomic Position')


# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(
        description="CloseRead QC panels and read support in one figure",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--closeread', required=True, help="CloseRead run directory")
    p.add_argument('--sample', required=True, help="CloseRead species id, e.g. bAgePho2")
    p.add_argument('-i', '--input_dir', required=True)
    p.add_argument('--order', required=True)
    p.add_argument('--species', required=True)
    p.add_argument('--column', action='append', required=True,
                   metavar='HAPLOTYPE:LOCUS',
                   help="One figure column; repeat for more")
    p.add_argument('-o', '--out', required=True, help="Output path, without extension")
    p.add_argument('--panel-labels', default='A,B,C,D,E,F',
                   help="Comma-separated panel letters, one per --column, drawn "
                        "top left of each. Pass an empty string for none")
    p.add_argument('--width-per-column', type=float, default=7.0)
    p.add_argument('--height', type=float, default=15.0)
    args = p.parse_args()

    # CR: plot_coverage / plot_mismatch_coverage set these globally
    plt.rcParams["font.weight"] = "bold"
    plt.rcParams["axes.labelweight"] = "bold"

    cols = [c.split(':') for c in args.column]
    labels = [x.strip() for x in args.panel_labels.split(',')] if args.panel_labels else []
    heights = [h for _, h in ROWS]
    fig = plt.figure(figsize=(args.width_per_column * len(cols), args.height))
    gs = GridSpec(len(ROWS), len(cols), figure=fig, height_ratios=heights,
                  hspace=0.34, wspace=0.22)

    for ci, (haplotype, locus) in enumerate(cols):
        reads_tsv, inv, genes = load_tracks(args.input_dir, args.order,
                                            args.species, haplotype, locus)
        contig = reads_tsv['contig'].iloc[0]
        colour = CR_CHR2_COLOR if haplotype.endswith('_alt') else CR_CHR1_COLOR
        pileup, cr_reads, spans_mm, spans_br = load_closeread(
            args.closeread, args.sample, locus, contig)

        # CR sets the x range from the pileup, which covers the locus
        lo, hi = int(pileup['Pos'].min()), int(pileup['Pos'].max())
        positions, bands = mapq_coverage(cr_reads, lo, hi)
        edges, poor_pct = bin_counts(pileup)

        axes = {}
        for ri, (name, _) in enumerate(ROWS):
            axes[name] = fig.add_subplot(gs[ri, ci])

        panel_coverage(axes['coverage'], positions, bands, spans_mm, spans_br)
        axes['coverage'].set_title(
            f'{haplotype}  {locus}  ({contig}, {(hi - lo + 1) / 1000:.1f} kb)',
            fontweight='bold', size=12)
        # panel letter, outside the axes at its top left
        if ci < len(labels) and labels[ci]:
            axes['coverage'].text(-0.09, 1.42, labels[ci],
                                  transform=axes['coverage'].transAxes,
                                  fontsize=20, fontweight='bold',
                                  va='top', ha='left')
        panel_strip(axes['strip'], edges, poor_pct, lo, hi)
        panel_mismatch(axes['mismatch'], pileup, colour, spans_mm, spans_br)
        panel_scatter(axes['mapq'], cr_reads, 'mapping_quality', colour, 'MapQ')
        panel_scatter(axes['mmrate'], cr_reads, 'mismatch_rate', colour, 'Mismatch\nrate')
        panel_scatter(axes['indels'], cr_reads, 'longindels', colour, 'Indels\n(>2)')
        panel_scatter(axes['softclip'], cr_reads, 'soft_clipping', colour,
                      'Soft\nclipped')
        panel_reads(axes['reads'], reads_tsv, lo, hi)
        panel_inversions(axes['inv'], inv, lo, hi)
        panel_genes(axes['genes'], genes)

        for name, ax in axes.items():
            if name != 'strip':
                ax.set_xlim(lo, hi)
            if name != 'genes':
                ax.set_xticklabels([])
            ax.tick_params(labelsize=7)
            ax.yaxis.labelpad = 2
            if ci > 0:
                ax.set_ylabel('')

        print(f"  {haplotype} {locus} on {contig}: {lo}-{hi}, "
              f"{len(cr_reads)} reads, mean depth "
              f"{(bands['c60'] + bands['cmid'] + bands['c0']).mean():.0f}x, "
              f"{int((cr_reads['mapping_quality'] != 60).sum())} reads below MAPQ 60")

    legend_handles = [
        Patch(facecolor=CR_COLOR60, alpha=0.8, label='MapQ = 60'),
        Patch(facecolor=CR_COLORMID, alpha=0.9, label='MapQ = 1~59'),
        Patch(facecolor=CR_COLOR0, alpha=0.5, label='MapQ = 0'),
    ] + [Line2D([], [], color=c, linewidth=2, label=SUPPORT_LABS[k])
         for k, c in SUPPORT_COLS.items()]
    fig.legend(handles=legend_handles, loc='lower center', ncol=6, frameon=False,
               bbox_to_anchor=(0.5, -0.004), prop={'weight': 'normal', 'size': 9})

    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    for ext in ('svg', 'png'):
        path = f'{args.out}.{ext}'
        fig.savefig(path, format=ext, dpi=150, bbox_inches='tight')
        print(f"wrote {path}")


if __name__ == '__main__':
    main()
