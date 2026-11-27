#!/usr/bin/env python3
"""Draw an improved mitochondrial genome circular map from existing FASTA + TSV annotation.

This version focuses on aesthetics and clarity only; it does not modify annotation.
"""
import argparse
import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Wedge, Circle, PathPatch
from matplotlib.path import Path as MplPath

# -----------------------------
# CLI
# -----------------------------
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--input-dir', type=Path, default=Path('.'))
parser.add_argument('--genbank', type=Path, help='Annotated single-record GenBank input (e.g. MitoHiFi final_mitogenome.gb)')
parser.add_argument('--species', help='Scientific name for the central label')
parser.add_argument('--source', help='Annotation provenance for the figure footer')
parser.add_argument('--out-dir', type=Path, default=Path('results'))
parser.add_argument('--dpi', type=int, default=600, help='PNG resolution (default: 600)')
parser.add_argument('--fasta', default=None, help='FASTA path relative to --input-dir; optional verification with --genbank')
parser.add_argument('--table', default=None, help='Annotation TSV path relative to --input-dir')
parser.add_argument('--prefix', default='mitogenome_map')
parser.add_argument('--window', type=int, default=100)
args = parser.parse_args()
if args.window < 1:
    parser.error('--window must be a positive integer')

folder = args.out_dir
folder.mkdir(parents=True, exist_ok=True)
if args.dpi < 1:
    parser.error('--dpi must be positive')
if args.genbank:
    if args.table:
        parser.error('--table cannot be combined with --genbank')
    rec = SeqIO.read(args.genbank, 'genbank')
    if args.fasta:
        check = SeqIO.read(args.input_dir / args.fasta, 'fasta')
        if str(check.seq).upper() != str(rec.seq).upper():
            parser.error('FASTA and GenBank sequences differ in sequence or orientation')
    rows = []
    for feat in rec.features:
        typ = feat.type
        q = feat.qualifiers
        if typ == 'regulatory' and 'control region' in ' '.join(q.get('regulatory_class', []) + q.get('note', []) + q.get('product', [])).lower():
            typ = 'D-loop'
        if typ not in {'CDS', 'tRNA', 'rRNA', 'D-loop'}:
            continue
        if feat.location is None or len(feat.location.parts) != 1:
            parser.error(f'Compound or missing feature location: {feat.location}; review and prepare a TSV manually')
        from Bio.SeqFeature import ExactPosition
        if not all(isinstance(x, ExactPosition) for x in (feat.location.start, feat.location.end)):
            parser.error(f'Fuzzy feature boundary: {feat.location}; review coordinates before plotting')
        strand = feat.location.strand
        if strand not in (1, -1):
            parser.error(f'Unknown strand: {feat.location}; review annotation before plotting')
        name = 'Control region' if typ == 'D-loop' else q.get('gene', q.get('product', q.get('label', [typ])))[0]
        rows.append(dict(name=name, type=typ, start=int(feat.location.start)+1,
                         end=int(feat.location.end), strand='+' if strand == 1 else '-'))
else:
    if not args.fasta or not args.table:
        parser.error('Provide --genbank or both --fasta and --table')
    rec = SeqIO.read(args.input_dir / args.fasta, 'fasta')
    with (args.input_dir / args.table).open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
if not rows:
    parser.error('No supported annotation features found')
seq = str(rec.seq).upper()
L = len(seq)
species = args.species or rec.annotations.get('organism') or 'Mitochondrial genome'
source = args.source or ('Input GenBank annotation' if args.genbank else 'Input TSV annotation')

# -----------------------------
# Styling
# -----------------------------
plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'lines.solid_capstyle': 'round',
    'lines.solid_joinstyle': 'round',
})

COLORS = {
    'CDS': '#7FB7DA',
    'tRNA': '#8FC7A3',
    'rRNA': '#B7A3D8',
    'D-loop': '#E5B973',
}
GRAY = '#697786'
POS = '#63A26E'
NEG = '#9A76C6'
GRID = '#D7D9DB'
GRID_DARK = '#C6CACE'
LEADER = '#8E949B'
TEXT = '#202124'
SUBTLE = '#5F6368'
PANEL_BG = '#FBFBFC'

# -----------------------------
# Parse features
# -----------------------------
features = []
for row in rows:
    try:
        start = int(row['start']) - 1
        end = int(row['end'])
        strand = row['strand']
        ftype = row['type']
        name = row['name']
    except Exception as e:
        raise ValueError(f'Bad row: {row}') from e

    if not (0 <= start < end <= L):
        raise ValueError(f'Invalid coordinates in row: {row}')
    if strand not in ('+', '-'):
        raise ValueError(f'Invalid strand in row: {row}')
    if ftype not in COLORS:
        raise ValueError(f'Invalid feature type in row: {row}')
    features.append((name, ftype, start, end, strand))

print('Features:', Counter(x[1] for x in features))

# -----------------------------
# Geometry helpers
# -----------------------------
def theta(pos):
    return 90.0 - 360.0 * pos / L

def polar_to_xy(pos, radius):
    ang = math.radians(theta(pos))
    return np.array([radius * math.cos(ang), radius * math.sin(ang)])

def feature_midpoint(start, end):
    return (start + end) / 2.0

def distribute(values, low, high, min_gap):
    """Monotonic spacing with limited displacement to reduce leader crossings."""
    vals = np.array(sorted(values), dtype=float)
    placed = vals.copy()
    if len(placed) == 0:
        return placed
    placed[0] = max(placed[0], low)
    for i in range(1, len(placed)):
        placed[i] = max(placed[i], placed[i-1] + min_gap)
    overflow = placed[-1] - high
    if overflow > 0:
        placed -= overflow
    for i in range(len(placed)-2, -1, -1):
        placed[i] = min(placed[i], placed[i+1] - min_gap)
    underflow = low - placed[0]
    if underflow > 0:
        placed += underflow
    return placed

# -----------------------------
# Figure canvas
# -----------------------------
fig = plt.figure(figsize=(14.5, 14.5), facecolor='white')
ax = fig.add_axes([0.03, 0.30, 0.94, 0.66])
ax.set_aspect('equal')
ax.axis('off')
ax.set_xlim(-1.82, 1.82)
ax.set_ylim(-1.27, 1.27)

# Radii (outer to inner)
R_FWD = 1.03
R_REV = 0.865
R_GC = 0.635
R_SKEW = 0.405
W_GENE = 0.105
W_CENTER = 0.012

# Background track rings (soft)
for r, lw, col in [
    (R_FWD, 1.0, GRID_DARK),
    (R_REV, 1.0, GRID_DARK),
    (R_GC, 0.85, GRID),
    (R_SKEW, 0.85, GRID),
]:
    ax.add_patch(Circle((0, 0), r + (W_GENE/2 if r in (R_FWD, R_REV) else 0),
                        fill=False, ec=col, lw=lw, zorder=0))

# Main gene wedges
labels = {-1: [], 1: []}
for name, ftype, start, end, strand in features:
    r = R_FWD if strand == '+' else R_REV
    mid = feature_midpoint(start, end)
    wedge = Wedge(
        (0, 0), r + W_GENE/2, theta(end), theta(start), width=W_GENE,
        facecolor=COLORS[ftype], edgecolor='white', lw=0.55, zorder=3,
        joinstyle='round', antialiased=True
    )
    ax.add_patch(wedge)

    # subtle highlight line at outer boundary for smoothness
    ax.add_patch(Wedge(
        (0, 0), r + W_GENE/2, theta(end), theta(start), width=0.007,
        facecolor='white', edgecolor='none', alpha=0.35, zorder=4
    ))

    if ftype == 'rRNA':
        name = name.replace(' ribosomal RNA', ' rRNA')
    anchor = polar_to_xy(mid, r + W_GENE/2)
    labels[1 if anchor[0] >= 0 else -1].append((anchor, name, ftype, start, end, strand))

# Composition tracks
valid = sum(seq.count(b) for b in 'ACGT')
if not valid:
    raise ValueError('No A/C/G/T found in FASTA sequence.')
mean_gc = (seq.count('G') + seq.count('C')) / valid

for i in range(0, L, args.window):
    w = seq[i:i + args.window]
    n = sum(w.count(b) for b in 'ACGT')
    g = w.count('G')
    c = w.count('C')
    mid = i + len(w) / 2.0

    if n:
        value = (g + c) / n
        scale = 0.17
        r0 = R_GC
        r1 = r0 + scale * (value - mean_gc)
        p0 = polar_to_xy(mid, r0)
        p1 = polar_to_xy(mid, r1)
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=GRAY, lw=1.35, zorder=2)

    if (g + c) > 0:
        skew = (g - c) / (g + c)
        scale = 0.11
        r0 = R_SKEW
        r1 = r0 + scale * skew
        p0 = polar_to_xy(mid, r0)
        p1 = polar_to_xy(mid, r1)
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=POS if skew >= 0 else NEG, lw=1.35, zorder=2)

# Scale ticks
for pos in range(0, L, 2000):
    p0 = polar_to_xy(pos, R_FWD + W_GENE/2 + 0.008)
    p1 = polar_to_xy(pos, R_FWD + W_GENE/2 + 0.033)
    ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color='#333333', lw=0.8, zorder=5)
    tx = polar_to_xy(pos, R_FWD + W_GENE/2 + 0.058)
    ax.text(tx[0], tx[1], f'{pos//1000} kb', ha='center', va='center', fontsize=8.5, color=TEXT)

# Center white disk for readability
ax.add_patch(Circle((0, 0), 0.235, fc='white', ec='none', zorder=1))
ax.text(0, 0.085, species, ha='center', va='center',
        fontsize=min(17, 300/max(len(species),1)), fontstyle='italic', color=TEXT)
ax.text(0, -0.005, f'{L:,} bp', ha='center', va='center', fontsize=18, color=TEXT)
ax.text(0, -0.105, rec.id, ha='center', va='center', fontsize=11.5, color=SUBTLE)

# Label placement / leader lines
x_text = 1.58
x_mid = 1.28
label_font = 11
for side, items in labels.items():
    # sort by y coordinate
    items = sorted(items, key=lambda x: polar_to_xy((x[3]+x[4])/2, 1.15)[1])
    target_ys = [polar_to_xy((pt[3]+pt[4])/2, 1.15)[1] for pt in items]
    y_positions = distribute(target_ys, low=-1.08, high=1.08, min_gap=min(0.085, 2.16/max(1,len(items)-1)))

    for y, (anchor, name, ftype, start, end, strand) in zip(y_positions, items):
        sign = 1 if side == 1 else -1
        x1, y1 = anchor
        x2 = sign * x_mid
        x3 = sign * x_text

        # soft rounded leader line in 3 segments
        outer = polar_to_xy((start+end)/2, 1.15)
        ax.plot([x1, outer[0]], [y1, outer[1]], color=LEADER, lw=.65, zorder=1)
        path = MplPath([tuple(outer), (sign*1.22, outer[1]), (sign*1.27, y), (x3,y)],
                       [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
        ax.add_patch(PathPatch(path, facecolor='none', edgecolor=LEADER, lw=.7, capstyle='round', zorder=1))
        ax.add_patch(Circle((x1, y1), 0.0045, fc=LEADER, ec='none', zorder=2))

        ax.text(x3 + sign * 0.02, y, name,
                ha='left' if side == 1 else 'right', va='center',
                fontsize=label_font, color=TEXT, clip_on=False)

# -----------------------------
# Bottom panel / legend
# -----------------------------
panel = fig.add_axes([0.055, 0.045, 0.89, 0.21])
panel.set_xlim(0, 1)
panel.set_ylim(0, 1)
panel.axis('off')
panel.set_facecolor('white')

panel.text(0.00, 0.95, 'Circular map tracks (outermost to innermost)',
           fontsize=16, fontweight='bold', color=TEXT, va='top')

track_rows = [
    ('1', 'Genes — forward strand (+)', 'Features on the positive strand of the plotted sequence.'),
    ('2', 'Genes — reverse strand (−)', 'Features on the negative strand; same feature colors as above.'),
    ('3', 'GC content', f'(G+C)/(A+T+G+C); outward: above genome mean ({mean_gc:.2%}); inward: below mean.'),
    ('4', 'GC skew', '(G−C)/(G+C); outward: positive (G>C); inward: negative (C>G).'),
]
row_y = [0.76, 0.57, 0.38, 0.19]

for (num, title, desc), y in zip(track_rows, row_y):
    panel.text(0.012, y, num, ha='center', va='center', fontsize=11, fontweight='bold', color='#333333',
               bbox=dict(boxstyle='circle,pad=0.31', fc='#F2F3F5', ec='#C9CDD1', lw=0.8))
    if num in ('1', '2'):
        x0 = 0.05
        for j, key in enumerate(['CDS', 'tRNA', 'rRNA', 'D-loop']):
            panel.add_line(Line2D([x0 + j*0.013, x0 + 0.010 + j*0.013], [y, y],
                                  lw=6, color=COLORS[key]))
    elif num == '3':
        panel.add_line(Line2D([0.051, 0.082], [y, y], lw=3.4, color=GRAY))
    else:
        panel.add_line(Line2D([0.051, 0.065], [y, y], lw=3.4, color=POS))
        panel.add_line(Line2D([0.069, 0.083], [y, y], lw=3.4, color=NEG))

    panel.text(0.105, y + 0.027, title, fontsize=12.4, fontweight='bold', color=TEXT, va='center')
    panel.text(0.105, y - 0.037, desc, fontsize=10.2, color=TEXT, va='center')

# feature color legend
handles = [
    Patch(facecolor=COLORS['CDS'], edgecolor='none', label='Protein-coding gene'),
    Patch(facecolor=COLORS['tRNA'], edgecolor='none', label='tRNA'),
    Patch(facecolor=COLORS['rRNA'], edgecolor='none', label='rRNA'),
    Patch(facecolor=COLORS['D-loop'], edgecolor='none', label='Control region (D-loop)'),
]
panel.legend(handles=handles, ncol=4, loc='lower left', bbox_to_anchor=(0.0, -0.03),
             frameon=False, fontsize=10.5, handlelength=1.6, columnspacing=1.6)

fig.text(0.5, 0.020,
         f'Composition tracks: non-overlapping {args.window} bp windows (last window may be shorter). Coordinates in kb.',
         ha='center', fontsize=10.2, color=SUBTLE)
fig.text(0.5, 0.005,
         f'{source}. Circular representation; physical circularity not independently validated.',
         ha='center', fontsize=9.5, color=SUBTLE)

# Save files
for ext in ('pdf', 'svg', 'png'):
    out = folder / f'{args.prefix}.{ext}'
    fig.savefig(out, dpi=args.dpi if ext == 'png' else 180, facecolor='white', bbox_inches='tight', pad_inches=0.16)
    print('Saved:', out)
plt.close(fig)
print(f'GC content: {mean_gc:.2%}')
