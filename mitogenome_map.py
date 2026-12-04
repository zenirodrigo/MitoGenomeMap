#!/usr/bin/env python3
"""Draw circular mitochondrial genome maps from annotated GenBank or FASTA plus TSV/GFF3.

Supports GetOrganelle assemblies with independently supplied annotations. Does not assemble or annotate sequences.
"""
import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from urllib.parse import unquote
from io import StringIO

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
parser.add_argument('--getorganelle', type=Path, help='GetOrganelle path_sequence FASTA, or output directory with exactly one such FASTA; requires external annotation')
parser.add_argument('--gff3', type=Path, help='GFF3 annotation matching the selected FASTA (relative to --input-dir)')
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

# Resolve GetOrganelle assembly input without guessing among alternative paths.
if args.getorganelle is not None:
    if args.fasta:
        parser.error('--getorganelle replaces --fasta; do not supply both')
    go = args.getorganelle
    if go.is_dir():
        candidates = sorted(go.glob('*.path_sequence.fasta'))
        candidates = [p for p in candidates if p.is_file()]
        if len(candidates) != 1:
            parser.error(f'Found {len(candidates)} *.path_sequence.fasta files in {go}; '
                         'select the intended assembly with --getorganelle /path/to/file.fasta')
        go = candidates[0]
    if not go.is_file():
        parser.error(f'GetOrganelle FASTA not found: {go}')
    args.fasta = str(go.resolve())
    print('GetOrganelle assembly:', go)
    if not any((args.genbank, args.table, args.gff3)):
        parser.error('GetOrganelle FASTA contains sequence, not gene coordinates; '
                     'supply --genbank, --gff3 or --table from an external annotation of this assembly')

if sum(bool(x) for x in (args.genbank, args.table, args.gff3)) > 1:
    parser.error('Choose exactly one annotation input: --genbank, --table or --gff3')

def read_single_fasta(path):
    try:
        return SeqIO.read(path, 'fasta')
    except ValueError as exc:
        parser.error(f'Expected exactly one FASTA record in {path}: {exc}. '
                     'Select a single reviewed mitogenome; do not concatenate scaffolds.')

def read_gff3(path, record):
    """Read simple, strand-specific GFF3 features on the exact FASTA record."""
    rows, seen_ids, seen_cds_parents = [], set(), set()
    parsed, parents, embedded = [], {}, []
    in_fasta = False
    aliases = {'cds': 'CDS', 'trna': 'tRNA', 'rrna': 'rRNA',
               'd-loop': 'D-loop', 'd_loop': 'D-loop', 'control_region': 'D-loop',
               'mitochondrial_control_region': 'D-loop'}
    with path.open(encoding='utf-8') as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.rstrip('\r\n')
            if in_fasta:
                embedded.append(raw)
                continue
            if line == '##FASTA':
                in_fasta = True
                continue
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) != 9:
                parser.error(f'GFF3 line {line_no}: expected nine tab-separated fields')
            seqid, _, typ, start, end, _, strand, _, attrs = fields
            q = {}
            if attrs != '.':
                for item in attrs.split(';'):
                    if not item:
                        continue
                    if '=' not in item:
                        parser.error(f'GFF3 line {line_no}: attributes must use key=value syntax')
                    key, val = item.split('=', 1)
                    q[unquote(key)] = [unquote(x) for x in val.split(',')]
            parsed.append((line_no, unquote(seqid), typ, start, end, strand, q))
            if q.get('ID') and unquote(seqid) == record.id:
                parents[q['ID'][0]] = q
    if embedded:
        matches = [r for r in SeqIO.parse(StringIO(''.join(embedded)), 'fasta') if r.id == record.id]
        if len(matches) != 1 or str(matches[0].seq).upper() != str(record.seq).upper():
            parser.error('Embedded GFF3 FASTA does not match the selected FASTA sequence')
    def label(q, visited=None):
        visited = set() if visited is None else visited
        for key in ('gene', 'gene_name', 'Name', 'product', 'label'):
            if q.get(key) and q[key][0]:
                return q[key][0]
        for parent in q.get('Parent', []):
            if parent in parents and parent not in visited:
                visited.add(parent)
                inherited = label(parents[parent], visited)
                if inherited:
                    return inherited
        return None
    for line_no, seqid, typ, start, end, strand, q in parsed:
        mapped = aliases.get(typ.lower())
        if typ.lower() == 'regulatory':
            description = ' '.join(q.get('regulatory_class', []) + q.get('Name', []) +
                                   q.get('note', []) + q.get('product', [])).lower()
            if 'control region' in description or 'control_region' in description:
                mapped = 'D-loop'
        if not mapped:
            continue  # Do not double-plot gene, exon, or transcript parent rows.
        if seqid != record.id:
            parser.error(f'GFF3 line {line_no}: sequence ID {seqid!r} does not match FASTA ID {record.id!r}')
        try:
            s, e = int(start), int(end)
        except ValueError:
            parser.error(f'GFF3 line {line_no}: coordinates must be integers')
        if not 1 <= s <= e <= len(record.seq):
            parser.error(f'GFF3 line {line_no}: coordinates outside the FASTA or origin-spanning; review manually')
        if strand not in ('+', '-'):
            parser.error(f'GFF3 line {line_no}: expected explicit + or - strand; review annotation')
        ids = q.get('ID', [])
        if any(i in seen_ids for i in ids):
            parser.error(f'GFF3 line {line_no}: repeated feature ID (multipart feature); review and use an explicit TSV')
        seen_ids.update(ids)
        if mapped == 'CDS':
            pp = q.get('Parent', [])
            if any(i in seen_cds_parents for i in pp):
                parser.error(f'GFF3 line {line_no}: multipart CDS; review and use an explicit TSV')
            seen_cds_parents.update(pp)
        name = 'Control region' if mapped == 'D-loop' else (label(q) or (ids[0] if ids else mapped))
        rows.append(dict(name=name, type=mapped, start=s, end=e, strand=strand))
    return rows

if args.genbank:
    rec = SeqIO.read(args.genbank, 'genbank')
    if args.fasta:
        check = read_single_fasta(args.input_dir / args.fasta)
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
    if not args.fasta or not (args.table or args.gff3):
        parser.error('Provide --genbank or both --fasta and --table (or --gff3)')
    rec = read_single_fasta(args.input_dir / args.fasta)
    if args.gff3:
        rows = read_gff3(args.input_dir / args.gff3, rec)
    else:
        with (args.input_dir / args.table).open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
if not rows:
    parser.error('No supported annotation features found')
seq = str(rec.seq).upper()
L = len(seq)
species = args.species or rec.annotations.get('organism') or 'Mitochondrial genome'
annotation_kind = 'GenBank' if args.genbank else ('GFF3' if args.gff3 else 'TSV')
source = args.source or (('GetOrganelle assembly; external ' if args.getorganelle else 'Input ') + annotation_kind + ' annotation')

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

# V4: angular labels and directional, curved gene glyphs.
from matplotlib.colors import to_rgb

def xy(pos, radius):
    t = 2*np.pi*np.asarray(pos)/L
    return np.stack((radius*np.sin(t), radius*np.cos(t)), axis=-1)

def dark(c):
    return tuple(np.asarray(to_rgb(c))*.62)

COLORS.update({'CDS':'#739BCB','tRNA':'#77B9A0','rRNA':'#B399CD','D-loop':'#E8B66D'})
fig = plt.figure(figsize=(12, 12.5), facecolor='white')
ax = fig.add_axes([.025,.19,.95,.79], aspect='equal')
ax.set(xlim=(-1.67,1.67), ylim=(-1.67,1.67)); ax.axis('off')
R_FWD,R_REV,R_GC,R_SKEW = 1.02,.82,.60,.45
W = .17
for r in (R_FWD,R_REV):
    ax.add_patch(Wedge((0,0),r+W/2,0,360,width=W,fc='#F2F4F6',ec='#DCE1E5',lw=.65,zorder=0))
for r in (R_GC,R_SKEW):
    ax.add_patch(Circle((0,0),r,fc='none',ec='#B9C1C9',lw=.7,zorder=2))

def gene_shape(s,e,r,strand,typ):
    # Keep all geometry within annotated coordinates. Small RNAs use short arrowheads.
    span=e-s; head=min(span*.45,L*.013); lo=r-W/2; hi=r+W/2
    if typ=='D-loop':
        ax.add_patch(Wedge((0,0),hi,90-360*e/L,90-360*s/L,width=W,fc=COLORS[typ],ec='white',lw=.75,joinstyle='round',zorder=4)); return
    tail,neck,tip=(s,e-head,e) if strand=='+' else (e,s+head,s)
    a=np.linspace(tail,neck,max(5,int(span/L*500)))
    points=np.vstack((xy(a,hi),xy(tip,r),xy(a[::-1],lo)))
    ax.add_patch(plt.Polygon(points,closed=True,fc=COLORS[typ],ec='white',lw=.75,joinstyle='round',zorder=4))

# Non-overlapping windows drawn as filled arcs, without interpolating or smoothing.
valid=sum(seq.count(b) for b in 'ACGT')
if not valid: raise ValueError('No A/C/G/T found in FASTA sequence.')
mean_gc=(seq.count('G')+seq.count('C'))/valid
for s in range(0,L,args.window):
    e=min(L,s+args.window); w=seq[s:e]; g,c=w.count('G'),w.count('C'); n=sum(w.count(b) for b in 'ACGT')
    def area(r,v,color):
        if abs(v)<1e-12: return
        a,b=sorted((r,r+v))
        ax.add_patch(Wedge((0,0),b,90-360*e/L,90-360*s/L,width=b-a,fc=color,ec='none',zorder=1))
    if n: area(R_GC,.23*((g+c)/n-mean_gc),GRAY)
    if g+c: area(R_SKEW,.12*(g-c)/(g+c),POS if g>=c else NEG)

# Inner coordinate scale is isolated from gene labels.
step=max(1, int(10**math.floor(math.log10(L/8))))
step=min((step,2*step,5*step,10*step),key=lambda x:abs(L/x-8))
for p in range(0,L,step):
    if p and L-p < step*.55: continue
    a,b=xy(p,.325),xy(p,.345)
    ax.plot(*np.array([a,b]).T,c='#89929A',lw=.8)
    ax.text(*xy(p,.30),f'{p/1000:g} kb',ha='center',va='center',fontsize=7.5,color=SUBTLE)

# Circular collision avoidance: cut at largest label-free gap, then spread nearby angles.
items=[]
for name,typ,s,e,strand in features:
    r=R_FWD if strand=='+' else R_REV
    gene_shape(s,e,r,strand,typ)
    name=name.replace(' ribosomal RNA',' rRNA')
    items.append(((s+e)/2,name,typ,r))
items.sort(); positions=np.array([x[0] for x in items]); gaps=np.diff(np.r_[positions,positions[0]+L]); cut=(int(np.argmax(gaps))+1)%len(items)
items=items[cut:]+items[:cut]; start=items[0][0]; natural=np.array([(x[0]-start)%L for x in items]); placed=natural.copy()
spacing=min(L*4.4/360,L*.90/max(1,len(items)))
for _ in range(100):
    for j in range(1,len(placed)):
        d=spacing-(placed[j]-placed[j-1])
        if d>0: placed[j-1]-=d/2; placed[j]+=d/2
    d=spacing-(placed[0]+L-placed[-1])
    if d>0: placed[0]+=d/2; placed[-1]-=d/2
for (p,name,typ,r),q in zip(items,placed+start):
    a,b,c=xy(p,r+W/2),xy(p,1.13),xy(q,1.25)
    ax.plot(*np.array([a,b,c]).T,c=dark(COLORS[typ]),lw=.85,alpha=.85,zorder=3)
    x,y=xy(q,1.27); angle=90-360*(q%L)/L
    flip=90<angle%360<270
    ax.text(x,y,name,rotation=angle+180 if flip else angle,rotation_mode='anchor',ha='right' if flip else 'left',va='center',fontsize=10.5 if len(items)<=45 else 8.5,color=dark(COLORS[typ]),fontweight='medium',clip_on=False,zorder=5)

ax.text(0,.085,species,ha='center',va='center',fontsize=min(17,245/max(1,len(species))),fontstyle='italic',fontweight='bold',color=TEXT)
ax.text(0,-.01,f'{L:,} bp',ha='center',va='center',fontsize=17,fontweight='bold',color=TEXT)
ax.text(0,-.095,f'GC {mean_gc:.2%}',ha='center',va='center',fontsize=11,color=SUBTLE)

panel=fig.add_axes([.07,.045,.86,.135]); panel.axis('off')
panel.text(0,.96,'Tracks  ·  outside → inside',fontsize=12,fontweight='bold',color=TEXT)
panel.text(0,.72,'1   Forward strand (+)     2   Reverse strand (−)',fontsize=10.5,color=TEXT)
panel.text(0,.51,'3   GC content  ·  deviation from genome mean     4   GC skew  ·  (G−C)/(G+C)',fontsize=10.5,color=TEXT)
handles=[Patch(fc=COLORS[t],label=k) for t,k in [('CDS','Protein-coding'),('tRNA','tRNA'),('rRNA','rRNA'),('D-loop','Control region')]]
handles += [Patch(fc=GRAY,label='GC content'),Patch(fc=POS,label='GC skew +'),Patch(fc=NEG,label='GC skew −')]
panel.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,0),ncol=4,frameon=False,fontsize=9.5,borderaxespad=0,columnspacing=1.4)
fig.text(.5,.026,f'Non-overlapping {args.window} bp windows. Gene arrows indicate transcription orientation; control region has no arrow.',ha='center',fontsize=8.5,color=SUBTLE)
fig.text(.5,.012,f'{source}. Circular representation; physical circularity not independently validated.',ha='center',fontsize=8.5,color=SUBTLE)

# Save files
for ext in ('pdf', 'svg', 'png'):
    out = folder / f'{args.prefix}.{ext}'
    fig.savefig(out, dpi=args.dpi if ext == 'png' else 180, facecolor='white', bbox_inches='tight', pad_inches=0.16)
    print('Saved:', out)
plt.close(fig)
print(f'GC content: {mean_gc:.2%}')
