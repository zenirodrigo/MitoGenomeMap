"""Generate a deterministic artificial dataset. No biological sequence or sample data."""
from pathlib import Path
import random, csv
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation
folder = Path(__file__).resolve().parent
rng=random.Random(31)
length=16500
seq=''.join(rng.choices('ACGT', weights=(31,26,17,26), k=length))
rec=SeqRecord(Seq(seq),id='synthetic_demo',name='synthetic_demo',description='Artificial visualization example, not a biological mitogenome')
rec.annotations={'molecule_type':'DNA','organism':'Synthetic example'}
cds=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB']
trna=list('FVLIQMWANCYSDKGRHSLTEP')
assert len(trna)==22
items=[('12S rRNA','rRNA',880,1),('16S rRNA','rRNA',1480,1)]
for i,g in enumerate(cds):
    items.append((g,'CDS',900 if g!='ATP8' else 160,-1 if g=='ND6' else 1))
    for j in range(2 if i<9 else 1):
        k=sum(t[1]=='tRNA' for t in items)
        items.append(('tRNA-'+trna[k],'tRNA',70,-1 if k in {3,5,8,9,11,14,18,21} else 1))
items.append(('Control region','D-loop',1000,1))
assert sum(t[2]+8 for t in items)<=length
rows=[]; start=0
for name,typ,n,strand in items:
    end=start+n
    rec.features.append(SeqFeature(SimpleLocation(start,end,strand=strand),type=typ,qualifiers={'label':[name]}))
    rows.append([name,typ,start+1,end,'+' if strand==1 else '-']); start=end+8
SeqIO.write(rec,folder/'synthetic.gb','genbank'); SeqIO.write(rec,folder/'synthetic.fasta','fasta')
with (folder/'synthetic.tsv').open('w',newline='') as h:
    w=csv.writer(h,delimiter='\t'); w.writerow(['name','type','start','end','strand']); w.writerows(rows)
