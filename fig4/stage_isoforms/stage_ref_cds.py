
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from collections import defaultdict
import re
import pysam
fa=pysam.FastaFile(f'{_FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa')
want={'ENST00000550697','ENST00000547649','ENST00000233596','ENST00000395479','ENST00000333511','ENST00000353555','ENST00000334239','ENST00000446361','ENST00000396204','ENST00000376896','ENST00000681519','ENST00000367397','ENST00000538660'}
db=defaultdict(list)
names={}
for p in ['work/stage_structures_gencode.gtf','work/stage_more_gencode.gtf']:
 for line in open(p):
  ch,s,f,a,b,sc,ss,ph,tail=line.rstrip().split('\t')
  ids=dict(re.findall(r'(\w+) "([^"]+)"',tail))
  k=ids['transcript_id'].split('.')[0]
  if k not in want: continue
  names[k]=ids['transcript_name']
  if f=='CDS': db[k].append((ch,int(a),int(b),ss))
from itertools import product
trans=dict(zip((''.join(cs) for cs in product('TCAG', repeat=3)), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
for k in sorted(db,key=names.get):
 ds=sorted(set(db[k])); st=ds[0][-1]
 x=''.join(fa.fetch(c,a-1,b).upper() for c,a,b,_ in ds)
 if st=='-': x=x.translate(str.maketrans('ACGT','TGCA'))[::-1]
 assert len(x)%3==0
 aa=''.join(trans.get(x[i:i+3],'X') for i in range(0,len(x),3))
 print(names[k],k,len(aa),aa[:26],aa[-25:], re.findall(r'VQIIN\w{22,26}',aa))
