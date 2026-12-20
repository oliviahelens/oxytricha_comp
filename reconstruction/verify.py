import pandas as pd,pysam,sys,subprocess
from Bio.Seq import reverse_complement as rc
a=pd.read_csv('tracts.csv')
m=pysam.FastaFile('O.fa');g=pysam.FastaFile('Om.fa')
with open('queries','w') as out:
 for t in a.itertuples():
  seq=m[t.acc];s=g[t.scaffold]
  p,q=sorted([t.alt_first,t.alt_last])
  def get(seq,l,h):return seq[l-10:h+10].upper() if l>=10 and h+10<=len(seq) else 'N'*1000
  print(t.Index,get(seq,t.start,t.stop),get(s,p,q+1),file=out)
