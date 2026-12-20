import pandas as pd, numpy as np,pysam
from Bio.Seq import reverse_complement as rc
from functools import lru_cache
m=pysam.FastaFile('O.fa');g=pysam.FastaFile('Om.fa')
@lru_cache(maxsize=30)
def germ(k):
 s=g[k].upper();return s,rc(s)
def best(t):
 seq=m[t.acc].upper()
 x=t.x
 def run(base):
  a=seq[:x]+base+seq[x+1:]
  longest=(0,-1,-1,0,0)
  for direction,s in zip([1,-1],germ(t.scaffold)):
   for i in range(max(0,x-14),min(x+1,len(a)-14)):
    motif=a[i:i+15]
    j=s.find(motif)
    while j>=0:
     l=i;r=i+15
     while l and j+l-i>0 and a[l-1]==s[j+l-i-1]:l-=1
     while r<len(a) and j+r-i<len(s) and a[r]==s[j+r-i]:r+=1
     y=j+x-i if direction==1 else len(s)-1-(j+x-i)
     longest=max(longest,(r-l,l,r,y,direction))
     j=s.find(motif,j+1)
  return longest
 controls=[run(b)[0] for b in sorted(set('ACGT')-{t.mac,t.mic})]
 return (*run(t.mac),*controls)
v=pd.read_csv('sites.csv')
v['length start stop alt_y strand ctl1 ctl2'.split()]=[best(t) for t in v.itertuples()]
v.to_csv('sources.csv',index=False)
v['complex']=v.kind.isin(['reverse','inverted'])
for n in (15,19,21,25,30):
 print('minimum',n)
 for k,z in v.groupby('complex'):
  a=z[z.length>=n];b=z[(z.Mmac>=3)&(z.Gtotal>0)&(z.Gmac==0)]
  print(k,len(a),len(z),a['join'].nunique(),(z.ctl1>=n).sum()+(z.ctl2>=n).sum(),len(b),(b.length>=n).sum())
print(v[v.k==17759].iloc[0])
print(v[(v.Mmac>=3)&(v.Gmac==0)&(v.length<19)].nlargest(4,'Gmic').to_string(index=False))
