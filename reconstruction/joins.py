"""Link flanking blocks without using the somatic reads to select candidate differences."""
import numpy as np, pandas as pd,itertools,csv,pysam
from Bio.Seq import reverse_complement as rc
m=pysam.FastaFile('O.fa');g=pysam.FastaFile('Om.fa')
mn=m.references;gn=g.references
info=pd.read_csv('O2.struct',index_col=0)
eligible=set(info.index[info.usable & (info.unique>=.65)])
out=open('joins.tsv','w')
print('id s left right a b da db sep kind differences mac mic'.replace(' ','\t'),file=out)
def fetch(o,d,x,n):
 start=o+x*d if d==1 else o-x+25-n
 if start<0:return ''
 a=g.fetch(gn[s-1],start,start+n).upper()
 return a if d==1 else rc(a)
def flush():
 global z
 for (x0,last,d,u),(x1,end,e,v) in zip(z,z[1:]):
  # Somatic coordinate x maps to u + x*d + (24 if d<0).
  sep=(v-u)*d
  if d==e and abs(sep)<15:continue
  if x1-last>120:continue
  lo=last;hi=x1+25
  if hi-lo<26:continue
  left=fetch(u,d,lo,hi-lo);right=fetch(v,e,lo,hi-lo);ref=a[lo:hi]
  if min(len(left),len(right))!=len(ref):continue
  # All minimum mismatch breakpoints consistent with both unique anchors.
  cost=sum(x!=y for x,y in zip(ref,right));costs=[cost]
  for p,l,r in zip(ref,left,right):
   cost+=(p!=l)-(p!=r);costs.append(cost)
  best=min(costs);opts=[i for i,c in enumerate(costs) if c==best]
  l=opts[0];r=opts[-1]
  if best>5 or not 2<=r-l<=20 or left[l:r]!=right[l:r] or ref[l:r]!=left[l:r]:continue
  # Require both exact anchors to lie in the two inferred pieces, allowing shared overlap.
  if r<25 or l>x1-lo:continue
  l+=lo;r+=lo
  if l-x0<50 or end+25-r<50:continue
  mac=a[l-50:l]+a[r:r+50]
  mic=fetch(u,d,l-50,50)+fetch(v,e,r,50)
  if len(mic)!=100 or set(mac+mic)-set('ACGT'):continue
  dif=sum(p!=q for p,q in zip(mac,mic))
  if dif>10:continue
  kind='inverted' if d!=e else 'reverse' if sep<0 else 'long' if sep>250 else 'local'
  print(k,s,l,r,u+24*(d<0),v+24*(e<0),d,e,sep,kind,dif,mac,mic,sep='\t',file=out)
for k,group in itertools.groupby((list(map(int,r.split())) for r in open('blocks')),key=lambda r:r[0]):
 if k not in eligible:continue
 a=m[mn[k-1]].upper();z=[]
 for _,s,x,last,y,d,u,n in group:
  if z and z[-1][2:]==[d,u] and x-z[-1][1]<=90:z[-1][1]=last
  else:z.append([x,last,d,u])
 flush()
out.close()
j=pd.read_table('joins.tsv')
print(j.groupby('kind').differences.agg(['size','mean']),len(j.id.unique()))
for k,df in j.groupby('kind'):
 arr=np.array([[int(x!=y) for x,y in zip(a,b)] for a,b in zip(df.mac,df.mic)])
 print(k,(arr[:,:50][:,::-1]+arr[:,50:]).mean(0).reshape(10,5).mean(1)/2)
