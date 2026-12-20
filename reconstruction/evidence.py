import numpy as np,pandas as pd,os,pysam
from collections import Counter,defaultdict
from Bio.Seq import complement
def obs(names):
 d=defaultdict(dict)
 for name in names.split():
  for line in open(name+'.obs'):
   k,x,q,l,r,b=line.split()
   d[int(k),int(x)][name,q]=(l,r,b)
 return d
mac=obs('578165_1 578165_2')
mic=obs('1013484_1 1013484_2 1013495_1 33790091_1')
def count(a,b=None,d=1,e=1):
 seen={};bad=set()
 for key,(l,r,x) in a.items():
  if b!=None and key not in b:continue
  val=x if d==1 else complement(x)
  if b!=None:val+=b[key][2] if e==1 else complement(b[key][2])
  q=key[1]
  if q in seen and seen[q][1]!=val:bad.add(q)
  else:seen[q]=((key[0],l,r),val)
 h={loc:v for q,(loc,v) in seen.items() if q not in bad}
 return Counter(h.values())
V=pd.read_csv('variants',sep=' ',names='k x dist join s y d mac mic kind'.split())
g=pysam.FastaFile('Om.fa').references;m=pysam.FastaFile('O.fa').references
def evidence(t):
 a=count(mac[t.k,t.x]);b=count(mic[t.s,t.y],d=t.d)
 return [m[t.k-1],g[t.s-1],a[t.mac],a[t.mic],sum(a.values()),b[t.mac],b[t.mic],sum(b.values())]
V['acc scaffold Mmac Mmic Mtotal Gmac Gmic Gtotal'.split()]=[evidence(t) for t in V.itertuples()]
V.to_csv('sites.csv',index=False)
for label,z in [('all',V),('near',V[V.dist<=10]),('reordered',V[V.kind=='reverse']),('inverted',V[V.kind=='inverted'])]:
 a=z[z.Mmac>=3];b=a[a.Gtotal>0];c=b[b.Gmac==0]
 print(label,len(z),len(a),len(b),(b.Gmac>0).sum(),len(c),c.Gmic.max(),(c.Gmic>=5).sum(),(a.Mmic>=2).sum())
print(V[(V.Mmac>=3)&(V.Gmac==0)].sort_values('Gmic',ascending=False).head().to_string(index=False))
P=pd.read_csv('pairs',sep=' ',names='k x u join s y v d e b c across p q'.split())
def phase(t):
 a=count(mac[t.k,t.x],mac[t.k,t.u]);h=count(mic[t.s,t.y],mic[t.s,t.v],t.d,t.e)
 w,x=t.b;y,z=t.c
 r=[w+y,x+z,w+z,x+y]
 if a[r[0]]+a[r[1]]<a[r[2]]+a[r[3]]:r=r[2:]+r[:2]
 return [m[t.k-1],g[t.s-1],t.u-t.x,*r,*[a[i] for i in r],*[h[i] for i in r],int(t.p+t.q in r[:2])]
P['acc scaffold dist h1 h2 h3 h4 M1 M2 M3 M4 G1 G2 G3 G4 ref_same'.split()]=[phase(t) for t in P.itertuples()]
P.to_csv('linkage.csv',index=False)
for n in [1,2,3]:
 a=P[(P.M1>=n)&(P.M2>=n)].copy()
 a['extra']=a.M3+a.M4;a['third']=a.extra>=2;a['four']=(a.M3>=2)&(a.M4>=2);a['mixed']=a.extra>0
 a['support']=a.G1+a.G2;a['alt']=a.G3+a.G4;a['covered']=(a.support+a.alt)>0
 a['phased']=((a.G1>0)&(a.G2>0))|((a.G3>0)&(a.G4>0))
 a['switch']=(a.G3>0)&(a.G4>0)
 print(n,a.groupby('across')[['mixed','third','four','covered','phased','switch','support','alt','ref_same']].sum(),a.groupby('across').size())
 if n==2:print(a[a.third].head(6).to_string(index=False))
