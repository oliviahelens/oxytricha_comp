import pandas as pd,numpy as np,pysam
from collections import Counter,defaultdict
from Bio.Seq import complement
from evidence import obs,count
names='1013484_1 1013484_2 1013495_1 1013495_2 33790091_1'
d=obs(names)
keep=set()
for name in names.split():
 lengths={q:int(x) for q,x,r in (s.split() for s in open(name+'.comp'))}
 for r in pysam.AlignmentFile(name+'.bam'):
  if r.query_alignment_length-lengths.get(r.query_name,0)>=max(15,.10*r.query_length):
   keep.add((name,r.query_name))
strong={key:{r:z for r,z in h.items() if r in keep} for key,h in d.items()}
v=pd.read_csv('screen.csv')
for i,t in enumerate(v.itertuples()):
 c=count(strong.get((t.s,t.y),{}),d=t.d)
 v.loc[i,'specific_M']=c[t.mac];v.loc[i,'specific_G']=c[t.mic]
a=v[(v.Mmac>=3)&(v.specific_M+v.specific_G>0)]
b=a[(a.specific_M==0)&(a.length<19)]
print('specific',len(a),sum(a.specific_M>0),len(b),b.specific_G.max(),sum(b.RNA_M>0),sum(b.dist<=10))
print('example',v[v.k==17759].specific_M.sum())
p=pd.read_csv('testable.csv')
for i,t in enumerate(p.itertuples()):
 c=count(strong.get((t.s,t.y),{}),strong.get((t.s,t.v),{}),t.d,t.e)
 for j,h in enumerate([t.h1,t.h2,t.h3,t.h4]):p.loc[i,'S'+str(j+1)]=c[h]
p['Sany']=p.S1+p.S2+p.S3+p.S4>0
p['Sphase']=((p.S1>0)&(p.S2>0))|((p.S3>0)&(p.S4>0))
p['Sother']=(p.S3+p.S4)>0
print(p.groupby('across')[['Sany','Sphase','Sother']].sum())
print(p[p.Sother & (p.across==1)][['acc','x','u','M1','M2','S1','S2','S3','S4']])
p.to_csv('phase.csv',index=False)
v.to_csv('positions.csv',index=False)
