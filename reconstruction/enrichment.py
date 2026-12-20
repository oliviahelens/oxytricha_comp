import pandas as pd,numpy as np
from scipy.stats import fisher_exact
j=pd.read_table('joins.tsv')
a=np.array([[int(p!=q) for p,q in zip(r.mac,r.mic)] for r in j.itertuples()])
a=a[:,:50][:,::-1]+a[:,50:]
j['near']=a[:,:10].sum(1);j['far']=a[:,30:40].sum(1)
j['complex']=j.kind.isin(['inverted','reverse'])
j['any']=j.differences.gt(0).astype(int)
j['ptr']=j.right-j.left
rng=np.random.default_rng(20261219)
def ratio(d,cn,cd,bn,bd,name):
 z=d.groupby('s')[[cn,cd,bn,bd]].sum().values
 def calc(x):
  p,q,r,s=x.T
  return (p/q)/(r/s)
 b=np.concatenate([calc(z[rng.integers(len(z),size=(100,len(z)))].sum(1)) for _ in range(50)])
 print(name,z.sum(0),calc(z.sum(0)),np.quantile(b,[.025,.975]))
j['unit']=1;j['unit2']=1
ratio(j,'near','unit','far','unit2','distance')
for col in ['differences','any']:
 for name,d in [('all',j),('same contig',j[j.groupby('id').complex.transform('nunique')==2]),('same contig long',j[j.groupby('id').complex.transform('nunique')==2].query('kind!="local"'))]:
  d=d.copy();d['x']=d.complex*d[col];d['y']=(~d.complex)*d[col];d['simple']=~d.complex
  ratio(d,'x','complex','y','simple',col+' '+name)
print(j.groupby('kind')[['any','differences','near','far','ptr']].sum())
print(j.groupby('kind')[['any','differences','near','far','ptr']].mean())
