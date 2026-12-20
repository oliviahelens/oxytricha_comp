import pandas as pd,numpy as np
j=pd.read_table('joins.tsv');v=pd.read_csv('sources.csv')
j['complex']=j.kind.isin(['reverse','inverted'])
j['simple']=~j.complex
j['near']=0;j['far']=0
for c in ['near','far']:
 j[c]=j.index.map(v[(v.dist>=(1 if c=='near' else 31))&(v.dist<=(10 if c=='near' else 40))].groupby('join').size()).fillna(0)
rng=np.random.default_rng(310)
def test(z):
 a=z.groupby('s')[['complex','simple','x','y']].sum().values
 def ratio(v):
  c,s,x,y=v.T
  return x*s/(y*c)
 b=np.concatenate([ratio(a[rng.integers(len(a),size=(100,len(a)))].sum(1)) for _ in range(30)])
 print(a.sum(0),ratio(a.sum(0)),np.quantile(b,[.025,.975]))
for n in [9999,19,21,25]:
 z=v[v.length<n]
 j['events']=j.index.map(z.groupby('join').size()).fillna(0)
 j['x']=j.events*j.complex;j['y']=j.events*j.simple
 print('site counts',n);test(j)
 j['x']=j.x>0;j['y']=j.y>0
 print('joins');test(j)
 print('near far',sum(z.dist<=10),sum(z.dist.between(31,40)))
