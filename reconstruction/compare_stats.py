import numpy as np,pandas as pd
from scipy.stats import t
x=pd.read_csv('orthologs.csv')
def cluster(a,y,ids):
 X=np.array(a,dtype=float).T
 b=np.linalg.lstsq(X,y,rcond=None)[0]
 groups=pd.DataFrame(X*(y-X@b)[:,None]).groupby(np.asarray(ids)).sum().values
 h=groups@np.linalg.pinv(X.T@X)
 return np.round([b[0],* (b[0]+np.array([-1,1])*1.96*np.linalg.norm(h[:,0]))],3)
for m in [2,4]:
 o,tg='O'+str(m)+'_','T'+str(m)+'_'
 f=x[(x[o+'usable']==True)&(x[tg+'usable']==True)].copy()
 f['both']=(f[o+'cross']>0)&(f[tg+'cross']>0)
 f['either']=(f[o+'cross']>0)|(f[tg+'cross']>0)
 g=f[f.aligned>=80].copy()
 for v in ['gap','cross']:
  delta=g[o+v]-g[tg+v] if v=='gap' else (g[o+v]>0).astype(int)-(g[tg+v]>0).astype(int)
  z=(100*(g.T_matches_E-g.O_matches_E)/g.aligned*np.sign(delta))[delta!=0]
  print(m,v,len(z),z.mean(),t.interval(.95,len(z)-1,loc=z.mean(),scale=z.sem()))
 for a in [f,f[f.ratio<.9]]:
  a=a[a.both==a.either]
  x1=[a.both,np.ones(len(a))]
  x2=[np.log(a.aa)]+[np.log(a[p+'length']) for p in (o,tg)]+[a[p+v] for p in (o,tg) for v in ['support','unique','span']]
  print(m,len(a),a.both.sum(),cluster(x1,a.identity.values,a[o+'s']),cluster(x1+x2+[v**2 for v in x2],a.identity.values,a[o+'s']))
 if m==2:f.iloc[:,:].to_csv('comparison.csv',columns=['O2_acc','T2_acc','E2_acc','identity','aa','aligned','O_matches_E','T_matches_E','O2_gap','T2_gap','O2_cross','T2_cross'],index=False)
