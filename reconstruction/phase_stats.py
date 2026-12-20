import pandas as pd,numpy as np
from scipy.stats import fisher_exact
p=pd.read_csv('linkage.csv')
p=p[(p.M1>=2)&(p.M2>=2)].copy()
p['extra']=p[['M3','M4']].max(axis=1)>=2
p['both']=(p.M3>=2)&(p.M4>=2)
p['depth']=p.M1+p.M2+p.M3+p.M4
p['covered']=(p.G1+p.G2+p.G3+p.G4)>0
p['phased']=((p.G1>0)&(p.G2>0))|((p.G3>0)&(p.G4>0))
p['discordant']=(p.G3+p.G4)>0
p['idx']=p.dist//10*10+np.minimum(p.depth//4,9)
print(p.groupby('across')[['extra','both','covered','phased','discordant','ref_same']].sum())
print(p.groupby('across').agg({'k':'nunique','join':'nunique','dist':'median','depth':'median','x':'count'}))
print(p[p.extra].groupby('across').agg({'k':'nunique','join':'nunique'}))
c=p[p.across==0].groupby('idx').extra.mean()
s=p[(p.across==1)&p.idx.isin(c.index)]
print('matched',len(s),s.extra.sum(),s.idx.map(c).sum())
p.to_csv('testable.csv',index=False)
