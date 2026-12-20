import pandas as pd
from collections import Counter,defaultdict
from evidence import obs,count
b=obs('578166_1')
calls=defaultdict(Counter)
for line in open('5003590_1.obs'):
 k,x,r,l,d,a=line.split()
 calls[int(k),int(x),r][a]+=1
pb=defaultdict(dict)
for (k,x,r),c in calls.items():
 a,n=c.most_common(1)[0]
 if n>=3 and n>=.8*sum(c.values()):pb[k,x][('pb',r)]=(r,0,a)
v=pd.read_csv('positions.csv')
for i,t in enumerate(v.itertuples()):
 for tag,q in [('rep',b),('pb',pb)]:
  h=count(q[t.k,t.x])
  v.loc[i,tag+'_M']=h[t.mac];v.loc[i,tag+'_G']=h[t.mic]
w=v[(v.Mmac>=3)&(v.specific_G>0)&(v.specific_M==0)&(v.length<19)]
print('replication',len(w),sum(w.rep_M+w.pb_M>0),sum(w.rep_G+w.pb_G>0))
print(w[(w.rep_M+w.pb_M>0)&(w.rep_G+w.pb_G+w.Mmic==0)&(w.RNA_M>0)][['acc','x','dist','Mmac','specific_G','RNA_M','rep_M','pb_M']])
v.to_csv('variants.csv',index=False)
p=pd.read_csv('phase.csv')
for i,t in enumerate(p.itertuples()):
 for tag,q in [('rep',b),('pb',pb)]:
  h=count(q[t.k,t.x],q[t.k,t.u])
  for j,a in enumerate([t.h1,t.h2,t.h3,t.h4]):p.loc[i,tag+str(j+1)]=h[a]
print(p[(p.across==1)&(p.extra|p.Sother)][['acc','x','u','rep1','rep2','rep3','rep4','pb1','pb2','pb3','pb4']])
p.to_csv('markers.csv',index=False)
