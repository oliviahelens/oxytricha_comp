import pandas as pd,numpy as np
d=pd.read_csv('tracts.csv')
for k in 'MG':d[k]=np.loadtxt(k+'.spans',dtype=int)
d.to_csv('span_counts.csv',index=False)
print('bridges',d[d.bridge].groupby([d.M>0,d.G>0]).differences.agg(['size','sum']))
print(d[d.bridge & (d.M>0)&(d.G>0)][['acc','length','differences','M','G']])
print(d[d.k==17759])
v=pd.read_csv('sources.csv')
a=np.loadtxt('rna.txt',dtype=int)
v['RNA_M']=a[:,::2].sum(1);v['RNA_G']=a[:,1::2].sum(1)
v['complex']=v.kind.isin(['inverted','reverse'])
for n in [19,21,25]:
 print(n,v[v.length<n].groupby('complex').size())
z=v[v.Mmac>=3];b=z[z.Gtotal>0];c=b[b.Gmac==0];w=c[c.length<19]
for t in [z,b,c,w]:
 print(len(t),'near',sum(t.dist<=10),'RNA',sum(t.RNA_M>0),'Gmax',t.Gmic.max(),'G3',sum(t.Gmic>=3))
print(w[(w.RNA_M>0)&(w.Gmic>=2)].head(3).to_string(index=False))
v.to_csv('screen.csv',index=False)
