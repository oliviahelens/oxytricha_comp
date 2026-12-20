import pandas as pd
v=pd.read_csv('variants.csv')
g=pd.read_csv('genome.csv')
v['other_scaffold']=v.index.isin(g[g.genome=='Om'].row)
v['MAC_unique']=g[g.genome=='O'].groupby('row').size()==1
f=v[(v.Mmac>=3)&(v.specific_G>0)&(v.specific_M==0)&(v.length<19)&~v.other_scaffold&v.MAC_unique]
a=f[(f.rep_M+f.pb_M>0)&(f.rep_G+f.pb_G+f.Mmic==0)&(f.RNA_M>0)]
print('genome-wide filter',len(f),'maximum MIC count',f.specific_G.max(),'RNA hits',sum(f.RNA_M>0))
print(a[['acc','x','Mmac','specific_G','rep_M','pb_M','RNA_M']])
print(f.specific_G.value_counts())
f.to_csv('shortlist.csv',index=False)
p=pd.read_csv('markers.csv')
assert (len(v),len(p),len(p[p.across==1]))==(1208,899,313)
assert (v.length>=19).sum()==122
assert ((p.across==1)&p.Sphase).sum()==0
assert len(pd.read_csv('comparison.csv'))==1874
