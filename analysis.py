"""Exploratory chromosome-level associations with scaffold-clustered intervals."""
import numpy as np
import pandas as pd
hours=[0,6,12,18,36,60]
d=pd.read_csv('structure.csv',index_col=0)
r=pd.read_table('reads.tsv',names=['id','t','j','dir','pos'])
assert r.groupby('t').j.nunique().eq(r.groupby('t').size()).all()
def counts(r):
    a=r.groupby(['id','t']).size().unstack().reindex(d.index).fillna(0).astype(int)
    a.columns=hours
    return a
u=r.drop_duplicates(['id','t','dir','pos'])
a=counts(u)
raw=counts(r)
d['complex']=(d['class']!='collinear').astype(int)
d['breadth']=(a>=2).sum(axis=1)
d['total']=a.sum(axis=1)
d['any']=(d.total>=2).astype(int)
d['all']=(d.breadth==6).astype(int)
d['single']=(d.breadth==1).astype(int)
def rare(a,k):
    # Expected number of occupied stages in k distinct placements without replacement.
    n=a.sum(axis=1)
    empty=np.ones(a.shape)
    for i in range(k):
        empty*=np.maximum(n.values[:,None]-a.values-i,0)/np.maximum(n.values[:,None]-i,1)
    return pd.Series((1-empty).sum(axis=1),index=a.index).where(n>=k)
for k in (4,8,16):d['rare'+str(k)]=rare(a,k)
d['raw_breadth']=(raw>=2).sum(axis=1)
for i,part in enumerate([r[r.j<150000],r[r.j>=150000]]):
    d['half'+str(i)]=(counts(part.drop_duplicates(['id','t','dir','pos']))>=2).sum(axis=1)
balanced=r.groupby('t').sample(n=r.groupby('t').size().min(),random_state=13)
d['balanced']=(counts(balanced.drop_duplicates(['id','t','dir','pos']))>=2).sum(axis=1)
rows=[]
def model(label,y,f,extra=False):
    f=f.dropna(subset=[y])
    t=f.complex
    features=[np.ones(len(t)),t]
    for v in [np.log(f.length),f.gc,f.unique_fraction,f.support,f.span]+([np.log(f.blocks)] if extra else []):
        z=(v-v.mean())/v.std()
        features.extend([z,z*z])
    X=np.column_stack(features)
    assert np.linalg.matrix_rank(X)==X.shape[1]
    inv=np.linalg.inv(X.T@X)
    b=inv@X.T@f[y].values
    scores=pd.DataFrame(X*(f[y].values-X@b)[:,None]).groupby(f.scaffold.values).sum().values
    se=np.sqrt((inv@scores.T@scores@inv)[1,1])
    rows.append([label,y,t.sum(),len(t)-t.sum(),len(scores),f[y][t==1].mean(),f[y][t==0].mean(),b[1],b[1]-1.96*se,b[1]+1.96*se])
for y in ['breadth','any','all','single','rare4','rare8','rare16','raw_breadth','balanced','half0','half1']:
    model('main',y,d)
for y in ['breadth','rare8']:
    model('strict',y,d[d.strict==d['class']])
    model('block_adjusted',y,d,True)
    for label in ['mixed_strand','reordered']:
        model(label,y,d[d['class'].isin([label,'collinear'])])
for h in hours:
    d['seen'+str(h)]=(a[h]>=2).astype(int)
    model('stage', 'seen'+str(h),d)
res=pd.DataFrame(rows,columns='model outcome complex_n linear_n scaffolds complex_mean linear_mean adjusted lo95 hi95'.split())
res.to_csv('effects.csv',index=False,float_format='%.6f')
print(res.round(4).to_string(index=False))
summary=pd.DataFrame({'hours':hours,'aligned':r.groupby('t').size().values,'distinct':u.groupby('t').size().values,'eligible_distinct':a.sum().values,'detected':(a>=2).sum().values})
summary.to_csv('stages.csv',index=False)
print(summary, d.groupby('class').agg({'length':'median','total':'median','blocks':'median','breadth':'mean'}))
table=d.join(a.add_prefix('h')).join(raw.add_prefix('raw_h'))
table.to_csv('chromosomes.csv',float_format='%.6g')
# Stable structural calls, at least two placements at all stages, ranked by weakest stage.
short=table[(d.complex==1)&(d.strict==d['class'])&(d.breadth==6)].copy()
short['minimum']=a.min(axis=1)
short.sort_values(['minimum','total'],ascending=False).head(20)[['accession','contig','class','length','blocks','support']+['h'+str(h) for h in hours]].to_csv('candidates.csv',index=False,float_format='%.4f')
print(len(short))
