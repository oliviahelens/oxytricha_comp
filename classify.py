"""Call structural proxies before using RNA counts."""
import numpy as np
import pandas as pd
df=pd.read_table('info.tsv',names=['id','accession','contig','length','gc_n','caps'],index_col=0)
assert len(df)==22363
df=df[(df.caps==1)&(df.length<5000)].copy()
df['gc']=df.gc_n/df.length
h=pd.read_table('hits.tsv',names=['id','x','scaf','y','strand'],dtype='int32')
h=h[h.id.isin(df.index)].sort_values(['id','x'])
df['unique_fraction']=h.groupby('id').size()/((df.length-25)//12+1)
h=h[h.scaf>0].copy()
# Combine consecutive anchors along exactly the same diagonal.
h['offset']=h.y-h.strand*h.x
h['block']=((h.x.diff()!=12)|h[['id','scaf','strand','offset']].diff().ne(0).any(axis=1)).cumsum()
b=h.groupby('block').agg(id=('id','first'),scaf=('scaf','first'),x=('x','first'),y=('y','first'),strand=('strand','first'),n=('x','size'))
def classify(b):
    rows=[]
    for k,g in b.groupby('id'):
        s=g.groupby('scaf').n.sum()
        top=s.idxmax()
        a=g[g.scaf==top]
        mass=a.n.sum()
        span=a.x.iloc[-1]+12*(a.n.iloc[-1]-1)+25-a.x.iloc[0]
        length=df.at[k,'length']
        if mass<12 or mass<s.sum()*.9 or span<.65*length or mass*12<.25*length:continue
        flip=a.strand.nunique()>1
        reverse=(a.y.diff()*a.strand < -50).any()
        category='mixed_strand' if flip else ('reordered' if reverse else 'collinear')
        rows.append((k,top,category,len(a),mass*12/length,span/length))
    return pd.DataFrame(rows,columns=['id','scaffold','class','blocks','support','span']).set_index('id')
d=df.join(classify(b[b.n>=3]),how='inner')
d['strict']=classify(b[b.n>=5])['class']
d.to_csv('structure.csv',float_format='%.7g')
print(len(df),d['class'].value_counts(),pd.crosstab(d['class'],d.strict))
