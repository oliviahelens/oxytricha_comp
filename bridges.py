"""Require an exact full read spanning two noncollinear unique 25-mers."""
import pandas as pd
from collections import defaultdict
c=pd.read_csv('candidates.csv')
ids={int(x.split('.')[0][-6:]):x for x in c.accession}
seq={}
with open('000295675.1.fa') as f:
    for l in f:
        if l.startswith('>'):
            i=int(l.split('.')[0][-6:])
            if i in ids:
                assert l[1:].split()[0]==ids[i]
                seq[i]=''
        elif i in ids:seq[i]+=l.strip().upper()
h=pd.read_table('hits.tsv',names=['id','x','s','y','d'],dtype='int32')
h=h[h.id.isin(ids)&(h.s>0)].sort_values(['id','x'])
h['offset']=h.y-h.x*h.d
h['block']=((h.x.diff()!=12)|h[['id','s','d','offset']].diff().ne(0).any(axis=1)).cumsum()
h=h[h.groupby('block').x.transform('size')>=3]
scaf=pd.read_csv('structure.csv',index_col=0).scaffold
edges=defaultdict(list)
for i,g in h.groupby('id'):
    blocks=[a for _,a in g[g.s==scaf[i]].groupby('block')]
    for a,b in zip(blocks,blocks[1:]):
        p,q=a.iloc[-1],b.iloc[0]
        if p.d!=q.d or (q.y-a.iloc[0].y)*q.d < -50:
            edges[i].append((int(p.x),int(q.x)))
r=pd.read_table('reads.tsv',names=['id','t','j','dir','pos'])
r=r[r.id.isin(ids)]
counts=defaultdict(set)
comp=str.maketrans('ACGT','TGCA')
for t,hour in enumerate([0,6,12,18,36,60],1):
    with open(f'{t}.txt') as f: reads=f.read().splitlines()
    for i,_,j,d,x in r[r.t==t].itertuples(index=False,name=None):
        read=reads[j]
        if d==-1:
            read=read.translate(comp)[::-1]
            x=x+25-len(read)
        if x<0 or read!=seq[i][x:x+len(read)]:continue
        for p,q in edges[i]:
            if x<=p and x+len(read)>=q+25:
                counts[i,p,q,hour].add((x,d))
rows=[]
for i in ids:
    for p,q in edges[i]:
        rows.append([ids[i],p,q]+[len(counts[i,p,q,h]) for h in [0,6,12,18,36,60]])
a=pd.DataFrame(rows,columns='accession left_anchor right_anchor h0 h6 h12 h18 h36 h60'.split())
a.to_csv('bridges.csv',index=False)
print(a.to_string(index=False))
