"""Ask if a read pair links a rearrangement to bases outside annotated exons."""
from validate import seq, c, mask, exons, anchors, trans, edges, np, pd, defaultdict
index=defaultdict(list)
for k in c:
    mask=np.ones(len(seq[k]),dtype=int)
    for a,b in exons[k]:mask[a:b]=0
    if not exons[k]:continue
    e=edges[edges.accession==k]
    for x in range(len(mask)-100):
        if not any(i in anchors[k] for i in range(x,x+77)):continue
        w=seq[k][x:x+101]
        if set(w)-set('ACGT'):continue
        spans=tuple(int(p) for p,q in zip(e.left_anchor,e.right_anchor) if x<=p and q+25<=x+101)
        for s,word in enumerate((w,w.translate(trans)[::-1])):
            index[word].append((k,x,s,spans,int(mask[x:x+101].sum())))
pairs=set()
for t,hour in enumerate([0,6,12,18,36,60],1):
    with open('limited3.txt' if t==3 else f'm{t}.txt') as f:
        for label in ('','v'):
            with open(f'{label}{t}.txt') as r1:
                for j,line in enumerate(r1):
                    if t==3 and (label or j>=25000):break
                    r2=next(f).strip()
                    assert len(r2)==101
                    left=index.get(line.strip(),[])
                    if len(left)!=1:continue
                    right=index.get(r2,[])
                    if len(right)!=1:continue
                    (k,x,s,a,n),(l,y,z,b,m)=sorted([left[0],right[0]],key=lambda v:v[2])
                    if k!=l or s==z or not 0<=y-x<=899:continue
                    for p in set(a+b):
                        pairs.add((k,p,hour,'holdout' if label else 'initial',x,y,max(n,m)))
table=pd.DataFrame(sorted(pairs),columns='accession anchor hour sample start end_read_start max_outside'.split())
table.to_csv('fragments.csv',index=False)
print(table.groupby(['accession','anchor']).max_outside.agg(['size','max']))
print(table[table.max_outside>=25].to_string(index=False)[:1800])
