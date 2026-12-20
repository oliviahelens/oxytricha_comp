"""Independent exact lookup in disjoint parts of the same six libraries."""
from collections import defaultdict
import pandas as pd
edges=pd.read_csv('bridges.csv')
seq={}
with open('000295675.1.fa') as f:
    for line in f:
        if line.startswith('>'):
            k=line[1:].split()[0]
            seq[k]=''
        else:seq[k]+=line.strip().upper()
exons=defaultdict(list)
with open('genes.gff') as f:
    for line in f:
        fields=line.strip().split('\t')
        if len(fields)>5 and fields[2]=='exon':
            exons[fields[0]].append((int(fields[3])-1,int(fields[4])))
lookup=defaultdict(list)
trans=str.maketrans('ATGC','TACG')
rows=[]
for k,p,q in edges.iloc[:,:3].itertuples(index=False,name=None):
    if q+25-p>101:continue
    exon=any(a<=p and b>=q+25 for a,b in exons[k])
    rows.append((k,p,q,exon))
    for x in range(max(0,q+25-101),min(p+1,len(seq[k])-100)):
        word=seq[k][x:x+101]
        if set(word)-set('ACGT'):continue
        for strand,w in enumerate((word,word.translate(trans)[::-1])):
            lookup[w].append((k,p,x,strand))
out=[]
for t,hour in enumerate([0,6,12,18,36,60],1):
    for name,path,n in [('initial',f'{t}.txt',300000),('holdout',f'v{t}.txt',140000)]:
        counts=defaultdict(set)
        with open(path) as f:
            for _ in range(n):
                w=next(f).strip()
                assert len(w)==101
                for k,p,x,s in lookup.get(w,[]):counts[k,p].add((x,s))
        for k,p,q,e in rows:out.append((k,p,q,e,hour,name,len(counts[k,p])))
df=pd.DataFrame(out,columns='accession left right within_exon hour subset starts'.split())
tab=df.pivot(index=['accession','left','right','within_exon'],columns=['subset','hour'],values='starts')
tab.columns=[f'{n}_{h}' for n,h in tab.columns]
tab.to_csv('validation.csv')
print(tab.to_string())
# Nonexonic support in the same exact-match lookup. Use only MAC-unique
# 25-mer anchors, with at least 25 bases outside every annotated exon.
import numpy as np
c=pd.read_csv('candidates.csv').accession.tolist()
anchors=defaultdict(set)
with open('hits.tsv') as f:
    targets={int(k.split('.')[0][-6:]):k for k in c}
    for line in f:
        i,x,*_=map(int,line.split())
        if i in targets:anchors[targets[i]].add(x)
lookup.clear()
for k in c:
    mask=np.ones(len(seq[k]),dtype=int)
    for a,b in exons[k]:mask[a:b]=0
    if not exons[k]:continue
    for x in range(len(mask)-100):
        if mask[x:x+101].sum()<25:continue
        if not any(i in anchors[k] for i in range(x,x+77)):continue
        w=seq[k][x:x+101]
        if set(w)-set('ACGT'):continue
        for s,word in enumerate((w,w.translate(trans)[::-1])):
            lookup[word].append((k,x,s))
result=[]
for t,hour in enumerate([0,6,12,18,36,60],1):
    for label in ('','v'):
        counts=defaultdict(set)
        with open(f'{label}{t}.txt') as f:
            for line in f:
                for k,x,s in lookup.get(line.strip(),[]): counts[k].add((x,s))
        for k in c:
            result.append([k,('holdout' if label else 'initial')+f'_{hour}',len(counts[k]) if exons[k] else None])
p=pd.DataFrame(result,columns=['accession','sample','starts'])
p=p.pivot(index='accession',columns='sample',values='starts').reindex(columns=tab.columns)
print(p)
p.to_csv('nonexonic.csv')
