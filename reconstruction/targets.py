import pandas as pd
from collections import defaultdict
from itertools import combinations
snps=defaultdict(dict)
for line in open('snps'):
 k,x,b,n,m=line.split();snps[int(k)][int(x)]=b
f=pd.read_table('joins.tsv')
sites={};pairs={};targets=set()
for t in f.itertuples():
 z=[]
 for j,(a,b) in enumerate(zip(t.mac,t.mic)):
  x=t.left-50+j if j<50 else t.right+j-50
  l=j<50;d=t.da if l else t.db;y=(t.a if l else t.b)+x*d
  dist=50-j if l else j-49
  if a!=b and ((t.id,x) not in sites or sites[t.id,x][0]>dist):
   sites[t.id,x]=(dist,t.Index,t.s,y,d,a,b,t.kind)
  if x in snps[t.id]:z.append((x,y,d,snps[t.id][x],l,b))
 for (x,y,d,b,l,p),(u,v,e,c,r,q) in combinations(z,2):
  if 10<=u-x<=80:
   pairs[t.id,x,u]=(t.Index,t.s,y,v,d,e,b,c,int(l!=r),p,q)
for (k,x),(_,i,s,y,*_) in sites.items():targets.update([('O',k,x),('Om',s,y)])
for (k,x,u),(i,s,y,v,*_) in pairs.items():targets.update([('O',k,x),('O',k,u),('Om',s,y),('Om',s,v)])
for name,data in [('variants',sites),('pairs',pairs)]:
 with open(name,'w') as out:
  for k,v in data.items():print(*k,*v,file=out)
with open('targets','w') as out:
 for row in sorted(targets):print(*row,file=out)
print(len(sites),len(pairs),len(targets))
