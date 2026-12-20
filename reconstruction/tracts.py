import pandas as pd,pysam,sys
from Bio.Seq import complement,reverse_complement as rc
v=pd.read_csv('sources.csv')
m=pysam.FastaFile('O.fa');g=pysam.FastaFile('Om.fa')
rows=[]
for (k,start,stop),z in v[v.length>=19].groupby(['k','start','stop']):
 t=z.iloc[0];a=m[t.acc].upper();s=g[t.scaffold].upper()
 def agrees(i):
  j=t.y+t.d*(i-t.x)
  return 0<=i<len(a) and 0<=j<len(s) and a[i]==(s[j] if t.d==1 else complement(s[j]))
 l=start;r=stop
 while agrees(l):l+=1
 while agrees(r-1):r-=1
 ll=start;rr=stop
 while agrees(ll-1):ll-=1
 while agrees(rr):rr+=1
 y=t.alt_y+t.strand*(start-t.x);w=y+(stop-start-1)*t.strand
 assert a[start:stop]==(s[y:w+1] if y<=w else rc(s[w:y+1]))
 rows.append((k,t.acc,t.scaffold,start,stop,y,w,stop-start,len(z),l-start,stop-r,start-ll,rr-stop,t.kind,abs(t.y-t.alt_y),a[start:stop]))
d=pd.DataFrame(rows,columns='k acc scaffold start stop alt_first alt_last length differences ptrL ptrR flankL flankR kind displacement tract'.split())
d['bridge']=(d.ptrL>=2)&(d.ptrR>=2)&(d.flankL>=10)&(d.flankR>=10)
d.to_csv('tracts.csv',index=False)
print(len(d),d.bridge.sum(),d[d.bridge].differences.sum())
print(d[d.bridge].sort_values('differences',ascending=False).head(5).to_string(index=False))
print(d[d.k==17759].to_string(index=False))
with open('motifs','w') as out:
 for i,t in v.iterrows():
  a=m.fetch(t.acc,t.x-15,t.x+16).upper()
  print(i,a,a[:15]+t.mic+a[16:],file=out)
