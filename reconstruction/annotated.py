import sys,numpy as np,pandas as pd
from collections import defaultdict
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.Seq import Seq
from Bio import Align
import pysam
genome=pysam.FastaFile('O.fa')
proteins=dict(SimpleFastaParser(open('O.faa')))
cds=defaultdict(lambda:defaultdict(list))
for r in open(sys.argv[1]):
 p=r.rstrip().split('\t')
 if len(p)==9 and p[2]=='CDS':cds[p[0]][p[8].split(';')[0]].append((int(p[3])-1,int(p[4]),p[6],int(p[7])))
def hit(t):
 query=proteins[t.O]
 if not isinstance(t.O2_acc,str):return 0
 for gene in cds[t.O2_acc].values():
  gene=sorted(gene);s=''.join(genome.fetch(t.O2_acc,l,r) for l,r,d,f in gene)
  rev=gene[0][2]=='-'
  a=(Seq(s).reverse_complement() if rev else Seq(s))[gene[-1 if rev else 0][3]:]
  p=str(a[:len(a)//3*3].translate(table=6))
  if query[len(query)//10:len(query)*9//10] in p:return 1
 return 0
x=pd.read_csv('orthologs.csv')
x=x[(x.O2_usable==True)&(x.T2_usable==True)].copy()
p=pd.read_table('OT.tsv',names=['O','T','pid','l','ql','sl','score'])
x=x.merge(p,on=['O','T']).drop_duplicates('O')
x['validated']=[hit(t) for t in x.itertuples()]
x['both']=(x.O2_cross>0)&(x.T2_cross>0)
x['either']=(x.O2_cross>0)|(x.T2_cross>0)
x['coverage']=x.aa/x[['ql','sl']].max(axis=1)
x.to_csv('checked.csv',index=False)
for a in [x,x[x.validated==1],x[(x.validated==1)&(x.coverage>=.7)],x[(x.validated==1)&(x.coverage>=.7)&(x.ratio<.9)]]:
 print(a[a.both==a.either].groupby('both').identity.agg(['size','mean','median']))
