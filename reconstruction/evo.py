import pandas as pd,numpy as np,sys
from scipy import stats
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio import Align
def hits(pair):
 f=pd.read_table(pair+'.tsv',names=['q','s','pid','l','ql','sl','score'])
 f['ratio']=f.groupby('q').score.shift(-1).fillna(0)/f.score
 return f.drop_duplicates('q').set_index('q')
h={p:hits(p) for p in 'OT TO TE ET OE EO'.split()}
seq={k:s for x in 'OTE' for k,s in SimpleFastaParser(open(x+'.faa'))}
dd={p:r.to_dict('index') for p,r in h.items()}
def pairs(a,b):
 q=dd[a[0]+b].get(a)
 if q:
  s=q['s'];r=dd[b+a[0]].get(s)
  if r and r['s']==a and q['l']>=80 and q['pid']>=30:return s
def annotate(x):
 for sp in 'OTE':
  for m in [2,4]:
   f=pd.read_csv(sp+str(m)+'.struct',index_col='id')
   f.index=sp+f.index.astype(str)
   x=x.join(f[['acc','usable','cross','gap','length','support','unique','span','caps','s']].add_prefix(sp+str(m)+'_'),on=sp)
 return x
al=Align.PairwiseAligner(mode='local')
from Bio.Align import substitution_matrices
al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
def pos(q,s):
 a=al.align(seq[q],seq[s])[0].indices.T
 return {int(i):seq[s][j] for i,j in a if i>=0 and j>=0}
rows=[]
for o in dd['OT']:
 t=pairs(o,'T')
 if not t:continue
 e=pairs(o,'E')
 if not e or pairs(t,'E')!=e:e=None
 ids=[o,t]+([e] if e else [])
 margin=max(dd[a[0]+b[0]][a]['ratio'] for a in ids for b in ids if a!=b)
 z=dd['OT'][o]
 n=eo=et=0
 if e:
  u=pos(e,o);v=pos(e,t)
  for k in u.keys()&v.keys():
   if u[k]=='X' or v[k]=='X' or seq[e][k]=='X':continue
   n+=1;eo+=u[k]==seq[e][k] and v[k]!=seq[e][k];et+=u[k]!=seq[e][k] and v[k]==seq[e][k]
 rows.append([o,t,e,margin,z['pid'],z['l'],n,eo,et])
x=annotate(pd.DataFrame(rows,columns='O T E ratio identity aa aligned O_matches_E T_matches_E'.split()))
x.to_csv('orthologs.csv',index=False,float_format='%.6g')
print(len(x),x.E.count(),(x.aligned>=80).sum())
for m in [2,4]:
 o,t='O'+str(m)+'_','T'+str(m)+'_'
 f=x[(x[o+'usable']==True)&(x[t+'usable']==True)].copy()
 print(m,len(f),pd.crosstab(f[o+'cross']>0,f[t+'cross']>0))
 print(f.groupby([(f[o+'cross']>0),(f[t+'cross']>0)]).identity.agg(['mean','median','count']))
 g=f[f.aligned>=80].copy()
 print('aligned',len(g))
 for v in ['gap','cross']:
  d=(g[o+v]-g[t+v]) if v=='gap' else ((g[o+v]>0).astype(int)-(g[t+v]>0).astype(int))
  y=(g.T_matches_E-g.O_matches_E)/g.aligned
  z=y[d!=0]*np.sign(d[d!=0])
  print(v,len(z),z.mean(),stats.ttest_1samp(z,0),stats.spearmanr(d,y))
