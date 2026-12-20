"""Check whether long reads with the other bases carry the uninterrupted somatic junction."""
import pysam,subprocess
from collections import Counter
import pandas as pd
from Bio.Seq import Seq
a=pysam.FastaFile('O.fa')['AMCR01014699.1'].upper()
sites=[739,762,784,787]
v=pd.read_csv('variants.csv')
other=list(a)
for t in v[v.k==14699].itertuples():other[t.x]=t.mic
other=''.join(other)
for seq in [a,other]:
 print('markers',''.join(seq[i] for i in sites))
 print('local coding sequence',Seq(seq[727:793]).reverse_complement().translate(table=6))
with open('locus.fa','w') as out:
 for r in pysam.AlignmentFile('33790091_1.bam'):
  if r.reference_id==182 and r.reference_start<=108166 and r.reference_end>108243:
   print('>'+r.query_name,r.get_forward_sequence(),sep='\n',file=out)
with open('locus.sam','w') as out:
 subprocess.run(['./minimap2-2.28/minimap2','-ax','map-ont','--secondary=no','O.fa','locus.fa'],stdout=out,check=True)
for r in pysam.AlignmentFile('locus.sam','r'):
 if r.flag&2308:continue
 p={x:i for i,x in r.get_aligned_pairs(matches_only=True)}
 print(r.query_name,r.reference_name,r.mapping_quality,r.query_alignment_length,''.join(r.query_sequence[p[x]] if x in p else '-' for x in sites),p.get(760,0)-p.get(740,0),r.query_sequence[p[730]:p[795]] if 730 in p and 795 in p else '')
print(a[730:795]);print(other[730:795])
