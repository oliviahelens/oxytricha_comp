from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.Seq import Seq
for sp in 'OTE':
 with open(sp+'.faa','w') as f:
  for i,(h,s) in enumerate(SimpleFastaParser(open(sp+'.fa')),1):
   if len(s)<450:continue
   # Longest uninterrupted translated tract as a proxy; no start required.
   seq=Seq(s)
   a=max((p for x in (seq,seq.reverse_complement()) for j in range(3) for p in str(x[j:j+3*((len(s)-j)//3)].translate(table=10 if sp=='E' else 6)).split('*')),key=len)
   if len(a)>=100:print(f'>{sp}{i}\n{a}',file=f)
