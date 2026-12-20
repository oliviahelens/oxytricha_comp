import sys,pysam,bisect
from collections import defaultdict
ref=sys.argv[1]
a=defaultdict(list)
for line in open('targets'):
 g,k,x=line.split()
 if g==ref:a[int(k)].append(int(x))
for name in sys.argv[2:]:
 with open(name+'.obs','w') as out:
  for r in pysam.AlignmentFile(name+'.bam'):
   k=r.reference_id+1
   if k not in a:continue
   p=a[k];l=r.reference_start;h=r.reference_end
   j=bisect.bisect_left(p,l+6)
   if j==len(p) or p[j]>=h-6:continue
   q=r.query_sequence
   if len(r.cigartuples)==1:
    for x in p[j:bisect.bisect_left(p,h-6)]:
     print(k,x,r.query_name,l,int(r.is_reverse),q[x-l],file=out)
   else:
    idx={x:i for i,x in r.get_aligned_pairs(matches_only=True)}
    for x in p[j:bisect.bisect_left(p,h-6)]:
     if x in idx and all(idx.get(x+t)==idx[x]+t for t in range(-2,3)):
      print(k,x,r.query_name,l,int(r.is_reverse),q[idx[x]],file=out)
