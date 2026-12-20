import pysam,collections
from Bio.Seq import reverse_complement as rc
for g,k,sites,files in [('O',14594,[2276,2283,2308,2315],['578165_1','578165_2']),('Om',17288,[16344,16351,16431,16438],['1013484_1','1013484_2','1013495_1','33790091_1'])]:
 ref=pysam.FastaFile(g+'.fa');s=ref[ref.references[k-1]]
 calls=collections.defaultdict(dict);starts={};mismatch=collections.Counter()
 for f in files:
  for r in pysam.AlignmentFile(f+'.bam'):
   if r.reference_id!=k-1 or r.reference_end<sites[0] or r.reference_start>sites[-1]:continue
   p={x:r.query_sequence[i] for i,x in r.get_aligned_pairs(matches_only=True) if i>=4 and i<len(r.query_sequence)-4}
   for x,b in p.items():
    if s[x]!=b:mismatch[x,b]+=1
   for j,x in enumerate(sites):
    if x in p:calls[r.query_name][j]=p[x];starts[r.query_name]=(f,r.reference_start,r.is_reverse)
 print(g,''.join(s[x] for x in sites),mismatch.most_common(12))
 h=collections.defaultdict(set)
 for name,z in calls.items():h[''.join(z.get(i,'-') for i in range(4))].add(starts[name])
 for seq,v in sorted(h.items()):print(seq,len(v),sum(x[2] for x in v))
