import sys,pysam
name,ref=sys.argv[1:]
with pysam.AlignmentFile('-','r') as f,pysam.AlignmentFile(name+'.bam','wb',template=f,threads=2) as out:
 keep={int(s.strip())-1 for s in open(ref+'.keep')}
 for r in f:
  if r.flag&2308 or r.mapping_quality<30 or r.reference_id not in keep:continue
  if r.query_alignment_length<75:continue
  r.set_tags([]);r.query_qualities=None
  out.write(r)
