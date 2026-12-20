import pysam,sys
for f in sys.argv[1:]:
 for r in pysam.AlignmentFile(f+'.bam'):
  if r.cigarstring.endswith('M') and len(r.cigartuples)==1:
   print(r.reference_id+1,r.reference_start+6,r.query_sequence[6:-6],r.query_name,int(r.is_reverse))
