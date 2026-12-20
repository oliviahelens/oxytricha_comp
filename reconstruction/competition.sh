set -euo pipefail
for f in 1013484_1 1013484_2 1013495_1 1013495_2 33790091_1;do
 mode=sr; if [ "$f" = 33790091_1 ];then mode=map-ont;fi
 python -c "import pysam
for r in pysam.AlignmentFile('$f.bam'):
 print('>'+r.query_name);print(r.get_forward_sequence())" | ./minimap2-2.28/minimap2 -x "$mode" -a --secondary=no -t 2 O.fa - 2> "$f.comp.log" |python -c "import sys,pysam
for r in pysam.AlignmentFile('-','r'):
 if not r.flag&2308:print(r.query_name,r.query_alignment_length,r.mapping_quality)" > "$f.comp"
done
