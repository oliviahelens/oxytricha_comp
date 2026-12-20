set -eu
python proteins.py
for x in O T E;do ./diamond makedb --in $x.faa --db $x --threads 3 --quiet; done
for pair in OT TO OE EO TE ET;do
 ./diamond blastp -d ${pair:1}.dmnd -q ${pair:0:1}.faa --threads 4 --outfmt 6 qseqid sseqid pident length qlen slen bitscore --max-target-seqs 3 --evalue 1e-9 -b 0.35 -o $pair.tsv --quiet
done
