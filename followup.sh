#!/usr/bin/env bash
# Run after reproduce.sh
set -eu
python3 bridges.py
curl -fLsS --retry 3 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_000295675.1/download?include_annotation_type=GENOME_GFF' -o gff.zip
unzip -p gff.zip '*.gff' > genes.gff
for i in {1..6}; do
  a=SRR393796$i
  url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/00$i/$a/${a}_1.fastq.gz
  curl -fLsS --retry 3 -r 0-49999999 "$url" -o "$i.extended"
  gzip -dc "$i.extended" 2>/dev/null | awk 'NR%4==2{n++;if(n>300000)print;if(n==440000)exit}' > "v$i.txt"
done
sha256sum -c validation.sha256
python3 validate.py
