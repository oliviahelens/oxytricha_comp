#!/usr/bin/env bash
# Run after followup.sh
set -eu
for i in {1..6}; do
  a=SRR393796$i
  url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/00$i/$a/${a}_2.fastq.gz
  curl -fLsS --retry 3 -r 0-35999999 "$url" -o "m$i.partial"
  gzip -dc "m$i.partial" 2>/dev/null | awk 'NR%4==2{print;if(++n==440000)exit}' > "m$i.txt"
done
sha256sum -c mates.sha256
python3 pairs.py
