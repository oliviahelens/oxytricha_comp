#!/usr/bin/env bash
# Run after followup.sh
set -eu
for i in {1..6}; do
  a=SRR393796$i
  url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/00$i/$a/${a}_2.fastq.gz
  end=35999999; n=440000; out=m$i.txt
  if [[ $i == 3 ]]; then end=1899999; n=25000; out=limited3.txt; fi
  curl -fLsS --retry 3 -r 0-$end "$url" -o "m$i.partial"
  gzip -dc "m$i.partial" 2>/dev/null | awk -v limit="$n" 'NR%4==2{print;if(++n==limit)exit}' > "$out"
done
sha256sum -c mates.sha256
python3 pairs.py
