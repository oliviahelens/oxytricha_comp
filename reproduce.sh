#!/usr/bin/env bash
# Bash, curl, unzip, gzip, g++, Python with numpy and pandas
set -eu
for a in 000295675.1 000711775.1; do
  curl -fLsS --retry 3 "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_$a/download?include_annotation_type=GENOME_FASTA" -o "$a.zip"
  unzip -p "$a.zip" '*.fna' > "$a.fa"
done
for i in {1..6}; do
  a=SRR393796$i
  url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/00$i/$a/${a}_1.fastq.gz
  curl -fLsS --retry 3 -r 0-24999999 "$url" -o "$i.partial"
  # Intentional compressed prefix. Verify decompressed content below.
  gzip -dc "$i.partial" 2>/dev/null | awk 'NR%4==2{print; if(++n==300000)exit}' > "$i.txt"
done
sha256sum -c checksums.txt
g++ -O3 -std=c++17 anchors.cpp -o anchors
./anchors
python3 classify.py
python3 analysis.py
