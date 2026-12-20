#!/usr/bin/env bash
# Run in reconstruction/ on Linux x86_64. See README for tools and disk usage.
set -euo pipefail
mkdir -p chunks
fetch(){ curl --retry 5 -fsSL "$1" -o "$2"; }
for job in O:000295675.1 Om:000711775.1 T:001273295.2 Tm:027382625.1 E:027382605.1 Em:027382585.1;do
 f=${job%:*};a=${job#*:}
 if [ ! -s "$f.fa" ];then
  fetch "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_$a/download?include_annotation_type=GENOME_FASTA" "$f.zip"
  unzip -p "$f.zip" '*.fna' > "$f.fa"
 fi
done
sha256sum -c assemblies.sha256
if [ ! -x minimap2-2.28/minimap2 ];then
 fetch https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.28 mm.tar.gz
 tar xzf mm.tar.gz
 make -C minimap2-2.28 -j4
fi
if [ ! -x diamond ];then
 fetch https://github.com/bbuchfink/diamond/releases/download/v2.1.11/diamond-linux64.tar.gz dia.tar.gz
 tar xzf dia.tar.gz
fi
for a in PRJNA1256897 PRJNA194431 PRJNA352762 PRJNA74629;do
 fetch "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$a&result=read_run&fields=run_accession,library_name,fastq_ftp,fastq_bytes,base_count,read_count,fastq_md5,sample_alias,instrument_platform" "$a"
done
for i in {1..6}; do
 a=SRR393796$i
 url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/00$i/$a/${a}_1.fastq.gz
 curl -fsSL --retry 5 -r 0-49999999 "$url" -o "$i.extended"
 # An incomplete gzip stream is intentional. Verify the sequence files by digest.
 (gzip -dc "$i.extended" 2>/dev/null || true) | awk -v f="$i.txt" -v v="v$i.txt" 'NR%4==2{n++;if(n<=300000)print >f;else if(n<=440000)print >v}'
done
fetch 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_000295675.1/download?include_annotation_type=GENOME_GFF' gff.zip
unzip -p gff.zip '*.gff' >genes.gff
sha256sum -c rna.sha256
for p in anchors pile select rna;do g++ -O3 -std=c++17 "$p.cpp" -o "$p";done
for sp in O T E; do ./anchors "$sp";done
python blocks.py O T E
python joins.py
python enrichment.py
bash compare.sh
python evo.py
python compare_stats.py
python annotated.py genes.gff
cat prefixes.txt additional.txt | awk '{print $1":0:"$2}' | xargs python dl.py 3
while read -r name n reads bp digest rest;do
 test -e "chunks/$name.$(printf '%04d' "$((n-1))")" || { echo "Retry incomplete download $name";exit 1; }
 hash=$(for ((j=0;j<n;j++));do cat "chunks/$name.$(printf '%04d' "$j")";done | sha256sum |cut -d' ' -f1)
 test "$hash" = "$digest" || { echo "Wrong compressed prefix for $name";exit 1; }
done < <(cat prefixes.txt additional.txt)
cut -f1 O.info >O.keep
cut -f3 O.hits|sort -nu >Om.keep
for name in 578165_1 578165_2;do bash mapping.sh "$name" 8 O sr;done
python scan.py 578165_1 578165_2 | ./pile >snps
python targets.py
python extract.py O 578165_1 578165_2
bash targeted.sh
bash validation.sh
bash competition.sh
python evidence.py
python phase_stats.py
python rescue.py
python corrected.py
python tracts.py
./rna . >rna.txt
bash verify.sh
python summary.py
python stringent.py
python replication.py
python detail.py
g++ -O3 -std=c++17 genome.cpp -o genome
./genome >genome.csv
python audit.py
python locus.py >locus.txt
python chart.py
