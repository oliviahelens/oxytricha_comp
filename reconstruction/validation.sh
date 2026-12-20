set -euo pipefail
for job in 578166_1:3:O 1013495_2:3:Om 5003590_1:9:O;do
 IFS=: read -r name n ref <<< "$job"
 mode=sr; if [ "$name" = 5003590_1 ];then mode=map-pb;fi
 python feed.py "$name" "$n" | ./minimap2-2.28/minimap2 -ax "$mode" -t 2 -K 5M --secondary=no "$ref.fa" - 2>"$name.log" | python compact.py "$name" "$ref"
 python extract.py "$ref" "$name"
done
