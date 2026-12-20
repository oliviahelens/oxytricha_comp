set -euo pipefail
for job in 1013484_1:10 1013484_2:10 1013495_1:5 33790091_1:9;do
 name=${job%:*};n=${job#*:};mode=sr
 if [ "$name" = 33790091_1 ]; then mode=map-ont;fi
 python feed.py $name $n | ./select | ./minimap2-2.28/minimap2 -ax "$mode" --secondary=no -t 2 -K 3M Om.fa - 2>"$name.log" | python compact.py "$name" Om
 python extract.py Om "$name"
done
