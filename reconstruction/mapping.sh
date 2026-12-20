set -euo pipefail
name=$1; n=$2; ref=$3; mode=$4
python feed.py $name $n | ./minimap2-2.28/minimap2 -ax "$mode" --secondary=no -f "${5:-60}" -g 2000 -t 3 -K 25M "$ref.fa" - 2>"$name.log" | python compact.py "$name" "$ref"
