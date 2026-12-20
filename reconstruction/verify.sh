set -euo pipefail
python verify.py
g++ -O3 -std=c++17 verify.cpp -o verify
for mode in M G; do
 (while read name n rest;do
  case $mode:$name in M:578*|G:101*|G:337*) python feed.py "$name" "$n" ;; esac
 done < prefixes.txt) | ./verify $mode > $mode.spans
done
