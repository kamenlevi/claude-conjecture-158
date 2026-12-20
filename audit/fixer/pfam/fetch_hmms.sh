#!/bin/bash
# fetch one Pfam HMM from the InterPro API (only the accession is sent)
a="$1"; out="hmms/$a.hmm.gz"
[ -s "$out" ] && exit 0
for try in 1 2 3; do
  code=$(curl -s --max-time 90 -o "$out.tmp" -w "%{http_code}" "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/$a?annotation=hmm")
  if [ "$code" = "200" ] && gzip -t "$out.tmp" 2>/dev/null; then mv "$out.tmp" "$out"; exit 0; fi
  sleep 3
done
rm -f "$out.tmp"; echo "FAIL $a" >> fetch_failures.txt
