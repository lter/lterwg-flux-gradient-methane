#!/bin/bash
cd $HOME/work; start=$(date +%s)
for s in KONZ HARV BART ONAQ CPER OSBS TALL UNDE WREF SRER; do for a in MBR AE WP; do
  [ -f ex/${s}_${a}.csv ] && continue
  now=$(date +%s); [ $((now-start)) -gt 120 ] && { echo "pause"; exit; }
  timeout 100 python3 slice.py $s $a 40 1 || rm -f ex/${s}_${a}.csv
done; done; echo "ALL DONE"
