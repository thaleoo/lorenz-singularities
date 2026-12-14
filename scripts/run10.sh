#!/bin/bash
# Usage: run10.sh <word>   (BIN, OUT and GUESSES come from reproduce.sh)
# Tries the starting points for <word> in turn until the orbit found has that
# word. Words with no success are listed in $OUT/FAILED.
w=$1; out=${OUT:-b10}/$w.csv
grep "^$w " ${GUESSES:-guesses10.txt} | while read W d x y T; do
  ${BIN:-target/release/lorenz-singularities} batch 192 0.215 $W $x $y $T > ${OUT:-b10}/$w.tmp 2>${OUT:-b10}/$w.err
  if [ -s ${OUT:-b10}/$w.tmp ] && awk -F, -v w=$W 'NR==1{exit !($2==w)}' ${OUT:-b10}/$w.tmp; then mv ${OUT:-b10}/$w.tmp $out; exit 0; fi
done
[ -f $out ] || echo "$w" >> ${OUT:-b10}/FAILED
