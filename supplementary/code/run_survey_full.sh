#!/bin/bash
# Regenerates the survey with the `full` command (see main_rs_full_command.patch).
# Usage, from the repository root after applying the patch and building:
#   bash supplementary/code/run_survey_full.sh [jobs]
set -e
ROOT=$(pwd); JOBS=${1:-4}
BIN=${BIN:-$ROOT/rust/target/release/lorenz-singularities}
W=$ROOT/work_full; mkdir -p $W/out; cd $W
[ -s guesses10.txt ] || python3 $ROOT/scripts/guesses10.py 10 20000000 > guesses10.txt
awk '{print $1}' guesses10.txt | sort -u > words.txt
one() {
  w=$1
  grep "^$w " guesses10.txt | while read Wd d x y T; do
    $BIN full 192 0.215 $Wd $x $y $T > out/$w.tmp 2>out/$w.err || true
    if awk -F, -v w=$Wd '$1=="ORBIT"{ok=($3==w)} END{exit !ok}' out/$w.tmp; then mv out/$w.tmp out/$w.txt; exit 0; fi
  done
  [ -f out/$w.txt ] || echo $w >> out/FAILED
}
export -f one; export BIN
rm -f out/FAILED
xargs -P $JOBS -n 1 bash -c 'one "$0"' < words.txt
if [ -f out/FAILED ]; then
  for w in $(cat out/FAILED); do python3 $ROOT/scripts/refine.py $w >> guesses10.txt; done
  mv out/FAILED out/FAILED.first
  for w in $(cat out/FAILED.first); do one $w; done
fi
cd $ROOT
python3 supplementary/code/assemble.py $W/out supplementary results/singularities_up_to_10_symbols.csv
