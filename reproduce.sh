#!/bin/sh
# Rebuild every number, table and figure of the preprint from scratch.
# Run from the repository root with: sh reproduce.sh [jobs]
# Needs Rust (see rust-toolchain.toml), Python 3 and the packages in requirements.txt.
set -e
JOBS=${1:-4}
ROOT=$(pwd)

# If any step fails, say which one before exiting.
STEP="0. requirements"
trap 'st=$?; if [ $st -ne 0 ]; then echo "" >&2; echo "ERROR: reproduce.sh stopped in step $STEP (exit code $st). The steps after it did not run." >&2; fi' EXIT

echo "== 0. requirements"
missing=0
for cmd in python3 cargo cc make m4; do
  if ! command -v $cmd > /dev/null 2>&1; then
    echo "   missing: $cmd" >&2; missing=1
  fi
done
if [ $missing -ne 0 ]; then
  echo "   Install Rust with rustup (https://rustup.rs) and a C compiler, make and m4" >&2
  echo "   (Fedora: sudo dnf install gcc make m4; Debian/Ubuntu: sudo apt install build-essential m4)." >&2
  exit 1
fi
for pkg in numpy:numpy matplotlib:matplotlib python-flint:flint; do
  if ! python3 -c "import ${pkg#*:}" > /dev/null 2>&1; then
    echo "   missing Python package: ${pkg%%:*}" >&2; missing=1
  fi
done
if [ $missing -ne 0 ]; then
  echo "   Install them with:  python3 -m pip install -r requirements.txt" >&2
  echo "   (add --user, or use a virtual environment, if pip says site-packages is not writeable)." >&2
  exit 1
fi
python3 - "$ROOT/requirements.txt" <<'PY'
import sys
from importlib.metadata import version
for line in open(sys.argv[1]):
    name, _, want = line.strip().partition("==")
    if want and version(name) != want:
        print(f"   note: {name} {version(name)} installed, results were made with {want}")
PY
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$ROOT/rust/target}
BIN=$CARGO_TARGET_DIR/release/lorenz-singularities
WORK=$ROOT/work
mkdir -p $WORK/b10 results figures

STEP="1. build"; echo "== $STEP"
(cd rust && cargo build --release --locked)

STEP="2. psi recursion against Table 1 of Viswanath and Sahutoglu"; echo "== $STEP"
$BIN check > results/check_table1.txt

STEP="3. starting points for the 116 orbits (close returns, z = 27)"; echo "== $STEP"
(cd $WORK && python3 $ROOT/scripts/guesses10.py 10 20000000 > guesses10.txt)

STEP="4. t0, C, D for every orbit (192 bits)"; echo "== $STEP"
cd $WORK
rm -f b10/FAILED
awk '{print $1}' guesses10.txt | sort -u > words.txt
BIN=$BIN OUT=b10 GUESSES=guesses10.txt xargs -P $JOBS -n 1 bash $ROOT/scripts/run10.sh < words.txt
if [ -f b10/FAILED ]; then
  echo "   refining $(wc -l < b10/FAILED) orbits with refine.py"
  for w in $(cat b10/FAILED); do python3 $ROOT/scripts/refine.py $w >> guesses10.txt; done
  mv b10/FAILED b10/FAILED.first
  for w in $(cat b10/FAILED.first); do BIN=$BIN OUT=b10 GUESSES=guesses10.txt bash $ROOT/scripts/run10.sh $w; done
fi
for w in $(cat words.txt); do
  if [ ! -s b10/$w.csv ]; then
    echo "   no result for orbit $w (see $WORK/b10/$w.err)" >&2; missing=1
  fi
done
[ $missing -eq 0 ]
cd $ROOT
CSV=results/singularities_up_to_10_symbols.csv
echo "word,found_word,T,Re_t0,Im_t0,Re_C,Im_C,Re_D,Im_D,scan_radius,sign,fit_resid_log10,D_agreement_log10,x_at_Re_t0,y_at_Re_t0,z_at_Re_t0" > $CSV
for w in $(cat $WORK/words.txt); do cat $WORK/b10/$w.csv; done | LC_ALL=C sort -t, -k1,1 -k4,4g >> $CSV

STEP="5. analysis, figures, Table S1, Fourier check of AABB"; echo "== $STEP"
python3 scripts/an2.py $CSV > results/an2.txt
python3 scripts/figures.py $CSV figures > results/figures.txt
python3 scripts/table_s1.py $CSV results
set -- $(grep "^AABB " $WORK/guesses10.txt | head -1)
python3 scripts/fourier.py $BIN $3 $4 $5 4096 128 > results/fourier_AABB.txt

STEP="6. computer-assisted proof for AB (python-flint)"; echo "== $STEP"
(cd proof && sh run_all.sh > /dev/null)
tail -n 3 proof/match.log
grep -q "^Im D in" proof/match.log
echo "done: all steps finished"
