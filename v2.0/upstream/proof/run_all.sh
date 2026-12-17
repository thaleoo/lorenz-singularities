#!/bin/sh
# Computer-assisted proof that Im D != 0 for the AB singularity.
# Run with: sh run_all.sh   (needs python-flint, tested with 0.9.0)
# Each step writes its log and stops the script if it fails. (A pipe into tee
# would hide the failure, because sh has no pipefail.)
set -e
run() {
  log=$1; shift
  if ! python3 "$@" > "$log"; then
    echo "run_all.sh: python3 $* failed; see the error above and $log" >&2
    exit 1
  fi
  cat "$log"
}
run orbit.log orbit_proof.py
run cont.log  cont_proof.py
run match.log match_proof.py 100
