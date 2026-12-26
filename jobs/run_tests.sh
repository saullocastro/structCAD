#!/bin/bash
# All checks, at most $NP (default 8) side by side; every file tests/test_*.py is one task (the longest are divided). Prints one line for each task and RESULT at
# the end; the exit code is 0 only if every task passed. A task that takes over 200 s counts as failed. Arguments: run only the tasks that contain one of them.
cd "$(dirname "$0")/.." || exit 1; P=${PYTHON:-$HOME/miniconda3/envs/structcad/bin/python}; [ -x "$P" ] || P=$(command -v "$P" || command -v python3); export P OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
tasks() {
  echo "$P -m pytest -q tests/test_mesh.py -k 'curved or plate or mapped or beam'"; echo "$P -m pytest -q tests/test_mesh.py -k 'not (curved or plate or mapped or beam)'"
  echo "$P -m pytest -q tests/test_fillet.py -k 'wing or rim_of or corners_on'"; echo "$P -m pytest -q tests/test_fillet.py -k 'not (wing or rim_of or corners_on)'"
  for i in 1 2 3 4 5 6 7 8; do echo "$P verification/gradients/audit.py --part=$i/8"; done
  for f in tests/test_*.py; do case $f in tests/test_mesh.py|tests/test_fillet.py) ;; *) echo "$P -m pytest -q $f";; esac; done
  echo "$P verification/reference/sweeps.py"; echo "$P verification/reference/domes.py 200"
  echo "$P verification/tess/many.py cases"; echo "$P verification/reference/offset_boxes.py"
  echo "jobs/check_occ.sh && NP=2 $P verification/reference/csg.py verification/occt/out/occ.json verification/occt/out/sc.json 200"
}
one() { local n b=$SECONDS; n=$(mktemp "$OUT/XXXXXX"); timeout 200 bash -c "$1" > "$n" 2>&1; local r=$? t="${1#$P }"; t="${t#-m pytest -q }"
  if [ $r = 0 ]; then echo "ok    $t: $(tail -n 1 "$n") [$((SECONDS - b)) s]"; else [ $r = 124 ] && echo "FAIL  $t: more than 200 s" || echo "FAIL  $t (exit code $r)"; grep -E '^E  |^FAILED|^FAIL |^[A-Za-z]*Error|passed|failed|agree' "$n" | head -n 30; tail -n 3 "$n"; touch "$OUT/bad"; fi; }
export -f one
tasks | { if [ $# -gt 0 ]; then grep -E "$(IFS='|'; echo "$*")"; else cat; fi; } | tr '\n' '\0' | xargs -0 -P "${NP:-8}" -I{} bash -c 'one "$1"' _ {}
if [ -e "$OUT/bad" ]; then echo "RESULT FAILED"; exit 1; fi; echo "RESULT ok"
