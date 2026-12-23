#!/bin/bash
# all checks, independent groups side by side
cd ~/structCAD; P=~/miniconda3/envs/structcad/bin/python; F='^E  |passed|failed|^FAILED'
(timeout 170 $P -m pytest -q tests --ignore=tests/test_mesh.py --ignore=tests/test_fillet.py --ignore=tests/test_sweep.py 2>&1 | grep -E "$F" | head -30) &
(timeout 170 $P -m pytest -q tests/test_mesh.py -k "curved or plate or mapped or beam" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_mesh.py -k "not (curved or plate or mapped or beam)" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_fillet.py -k "wing or rim_of or corners_on" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_fillet.py -k "not (wing or rim_of or corners_on)" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_sweep.py 2>&1 | grep -E "$F" | head -30) &
(timeout 170 $P verification/gradients/audit.py 2>&1 | grep -v '^ok') &
(jobs/check_occ.sh 2>&1 | tail -4) & wait
