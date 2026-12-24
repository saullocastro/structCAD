#!/bin/bash
# all checks, independent groups side by side
cd "$(dirname "$0")/.."; P=~/miniconda3/envs/structcad/bin/python; F='^E  |passed|failed|^FAILED'
(timeout 170 $P -m pytest -q tests --ignore=tests/test_mesh.py --ignore=tests/test_fillet.py --ignore=tests/test_sweep.py --ignore=tests/test_loft.py --ignore=tests/test_features.py --ignore=tests/test_import.py --ignore=tests/test_iges.py --ignore=tests/test_export.py --ignore=tests/test_curves.py --ignore=tests/test_fill.py --ignore=tests/test_planar.py 2>&1 | grep -E "$F" | head -30) &
(timeout 170 $P -m pytest -q tests/test_curves.py tests/test_fill.py tests/test_planar.py 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_import.py tests/test_iges.py tests/test_export.py 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_mesh.py -k "curved or plate or mapped or beam" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_mesh.py -k "not (curved or plate or mapped or beam)" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_fillet.py -k "wing or rim_of or corners_on" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_fillet.py -k "not (wing or rim_of or corners_on)" 2>&1 | grep -E "$F" | head -20) &
(timeout 170 $P -m pytest -q tests/test_sweep.py tests/test_loft.py tests/test_features.py 2>&1 | grep -E "$F" | head -30) &
(timeout 170 $P verification/gradients/audit.py 2>&1 | grep -v '^ok') &
(timeout 170 $P verification/reference/sweeps.py | grep -v '^ok') &
(timeout 170 $P verification/reference/offset_boxes.py | grep -v '^ok') &
(timeout 170 $P verification/reference/domes.py 200 | tail -3) &
(jobs/check_occ.sh 2>&1 | tail -4; NP=2 timeout 300 $P verification/reference/csg.py verification/occt/out/occ.json verification/occt/out/sc.json 200 2>&1 | tail -2) & wait
