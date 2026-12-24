#!/bin/bash
# structCAD side of the OCCT comparison (the OCCT results are reference data and are only made once)
cd "$(dirname "$0")/../verification/occt"; mkdir -p out; E=~/miniconda3/envs
[ out/occ.json -nt cases.py ] || $E/structcad_ref/bin/python run_occ.py out/occ.json 2>&1 | grep -v Deprec | tail -5 &
timeout 100 $E/structcad/bin/python run_sc.py out/sc.json 2>&1 | tail -5 & wait
$E/structcad/bin/python compare.py out/sc.json out/occ.json $1
