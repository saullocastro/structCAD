#!/bin/bash
#SBATCH --job-name=esp_sens
#SBATCH --account=research-ae-asm
#SBATCH --partition=compute-p2
#SBATCH --time=00:20:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=3G
#SBATCH --output=run_all.log
# Submitted from the copy of this folder on DelftBlue (see submit.sh); output in results/
source ./env.sh
make -B esp_sens || exit 1
rm -rf results; mkdir -p results
run() {   # model size chord angle
    timeout 600 ./esp_sens models/$1.csm results/$1.json $2 $3 $4 -check 1e-4 > results/$1.log 2>&1
    echo "$1 exit $?"
}
export -f run
xargs -P 4 -L 1 bash -c 'run "$@"' _ <<'M'
box 0.5 0.05 15
plate_hole 0.4 0.02 15
cylinder 0.4 0.02 15
frustum 0.4 0.02 15
sphere 0.3 0.02 15
torus 0.4 0.02 15
boss 0.4 0.02 15
tjunction 0.4 0.02 15
fillet_box 0.4 0.02 15
wingbox_rule 0.6 0.05 15
wingbox_blend 0.6 0.05 15
M
$STRUCTCAD_PY check_exact.py results/*.json 2>&1 | tee results/check_exact.txt
