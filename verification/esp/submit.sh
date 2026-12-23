#!/bin/bash
# From hpc12: copy this folder to DelftBlue, run run_all.slurm there, wait, and copy results/ back.
set -e
cd "$(dirname "$(readlink -f "$0")")"
host=login.delftblue.tudelft.nl
dir=/scratch/saullogiovanip/structCAD/verification_esp
ssh -o BatchMode=yes $host mkdir -p $dir/models
scp -q env.sh Makefile esp_sens.c check_exact.py run_all.slurm $host:$dir/
scp -q models/*.csm $host:$dir/models/
ssh -o BatchMode=yes $host "cd $dir && sbatch --wait run_all.slurm; cat run_all.log"
scp -q "$host:$dir/results/*" results/
