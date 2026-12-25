#!/bin/bash
# local_env.sh NAME FOLDER: copies the conda environment NAME to FOLDER/NAME on the disk of the node. A program with many libraries starts there in a second, from the
# network file system in up to a minute when that is busy. The copy comes from one archive, which is made again when the environment has changed.
set -e; M=~/miniconda3; S=$M/envs/$1; T=~/tmp/envs/$1.tar.lz4; L=$M/bin/lz4; mkdir -p ~/tmp/envs "$2"
if [ ! -f "$T" ] || [ -n "$(find "$S/conda-meta/history" "$S"/lib/python3*/site-packages -maxdepth 1 -newer "$T" 2>/dev/null | head -n 1)" ]; then
  tar c -C $M/envs --exclude=__pycache__ --exclude="$1/pkgs" "$1" | $L -q > "$T.$$" && mv "$T.$$" "$T"; fi
$L -dcq "$T" | tar x -C "$2"
