#!/bin/bash
# quick development build on this machine: one object per source, only what changed
G=/opt/rh/devtoolset-11/root/usr/bin/g++; P=~/miniconda3/envs/structcad/bin/python; R=$(cd "$(dirname "$0")/.." && pwd); O=~/tmp/sc_obj/$(echo "$R" | tr / _); mkdir -p "$O"; cd "$R/src"
INC="$($P -m pybind11 --includes)"; pids=()
for f in ${SRCS:-*.cpp}; do o=$O/${f%.cpp}.o; if [ ! -f $o ] || [ -n "$(find . -maxdepth 1 \( -name "$f" -o -name '*.hpp' -o -name '*.inl' \) -newer $o)" ]; then ( $G -std=gnu++17 -pthread -O2 -fno-math-errno -ffp-contract=off -fPIC -fvisibility=hidden $DEFS $INC -c $f -o $o 2>$O/$f.err || { rm -f $o; grep -E 'error' $O/$f.err | head -8; } ) & pids+=($!); [ ${#pids[@]} -ge ${NP:-3} ] && { wait ${pids[0]}; pids=("${pids[@]:1}"); }; fi; done; wait
for f in ${SRCS:-*.cpp}; do [ -f $O/${f%.cpp}.o ] || { echo FAILED $f; exit 1; }; done
$G -shared -pthread -static-libstdc++ -static-libgcc $(for f in ${SRCS:-*.cpp}; do echo $O/${f%.cpp}.o; done) -o ../python/structcad/_core$($P -c "import sysconfig;print(sysconfig.get_config_var('EXT_SUFFIX'))") && echo built
