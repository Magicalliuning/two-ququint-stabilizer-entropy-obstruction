#!/bin/bash
# Run only inside the authorized <worker-node> slot.
set -eu
cd /home/jizuo/build/math-sprint-20261227/ququint04_5adic
export TZ=Asia/Shanghai
date -Iseconds
awk '/MemAvailable/{print;have=1;if ($2<12582912) exit 70}END{if(!have)exit 70}' /proc/meminfo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD" XDG_CACHE_HOME="$PWD/.cache"
exec nice -n 19 taskset -c 7-9 "$@"
