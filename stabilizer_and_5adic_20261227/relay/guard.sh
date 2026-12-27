#!/bin/bash
# Run only on the assigned laptop. One CPU-bound worker per lock.
set -euo pipefail
base=.
cd "$base"
export TZ=Asia/Taipei OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$base" XDG_CACHE_HOME="$base/.cache" PIP_DISABLE_PIP_VERSION_CHECK=1
exec 9>"$base/.worker1"
if ! flock -n 9; then
    exec 9>"$base/.worker2"
    flock -n 9 || { echo "Both workers busy" >&2; exit 71; }
fi
now=$(date +%Y%m%d%H%M%S)
echo "start $(date -Iseconds)" >&2
if [[ "$now" -ge 20261227073000 ]]; then echo 'Launch window closed' >&2; exit 72; fi
awk '/^MemAvailable:/{print;ok=($2>=12582912)}END{if(!ok)exit 70}' /proc/meminfo >&2
df -Pk / | awk 'NR==2 {print "DiskAvailable_KiB",$4;ok=($4>=10485760)} END{if(!ok)exit 70}' >&2
exec nice -n 19 "$@"
