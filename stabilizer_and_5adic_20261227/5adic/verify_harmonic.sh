#!/bin/bash
# Short <worker-node> replay for the adjacent-product supplement.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
root=/home/jizuo/build/math-sprint-20261227/ququint04_5adic
case "$src/" in "$root/"*) ;; *) echo '<worker-node> slot only' >&2; exit 70;; esac
test "$#" = 0
core=${QUQUINT_CORE:-8}
case "$core" in 7|8|9) ;; *) exit 64;; esac
export TZ=Asia/Shanghai LC_ALL=C
unset PYTHONOPTIMIZE PYTHONPATH
cd "$src"
date -Iseconds
awk '/MemAvailable/{print;have=1;if ($2<12582912) exit 70} END{if(!have)exit 70}' /proc/meminfo
here=$(mktemp -d "$root/harmonic-replay.XXXXXXXX")
echo "HARMONIC REPLAY $here"
cp guard.sh verify_harmonic.sh check_harmonic.py check_plane_g.py "$here/"
cd "$here"
run() {
    printf '\n--- '
    printf '%q ' "$@"
    printf '\n'
    bash "$here/guard.sh" taskset -c "$core" bash -ec 'cd "$1";shift;exec "$@"' bash "$here" "$@"
}
run bash -c 'sha256sum -- * > HARMONIC_INPUTS.sha256'
run "$root/.env/bin/python" check_harmonic.py --tamper
run "$root/.env/bin/python" check_plane_g.py --tamper
run sha256sum -c HARMONIC_INPUTS.sha256
date -Iseconds
echo 'HARMONIC REPLAY ALL PASS'
