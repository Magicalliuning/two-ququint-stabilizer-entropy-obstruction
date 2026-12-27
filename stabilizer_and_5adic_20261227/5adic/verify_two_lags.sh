#!/bin/bash
# Short <worker-node> replay for the two-lag supplement.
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
here=$(mktemp -d "$root/two_lags-replay.XXXXXXXX")
echo "TWO_LAGS REPLAY $here"
cp guard.sh verify_two_lags.sh check_two_lags.py check_plane_g.py "$here/"
cd "$here"
run() {
    printf '\n--- '
    printf '%q ' "$@"
    printf '\n'
    bash "$here/guard.sh" taskset -c "$core" bash -ec 'cd "$1";shift;exec "$@"' bash "$here" "$@"
}
run bash -c 'sha256sum -- * > TWO_LAGS_INPUTS.sha256'
run "$root/.env/bin/python" check_two_lags.py --tamper

run sha256sum -c TWO_LAGS_INPUTS.sha256
date -Iseconds
echo 'TWO_LAGS REPLAY ALL PASS'
