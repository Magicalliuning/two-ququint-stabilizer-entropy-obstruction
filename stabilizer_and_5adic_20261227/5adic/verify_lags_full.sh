#!/bin/bash
# Short <worker-node> replay for the complete adjacent-product supplement.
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
here=$(mktemp -d "$root/lags-full-replay.XXXXXXXX")
echo "LAGS_FULL REPLAY $here"
cp guard.sh verify_lags_full.sh check_two_lags.py check_plane_g.py check_harmonic.py check_cauchy_lags.py check_lag_six.py "$here/"
cd "$here"
run() {
    printf '\n--- '
    printf '%q ' "$@"
    printf '\n'
    bash "$here/guard.sh" taskset -c "$core" bash -ec 'cd "$1";shift;exec "$@"' bash "$here" "$@"
}
run bash -c 'sha256sum -- * > LAGS_FULL_INPUTS.sha256'
for f in check_harmonic.py check_plane_g.py check_two_lags.py check_cauchy_lags.py check_lag_six.py; do
    run "$root/.env/bin/python" "$f" --tamper
done

run sha256sum -c LAGS_FULL_INPUTS.sha256
date -Iseconds
echo 'LAGS_FULL REPLAY ALL PASS'
