#!/bin/bash
# Separate replay of the rank-two supplement on <worker-node>.
set -euo pipefail
root=/home/jizuo/build/math-sprint-20261227/ququint04_5adic
src=$(cd "$(dirname "$0")" && pwd -P)
case "$src/" in "$root/"*) ;; *) echo '<worker-node> slot only' >&2; exit 70;; esac
core=${QUQUINT_CORE:-8}
case "$core" in 7|8|9) ;; *) exit 64;; esac
test "$#" = 0
cd "$src"
export TZ=Asia/Shanghai LC_ALL=C
unset PYTHONOPTIMIZE PYTHONPATH
py="$root/.env/bin/python"
test -x "$py"
date -Iseconds
awk '/MemAvailable/{print;have=1;if ($2<12582912) exit 70} END{if(!have)exit 70}' /proc/meminfo
here=$(mktemp -d "$root/rank-replay.XXXXXXXX")
echo "RANK REPLAY $here"
cp guard.sh verify_rank.sh check4.py check_parity.py check_exchange.py check_realrank.py check_pair3.py check_rankgap.py \
  exchange_78450.json.gz realrank_{r,h}_78450.json.gz pair3_{5,8}.json.gz "$here/"
cd "$here"
run() {
    printf '\n--- '
    printf '%q ' "$@"
    printf '\n'
    bash "$here/guard.sh" taskset -c "$core" bash -ec 'cd "$1";shift;exec "$@"' bash "$here" "$@"
}
run bash -c 'sha256sum -- * > RANK_INPUTS.sha256'
run "$py" -c 'import sys,flint,os;assert __debug__;print(sys.version,flint.__version__,os.sched_getaffinity(0))'
run "$py" check_exchange.py 78450 1 100000000 --tamper
run "$py" check_realrank.py r 78450 1 --tamper
run "$py" check_realrank.py h 78450 1 --tamper
run "$py" check_pair3.py --tamper
run "$py" check_rankgap.py --tamper
run sha256sum -c RANK_INPUTS.sha256
date -Iseconds
echo 'RANK REPLAY ALL PASS'
