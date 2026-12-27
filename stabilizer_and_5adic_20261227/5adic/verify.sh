#!/bin/bash
# Run on <worker-node> only. The source directory must be the slot or one of its subdirectories.
set -euo pipefail
root=/home/jizuo/build/math-sprint-20261227/ququint04_5adic
src=$(cd "$(dirname "$0")" && pwd -P)
case "$src/" in "$root/"*) ;; *) echo '<worker-node> slot only' >&2; exit 70;; esac
case "$#" in 0) quick=0;; 1) test "$1" = '--quick'; quick=1;; *) exit 64;; esac
core=${QUQUINT_CORE:-8}
case "$core" in 7|8|9) ;; *) exit 64;; esac
cd "$src"
export TZ=Asia/Shanghai LC_ALL=C
unset PYTHONOPTIMIZE PYTHONPATH
test -x "$root/.env/bin/python"
date -Iseconds
awk '/MemAvailable/{print;have=1;if ($2<12582912) exit 70} END{if(!have)exit 70}' /proc/meminfo
here=$(mktemp -d "$root/replay.XXXXXXXX")
echo "REPLAY $here quick=$quick"
cp guard.sh verify.sh check*.py cubic5.py residue11.py order13.py purity13.py crosscheck13.py sweep.py match.py *.json.gz order13_minors.json purity13_certificate.json sweep12.tsv sweep12_capture_near.npz sweep_more_best.npz classes.tsv orbit_table.tsv esp_classes.cpp fproject.cpp full11.cpp partial11.cpp "$here/"
cd "$here"
py="$root/.env/bin/python"
run() {
    printf '\n--- '
    printf '%q ' "$@"
    printf '\n'
    bash "$here/guard.sh" taskset -c "$core" bash -ec 'cd "$1";shift;exec "$@"' bash "$here" "$@"
}
test "$(pwd -P)" = "$here"
run bash -c 'sha256sum -- * > REPLAY_INPUTS.sha256'
run "$py" -c 'import sys,flint,numpy,scipy,sympy,os;assert __debug__;print(sys.version,flint.__version__,numpy.__version__,scipy.__version__,sympy.__version__,os.sched_getaffinity(0))'
run c++ --version
run c++ -std=c++20 -O3 -march=native -Wall -shared -fPIC fproject.cpp -o fproject.so
for stem in esp_classes full11 partial11; do
    run c++ -std=c++20 -O3 -march=native -Wall "$stem.cpp" -o "$stem"
done
run "$py" check3.py --tamper
run "$py" check_bound.py --tamper
run "$py" check_plane3.py --tamper
run "$py" check_frame3.py --tamper
run "$py" check_sharp3.py --tamper
run "$py" check_klein.py 40 --tamper
run "$py" check5.py --tamper
run "$py" cubic5.py --tamper
run "$py" check4.py --tamper
run "$py" check_parity.py --tamper
run "$py" check_parity.py half 77120 5 1 --tamper
run "$py" check_anti4.py 82000 66 --tamper
run "$py" check_real.py 76951 1 --tamper
run "$py" order13.py --verify
run "$py" purity13.py --verify
run "$py" crosscheck13.py
run "$py" check_local.py --tamper
run "$py" check_near.py --tamper
run "$py" check_orbit.py --tamper
run "$py" check_ranks.py --tamper
run "$py" check_isolation.py --tamper
run "$py" check_main.py --tamper
run "$py" check_integral15.py --tamper
run "$py" check_odd3.py --tamper
run "$py" check_even3.py --tamper
run "$py" check_slope.py --tamper
run "$py" check_layers.py --tamper
run "$py" check_even5.py --tamper
run "$py" check_odd7.py --tamper
run "$py" check_even7.py --tamper
run "$py" check_height1.py --tamper
run "$py" check_adic5.py --tamper
run "$py" check_window.py --tamper
run "$py" check_flow.py --tamper
run "$py" check_gate.py --tamper
run "$py" check_pole.py --tamper
run "$py" check_axis.py --tamper
run "$py" check_cube.py --tamper
run "$py" check_trace.py --tamper
run "$py" check_tilt.py --tamper
run "$py" check_pivot.py --tamper
run "$py" check_factor.py --tamper
run "$py" check_aligned.py --tamper
run "$py" check_split3.py --tamper
run "$py" check_lift3.py --tamper
run "$py" check_split13.py --tamper
run "$py" residue11.py --tamper
run ./full11 --tamper
if ((quick)); then
    run ./partial11 --tamper --quick
else
    run ./partial11 --tamper
fi
run bash -c './esp_classes > classes_rebuilt.tsv'
run cmp classes.tsv classes_rebuilt.tsv
run "$py" match.py --tamper
if ((!quick)); then
    run "$py" sweep.py 12 4 271204 1
    run cmp sweep12.tsv sweep12_replay.tsv
    run "$py" check_anti4.py --tamper
    run "$py" check_real.py 76924 1 --tamper
    run "$py" check_real.py 76935 1 --tamper
    run "$py" check_real.py 76946 2 --tamper
fi
run sha256sum -c REPLAY_INPUTS.sha256
date -Iseconds
echo "REPLAY ALL PASS quick=$quick"
