#!/bin/bash
# Run on an isolated Linux review host. On the assigned laptop use
# bash guard.sh bash replay_core.sh
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export TMPDIR="$PWD" LC_ALL=C
if [[ -n "${PYTHONOPTIMIZE:-}" ]]; then
    echo "unset PYTHONOPTIMIZE before replay" >&2
    exit 2
fi
check_memory() {
    awk '/^MemAvailable:/{ok=($2>=12582912)} END {if(!ok)exit 70}' /proc/meminfo
}
check_memory
python3 -B -c 'import sys; sys.exit(0 if __debug__ and sys.version_info >= (3,10) else 2)'
sha256sum --quiet -c SHA256SUMS.core
printf 'Verified SHA256SUMS.core\n'
replay_log() {
    local log="$1" output
    shift
    check_memory
    output=$(python3 -B "$@")
    printf '%s\n' "$output" | cmp -s - "$log" || {
        printf 'Mismatch against %s\n' "$log" >&2
        exit 3
    }
    printf 'Reproduced %s\n' "$log"
}
replay_log finite_checks.log finite_checks.py
replay_log interval13.log interval13.py --tamper
replay_log projection.log projection_check.py
replay_log local11.log local11.py --tamper
replay_log propagation11.log propagation11.py --tamper
replay_log valuation_geometry.log valuation_geometry.py --tamper
replay_log valuation_weights.log valuation_weights.py --tamper
replay_log valuation_boundary.log valuation_boundary.py --tamper
replay_log local3.log local3.py --tamper
replay_log order3_direct.log verify_exact_rational.py --tamper
sha256sum --quiet -c SHA256SUMS.core
printf 'No change to any listed file during ten standard-library replays.\n'
