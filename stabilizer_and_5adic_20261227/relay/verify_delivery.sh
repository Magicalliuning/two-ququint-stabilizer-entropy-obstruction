#!/bin/bash
# The assigned laptop starts this script under bash guard.sh.
set -euo pipefail
export TZ=Asia/Taipei OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 LC_ALL=C
cd delivery_check
case "$PWD" in ./delivery_check) ;; *) exit 71 ;; esac
pkg=QUQUINT04_RELAY_20261227
check_start() {
    [[ $(date +%Y%m%d%H%M%S) -lt 20261227073000 ]] || exit 72
    awk '/^MemAvailable:/{ok=($2>=12582912)}END{if(!ok)exit 70}' /proc/meminfo
}
check_start
sha256sum --check "$pkg.tar.gz.sha256"
cmp "$pkg.tar.gz" "../$pkg.tar.gz"
cmp SHA256SUMS.relay ../SHA256SUMS.relay
printf 'Identical archive and manifest after transport to the return directory and back.\n'
check_start
python3 -B ../archive_check.py --archive "$pkg.tar.gz"
check_start
test ! -e "$pkg"
tar -xzf "$pkg.tar.gz" --no-same-owner
cd "$pkg"
cmp SHA256SUMS.relay ../SHA256SUMS.relay
sha256sum --quiet --check SHA256SUMS.relay
printf 'All delivered files match the manifest before replay.\n'
for s in projective_rounding flag_cycles norm_shell; do
    check_start
    python3 -B "$s.py" --tamper > "../$s.rebuilt"
    cmp "$s.log" "../$s.rebuilt"
    printf 'Rebuilt %s.log exactly from the transported archive.\n' "$s"
done
sha256sum --quiet --check SHA256SUMS.relay
printf 'All delivered files match the manifest after replay.\n'
