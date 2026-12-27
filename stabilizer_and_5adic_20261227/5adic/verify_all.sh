#!/bin/bash
# Both replay parts. Use only on <worker-node> within the ququint04_5adic slot.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
root=/home/jizuo/build/math-sprint-20261227/ququint04_5adic
case "$src/" in "$root/"*) ;; *) echo '<worker-node> slot only' >&2; exit 70;; esac
test "$#" = 0
bash "$src/guard.sh" bash "$src/verify.sh"
bash "$src/guard.sh" bash "$src/verify_rank.sh"
echo 'BOTH REPLAY PARTS PASSED'
