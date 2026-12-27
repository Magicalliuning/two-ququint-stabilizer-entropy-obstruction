#!/bin/bash
# <worker-node> only. Checks and stages exact inputs. No compilation or proof search.
set -euo pipefail
root=/home/jizuo/build/math-sprint-20261227/ququint04_5adic
src=$(cd "$(dirname "$0")" && pwd -P)
case "$src/" in "$root/"*) ;; *) echo '<worker-node> slot only' >&2; exit 70;; esac
test "$#" = 0
cd "$src"
export TZ=Asia/Shanghai LC_ALL=C
date -Iseconds
awk '/MemAvailable/{print;have=1;if ($2<12582912) exit 70}END{if(!have)exit 70}' /proc/meminfo
dest=$(mktemp -d "$root/exact-inputs.XXXXXXXX")
mkdir "$dest/joint" "$dest/lags"
stage_manifest() {
    local folder=$1 manifest=$2 digest filename
    while read -r digest filename; do
        [[ "$digest" =~ ^[0-9a-f]{64}$ && "$filename" =~ ^[a-zA-Z0-9_][a-zA-Z0-9_.-]*$ ]]
        [[ -f "$filename" && ! -L "$filename" ]]
        if [[ -f "$dest/$folder/$filename" ]]; then
            cmp "$filename" "$dest/$folder/$filename"
        else
            cp -- "$filename" "$dest/$folder/"
        fi
    done < "$manifest"
    (cd "$dest/$folder" && sha256sum --quiet -c "$src/$manifest")
    echo "PASS $folder $manifest"
}
stage_manifest joint replay_all_0723.sha256
stage_manifest joint replay_rank_0723.sha256
cp verify_all.sh "$dest/joint/"
stage_manifest lags replay_lags_full_0740.sha256
stage_manifest lags centered_full_0746.sha256
for f in "$dest"/{joint,lags}/*.sh; do bash -n "$f"; done
echo "STAGED $dest"
