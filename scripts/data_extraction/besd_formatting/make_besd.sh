#!/bin/bash
# Builds a BESD from each .flist that format_qtl_to_esd.R wrote. The .json is copied across last, as it marks a complete
# BESD: outputs that have one are skipped. See README.md for what smr keeps of trans results.
# Usage, inside the pipeline image: [JOBS=8] make_besd.sh <work_dir> <out_dir> [other smr options]
set -euo pipefail

work_dir="$1"
export out_dir="$2"
export smr_options="${*:3}"
mkdir -p "$out_dir/logs"

make_besd() {
    local flist="$1"
    local name
    name="$(basename "$flist" .flist)"
    local log="$out_dir/logs/$name.log"
    if [[ -f "$out_dir/$name.json" ]]; then
        echo "SKIP: $name (already exists)"
        return 0
    fi

    # shellcheck disable=SC2086
    if smr --eqtl-flist "$flist" --make-besd --out "$out_dir/$name" $smr_options > "$log" 2>&1 &&
        [[ "$(wc -l < "$out_dir/$name.epi")" -eq "$(($(wc -l < "$flist") - 1))" ]]; then
        cp "${flist%.flist}.json" "$out_dir/$name.json"
        echo "OK: $name"
    else
        echo "FAILED: $name (see $log)"
        return 1
    fi
}
export -f make_besd

find "$work_dir/flists" -name "*.flist" -print0 | sort -zV |
    xargs -0 -P "${JOBS:-4}" -I {} bash -c 'make_besd "$1"' _ {}
