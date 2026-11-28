#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
gp=${GP_BIN:-gp}
[[ $# == 1 ]] || { echo 'usage: replay.sh <fresh-output-directory>' >&2; exit 2; }
(cd -- "$here" && sha256sum -c SHA256SUMS)
mkdir -- "$1"
out=$(cd -- "$1" && pwd -P)
status=0
timeout 30 "$gp" -q -f -s 128M "$here/example.gp" >"$out/stdout" 2>"$out/stderr" || status=$?
printf '%s\n' "$status" > "$out/exit"
[[ $status == 0 && ! -s "$out/stderr" ]]
[[ $(tail -n 1 -- "$out/stdout") == EXAMPLE7_EXACT_UNIT_NORMS_VERIFIED ]]
cmp -- "$here/expected.txt" "$out/stdout"
printf '%s\n' 'Both explicit unit norm preimages verified.'
