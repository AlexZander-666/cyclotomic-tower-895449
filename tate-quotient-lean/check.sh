#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s MATHLIB_CHECKOUT NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi

src=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mathlib=$(cd -- "$1" && pwd)
out=$2
if [[ "$out" != /* ]]; then
  out="$PWD/$out"
fi
mathlib_revision=0df444a360eaa60ab8c11dca51a86af692955474
lean_revision=819816b2e0a3bf405af45ae5c7af2491d8f5bee6
if [[ $(git -C "$mathlib" rev-parse HEAD) != "$mathlib_revision" ]]; then
  printf 'Mathlib must be at commit %s\n' "$mathlib_revision" >&2
  exit 1
fi
mkdir -- "$out"

cd -- "$mathlib"
lake env bash -c '
  set -euo pipefail
  src=$1
  out=$2
  lean_revision=$3
  export LEAN_PATH="$out:$LEAN_PATH"
  flags=(--threads=1 -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false)
  lean --version > "$out/lean-version.log"
  grep -Fq "commit $lean_revision" "$out/lean-version.log"
  lean "${flags[@]}" --root="$src" -o "$out/TateQuotient.olean" \
    "$src/TateQuotient.lean" > "$out/compile.log" 2>&1
  lean "${flags[@]}" "$src/TateQuotientStatement.lean" > "$out/statement.log" 2>&1
  leanchecker -v TateQuotient > "$out/kernel.log" 2>&1
' check "$src" "$out" "$lean_revision"

python3 - "$src" "$out" <<'PY'
from pathlib import Path
import re
import sys

src, out = map(Path, sys.argv[1:])
module = "TateQuotient"
source = (src / f"{module}.lean").read_text()
names = {
    f"{module}.{name}"
    for name in re.findall(r"^(?:theorem|(?:noncomputable )?def) (\w+)", source, re.M)
}
for name in (f"{module}.lean", f"{module}Statement.lean"):
    if re.search(r"\b(?:axiom|unsafe|sorry|admit)\b", (src / name).read_text()):
        raise SystemExit(f"Unexpected Lean command in {name}")
log = (out / "statement.log").read_text()
rows = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", log)
if len(rows) != 22 or {name for name, _ in rows} != names:
    raise SystemExit("Incomplete axiom report")
standard_axioms = {"propext", "Classical.choice", "Quot.sound"}
for name, values in rows:
    if set(filter(None, values.split(", "))) - standard_axioms:
        raise SystemExit(f"Nonstandard axiom in {name}")
if f"replaying {module}" not in (out / "kernel.log").read_text():
    raise SystemExit("Missing independent kernel replay")
print(f"Verified {len(rows)} declarations and replayed {module}")
PY
