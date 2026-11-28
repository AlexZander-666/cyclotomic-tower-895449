#!/usr/bin/env python3
"""Replay the full named sixth-layer capitulation certificate."""

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent


def run(script, *args):
    subprocess.run([sys.executable, "-I", "-B", "-S", str(script), *map(str, args)],
                   cwd=PACKAGE, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--cc", default="cc")
    parser.add_argument("--flint-flags", default="-lflint -lgmp")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise SystemExit("choose a fresh output directory")
    prior = out / "prior"
    run(PACKAGE / "sextic-fifth/verify.py", "--gp", args.gp, "--output", prior)
    run(HERE / "prepare.py", "--gp", args.gp, "--output", out)
    tool_args = ["--cc", args.cc, "--flint-flags=" + args.flint_flags]
    run(HERE / "ring_check.py", *tool_args,
        "--candidate", PACKAGE / "sextic-fourth/candidate.json",
        "--prepared", PACKAGE / "sextic-fourth/cubic-norm.json",
        "--layer", 4, "--power", 9, "--b", 1, "--negative-base", 125623,
        "--output", out / "control-F4")
    run(HERE / "representatives.py", "--gp", args.gp, "--previous", prior / "receipt.json",
        "--output", out / "representatives")
    if (out / "representatives/representatives.csv").read_bytes() != (HERE / "representatives.csv").read_bytes():
        raise SystemExit("the rederived 729-representative table differs")
    candidate = HERE / "coordinates.json.gz"
    run(HERE / "ring_check.py", *tool_args, "--candidate", candidate,
        "--prepared", out / "input.json", "--output", out / "ring")
    run(HERE / "finalize.py", "--candidate", candidate, "--output", out)


if __name__ == "__main__":
    main()
