#!/usr/bin/env python3
"""Replay the low-layer coherent mixed-unit certificate from the bundled inputs."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
from base_units import check_layer
from lift import exact_lift
from orientation import BASE, MAIN, compare


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(name):
    return json.loads((DATA / name).read_bytes())


def reconstruct_base():
    recorded = read("base-receipt.json")
    require(recorded["exit_code"] == 0
            and digest(DATA / "base-receipt.json") == BASE, "original base receipt differs")
    layers = []
    for k in range(3):
        raw = DATA / f"layer{k}.stdout"
        program = DATA / f"layer{k}.gp"
        archived = recorded["raw"][f"layer{k}"]
        require(digest(raw) == archived[raw.name] and digest(program) == archived[program.name],
                f"frozen GP data for layer {k} differs")
        lines = raw.read_text().splitlines()
        require(lines[-1] == "COHERENT_BASE_UNIT_ARITHMETIC_VERIFIED",
                f"missing raw GP certification for layer {k}")
        rows = {key.lower(): json.loads(value)
                for key, value in (line.split("|", 1) for line in lines[:-1])}
        require(len(rows) == len(lines) - 1, f"duplicate base-field data for layer {k}")
        layers.append(check_layer(rows, k))
    require(layers == recorded["layers"], "reconstructed base units differ")
    return {**recorded, "layers": layers}


def reconstruct_lift():
    recorded = read("mixed-receipt.json")
    require(digest(DATA / "mixed-receipt.json") == MAIN and recorded["exit_code"] == 0,
            "original lift receipt differs")
    origins = read("inputs.json")
    paths = {}
    for key, item in origins.items():
        path = (HERE / item["member"]).resolve(strict=True)
        require(path.parent == DATA
                and digest(path) == item["sha256"] == recorded["inputs"][key]["sha256"]
                and path.stat().st_size == item["bytes"] == recorded["inputs"][key]["bytes"],
                f"bundled data differ for {key}")
        paths[key] = path
    require(digest(HERE / "field.py") == recorded["inputs"]["rational_ring_source"]["sha256"],
            "the original exact number-field implementation differs")
    actual = json.loads(json.dumps(exact_lift(paths)))
    require(actual == {key: value for key, value in recorded.items() if key != "inputs"},
            "the portable and original lift receipts disagree")
    return actual


def check_cross_links(lift, base):
    added = compare(lift, base)
    require(added == read("base-comparison.json"), "the two computations disagree on orientation")
    cross = read("cross-check.json")
    primitive = DATA / "primitive-input.gp"
    stdout = DATA / "primitive.stdout"
    require(cross["status"] == "COHERENT_MIXED_UNIT_CROSSCHECKED" and cross["exit_code"] == 0
            and cross["primary"]["sha256"] == cross["independent_same_bytes_replay"]["sha256"] == MAIN
            and cross["gp"]["input"]["sha256"] == digest(primitive)
            and cross["gp"]["stdout"]["sha256"] == digest(stdout)
            and cross["gp"]["certified_basis"]["sha256"] == digest(DATA / "bnf1.stdout")
            and cross["gp"]["stderr"]["sha256"] == sha256(b"").hexdigest()
            and cross["gp"]["exit"]["sha256"] == sha256(b"0\n").hexdigest(),
            "the full cross-check receipt does not bind the primitive-field replay")
    return added


def replay_gp(gp, out):
    executable = shutil.which(gp)
    require(executable is not None, "PARI/GP executable unavailable")
    checks = {}
    for stem in ("layer0", "layer1", "layer2", "primitive"):
        source = DATA / ("primitive-input.gp" if stem == "primitive" else f"{stem}.gp")
        proc = subprocess.run([executable, "-q", "-f", "-s", "128M", str(source)],
                              cwd=out, capture_output=True, timeout=120, check=False)
        stdout = out / f"{stem}.stdout"
        stderr = out / f"{stem}.stderr"
        stdout.write_bytes(proc.stdout)
        stderr.write_bytes(proc.stderr)
        require(proc.returncode == 0 and not proc.stderr
                and proc.stdout == (DATA / f"{stem}.stdout").read_bytes(),
                f"{stem} GP replay differed; compare the captured stdout and stderr")
        checks[stem] = {"exit_code": proc.returncode, "stdout_sha256": digest(stdout),
                        "stderr_sha256": digest(stderr)}
    return checks


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gp", metavar="PATH", help="rerun the four archived PARI/GP inputs")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    base = reconstruct_base()
    lift = reconstruct_lift()
    orientation = check_cross_links(lift, base)
    gp = replay_gp(args.gp, output) if args.gp else {}
    receipt = {
        "status": "COHERENT_MIXED_UNIT_PORTABLE_CHECKED",
        "exit_code": 0,
        "mixed_layers": [0, 1],
        "base_only_layers": [0, 1, 2],
        "base_mod2_ranks": [layer["mod2_rank"] for layer in base["layers"]],
        "base_bnf_certification_source": "fresh PARI/GP" if gp else "frozen PARI/GP output",
        "certified_base_class_numbers": [layer["class_number"] for layer in base["layers"]],
        "w0": lift["k0"],
        "w1": lift["k1"],
        "controls": lift["controls"],
        "orientation": orientation,
        "gp_replay": gp,
        "original_cross_check_sha256": digest(DATA / "cross-check.json"),
        "scope": "Mixed unit coordinates through layer 1 and bottom-field unit orbits through layer 2.",
    }
    with (output / "receipt.json").open("x") as stream:
        json.dump(receipt, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(receipt["status"])


if __name__ == "__main__":
    raise SystemExit(main())
