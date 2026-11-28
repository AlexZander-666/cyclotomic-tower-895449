#!/usr/bin/env python3
"""Bind the oriented arithmetic and the standard ideal table in one receipt."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

EXPECTED_COUNTS = {"1": 1, "3": 8, "4": 72, "5": 162, "6": 486}


def digest(path):
    with path.open("rb") as handle:
        digest = sha256()
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, status):
    item = json.loads(path.read_text())
    require(item.get("status") == status and item.get("exit_code") == 0,
            f"{status} was not verified: {path}")
    return item


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    parameters = out / "input.json"
    ring = out / "ring" / "receipt.json"
    rep = out / "representatives" / "receipt.json"
    old = out / "control-F4" / "receipt.json"
    data = read(parameters, "SEXTIC_G1_BETA_KAPPA_EXACT")
    arithmetic = read(ring, "SEXTIC_EXACT_RING_CHECKED")
    representatives = read(rep, "SEXTIC_STANDARD_HNFS_CHECKED")
    control = read(old, "SEXTIC_EXACT_RING_CHECKED")
    candidate_hash = digest(args.candidate)
    require(arithmetic["prepared_sha256"] == digest(parameters)
            and arithmetic["candidate_sha256"] == candidate_hash
            and arithmetic["layer"] == 6 and arithmetic["power"] == 27
            and arithmetic["absolute_degree"] == 1458
            and arithmetic["relative_norm_G_low_cubic"] == data["expected_relative_norm_G"]
            and arithmetic["raw_relative_unit_norm"] == data["raw_quotient_norm"]
            and arithmetic["normalization"] == {"a": 7, "b": -1, "relative_norm": 1}
            and arithmetic["actual_raw_trace_denominator"] == arithmetic["actual_normalized_trace_denominator"] == 1
            and arithmetic["conjugate_trace_denominators"] == [269**27] * 2,
            "arithmetic receipt lacks an exact oriented F6 certificate")
    require(control["layer"] == 4 and control["power"] == 9
            and control["conjugate_trace_denominators"] == [125623**9] * 2,
            "the positive and wrong-orientation F4 controls did not replay")
    require(representatives["checked_standard_ideal_hnfs"] == 729
            and representatives["new_hnfs"] == representatives["conjugate_replacements_rejected"] == 486
            and representatives["expected_if_oriented_G_certified"] == EXPECTED_COUNTS,
            "standard representative counts differ")
    for name, expected in representatives["files"].items():
        require(digest(rep.parent / name) == expected, f"standard ideal byte drift: {name}")
    for path, packet in ((ring, arithmetic), (old, control)):
        for phase, hashes in packet["logs"].items():
            for stream in ("stdout", "stderr"):
                require(digest(path.parent / f"{phase}.{stream}") == hashes[f"{stream}_sha256"],
                        f"arithmetic log drift: {path} {phase}.{stream}")
    packet = {
        "status": "INDEPENDENT_SEXTIC_SIXTH_CHECKED",
        "exit_code": 0,
        "candidate_sha256": candidate_hash,
        "artifacts": {str(path.relative_to(out)): digest(path) for path in (parameters, ring, rep, old)},
        "G6_generates": "g1 O_F6 in the oriented sextic ideal basis",
        "arithmetic": arithmetic,
        "standard_ideal_hnfs": 729,
        "new_at_layer_6": 486,
        "new_minimal_degree": 1458,
        "kernels_by_layer": {"1": 1, "2": 1, "3": 9, "4": 81, "5": 243, "6": 729},
        "first_principal_layer_counts": EXPECTED_COUNTS,
        "representatives_sha256": representatives["files"]["representatives.csv"],
        "scope": "all standard ideals in the certified 3-primary group of the sextic source F1",
    }
    with (out / "receipt.json").open("x") as handle:
        json.dump(packet, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(packet["status"], flush=True)


if __name__ == "__main__":
    main()
