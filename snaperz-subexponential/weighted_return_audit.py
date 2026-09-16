"""Reproduce the three weighted-return variants, including failed cases."""

import argparse
import json
from pathlib import Path
from time import perf_counter

from affine_return_acceleration import accelerated_count
from return_residue_formula import certificate, certify
from verify_return_certificate import verify
from weighted_return import asymptotic_trace


def write_certificate(path, data):
    """Keep one section state per line so the arithmetic blocks are reviewable."""
    with path.open("w") as out:
        out.write("{\n")
        for key, value in data.items():
            if key != "blocks":
                out.write(f"  {json.dumps(key)}: {json.dumps(value)},\n")
        out.write('  "blocks": [\n')
        for index, block in enumerate(data["blocks"]):
            if block["kind"] == "single":
                out.write("    " + json.dumps(block))
            else:
                header = {k: v for k, v in block.items() if k != "prefixes"}
                out.write("    " + json.dumps(header)[:-1] + ', "prefixes": [\n')
                for phase, prefix in enumerate(block["prefixes"]):
                    out.write("      " + json.dumps(prefix))
                    out.write(",\n" if phase + 1 < len(block["prefixes"]) else "\n")
                out.write("    ]}")
            out.write(",\n" if index + 1 < len(data["blocks"]) else "\n")
        out.write("  ]\n}\n")


def audit(output, certificate_path):
    with output.open("w") as out:
        def emit(variant, run):
            start = perf_counter()
            result = run()
            result["seconds"] = round(perf_counter() - start, 6)
            result["variant"] = variant
            out.write(json.dumps(result, sort_keys=True) + "\n")
            out.flush()
            return result

        def uniform(width):
            result = asymptotic_trace(width, max_returns=3000)
            result.pop("states", None)
            if "period" in result:
                result["period"] = result["period"].json()
            return result

        for width in range(3, 33):
            emit("uniform_large_mass", lambda w=width: uniform(w))

        for width in (*range(3, 31), 31, 33, 35, 37, 39, 40, 44, 50):
            emit("canonical_guarded", lambda w=width: accelerated_count(
                w, max_explicit=10000, max_cycle=256))

        for width in (6, 10, 12, 15, 16):
            for mass in (100, 1000, 10**6, 10**12):
                emit("variable_mass_guarded", lambda w=width, m=mass: accelerated_count(
                    w, m, max_explicit=10000, max_cycle=256))

        def parametric(width, mass):
            result = certify(width, mass, max_explicit=5000)
            if result["status"] == "certified":
                plain = certificate(result)
                result["independent_verification"] = verify(plain)
                result["blocks"] = len(result["blocks"])
            return result

        samples = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
                   37, 73, 100, 129, 259, 260, 300, 481, 482, 517)
        for residue in samples:
            emit("residue_chambers", lambda r=residue: parametric(12, 51800000 + r))

        result = certify(12, 10**12)
        plain = certificate(result)
        plain["midpoint"] = {
            "block_index": 240, "offset": 3,
            "state": [[0, 1], [0, 1], [0, 1], [518, 251], [0, 0], [0, 0],
                      [0, 0], [0, 0], [0, 0], [0, 0], [0, 3], [0, 3]],
        }
        verified = verify(plain)
        write_certificate(certificate_path, plain)
        emit("saved_certificate", lambda: verified)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/weighted-return-variants.jsonl"))
    parser.add_argument("--certificate", type=Path, default=Path("results/weighted-width12-certificate.json"))
    args = parser.parse_args()
    audit(args.output, args.certificate)
