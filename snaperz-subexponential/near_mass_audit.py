"""Bounded experiments at growing width and mass M=width+d.

The alternate discovery policy remembers several previous occurrences of a
coarse state. It can try an older motif when the latest occurrence fails;
every successful jump still uses the existing exact guarded-loop proof.
No bound uniform in width is claimed.
"""

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path
from time import perf_counter

from affine_return_acceleration import Single, accelerated_count, certify_loop
from return_residue_formula import certificate, certify
from snaperz import sweep
from verify_return_certificate import verify
from weighted_return import asymptotic_trace, return_step


def multiple_candidate_count(width, mass=None, max_explicit=20000,
                             max_cycle=2048, candidates_per_key=8,
                             max_candidates=5000):
    """Try older matching motifs, with explicit execution and proof budgets."""
    mass = width if mass is None else mass
    if (width < 3 or mass < 2 or min(max_explicit, max_cycle,
                                   candidates_per_key, max_candidates) < 1):
        raise ValueError("invalid width, mass, or budget")
    root = (mass - 2,) + (0,) * (width - 2)
    current, elapsed = root, 0
    blocks, history = [], []
    recent = defaultdict(lambda: deque(maxlen=candidates_per_key))
    stats = {"explicit_returns": 0, "skipped_returns": 0, "jumps": 0,
             "proof_gate_evaluations": 0, "proof_return_evaluations": 0,
             "candidates": 0, "older_candidates": 0, "rejections": {}}
    while stats["explicit_returns"] < max_explicit:
        key = (min(current[0], width - 3),) + tuple(min(a, 2) for a in current[1:])
        jump = None
        for rank, previous in enumerate(reversed(recent[key])):
            steps = len(history) - previous
            if steps > max_cycle or stats["candidates"] >= max_candidates:
                break
            stats["candidates"] += 1
            stats["older_candidates"] += int(rank > 0)
            jump = certify_loop(history[previous], current, steps, root, stats)
            if jump is not None:
                block, current = jump
                blocks.append(block)
                elapsed += block.duration
                stats["jumps"] += 1
                stats["skipped_returns"] += steps * block.repetitions
                history, recent = [], defaultdict(lambda: deque(maxlen=candidates_per_key))
                break
        if jump is not None:
            if current == root:
                break
            continue
        recent[key].append(len(history))
        history.append(current)
        after, duration = return_step(current)
        blocks.append(Single(current, duration))
        elapsed += duration
        stats["explicit_returns"] += 1
        current = after
        if current == root:
            break
    stats["candidate_budget_exhausted"] = stats["candidates"] >= max_candidates
    if current != root:
        return {"status": "return_limit", "width": width, "mass": mass,
                "elapsed_sweeps": elapsed, "statistics": stats}
    midpoint = None
    if elapsed % 2 == 0:
        remaining = elapsed // 2
        for block in blocks:
            if remaining < block.duration:
                midpoint = block.at(remaining)
                break
            remaining -= block.duration
        assert midpoint is not None
    result = {"status": "exact", "width": width, "mass": mass,
              "period": elapsed, "midpoint": midpoint, "statistics": stats}
    if width == mass:
        epsilon = int(midpoint is not None and midpoint[-1] > 0)
        result.update({"epsilon": epsilon,
                       "pulses": (1 + epsilon) * elapsed - width + 1})
    return result


def literal_check(result):
    """Check the claimed first return and midpoint using literal sweeps."""
    root = (result["mass"],) + (0,) * (result["width"] - 1)
    current, midpoint = root, None
    for time in range(1, result["period"] + 1):
        current = sweep(current)
        if result["period"] % 2 == 0 and time == result["period"] // 2:
            midpoint = current
        if current == root:
            assert time == result["period"], "the period is not primitive"
            break
    assert current == root
    assert midpoint == result["midpoint"]
    return {"literal_sweeps": result["period"], "period_and_midpoint_agree": True}


def chamber_summary(width, mass, max_explicit):
    result = certify(width, mass, max_explicit=max_explicit, max_cycle=256)
    if result["status"] == "certified":
        result["independent_verification"] = verify(certificate(result))
        result["blocks"] = len(result["blocks"])
        low, high = result["quotient_min"], result["quotient_max"]
        result["chamber_kind"] = ("unbounded" if high is None else
                                  "singleton" if high == low else "finite_interval")
        result["minimum_mass"] = result["modulus"] * low + result["residue"]
        result["maximum_mass"] = (None if high is None else
                                  result["modulus"] * high + result["residue"])
    return result


def audit(output, section="all"):
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as stream:
        def emit(variant, run):
            start = perf_counter()
            result = run()
            result["seconds"] = round(perf_counter() - start, 6)
            result["variant"] = variant
            stream.write(json.dumps(result, sort_keys=True) + "\n")
            stream.flush()
            return result

        if section in ("all", "near"):
            for width in (*range(3, 51), 64, 80, 100, 128):
                for offset in (0, 1, 2, 4, 8):
                    result = emit("near_diagonal", lambda w=width, d=offset:
                                  accelerated_count(w, w + d, max_explicit=20000,
                                                    max_cycle=256))
                    if result["status"] == "exact" and result["period"] <= 100000:
                        emit("literal_crosscheck", lambda r=result:
                             {"width": r["width"], "mass": r["mass"], **literal_check(r)})
        if section in ("all", "older"):
            for width in (12, 15, 16, 24, 31, 33, 35, 37, 39, 40, 44, 50, 64):
                for offset in (0, 1, 2, 4, 8):
                    emit("older_motifs", lambda w=width, d=offset:
                         multiple_candidate_count(w, w + d))
            for width, mass in ((12, 1000), (12, 10**12), (15, 10**6)):
                emit("older_motifs_control", lambda w=width, m=mass:
                     multiple_candidate_count(w, m))
        if section in ("all", "chambers"):
            for width in (*range(3, 25), 31, 33):
                for offset in (0, 1, 2, 4, 8):
                    emit("near_chamber", lambda w=width, d=offset:
                         chamber_summary(w, w + d, max_explicit=10000))
        if section in ("all", "thresholds"):
            for width in (*range(3, 36), 40, 44, 50, 65):
                def uniform(w=width):
                    result = asymptotic_trace(w, max_returns=10000)
                    result.pop("states", None)
                    if "period" in result:
                        result["period"] = result["period"].json()
                        result["threshold_excess"] = result["min_mass"] - w
                    return result
                emit("asymptotic_threshold", uniform)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path("results/near-mass-audit.jsonl"))
    parser.add_argument("--section", choices=("all", "near", "older", "chambers", "thresholds"),
                        default="all")
    args = parser.parse_args()
    audit(args.output, args.section)
