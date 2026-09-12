"""Reproduce the finite phase-selection proof using two evaluation paths.

Compiles phase69.cpp in a temporary directory, compares every JSON record
from the return formula with full scalar first returns, then checks the
reflection factorization and derives the primitive period. This is a
computer-assisted finite proof, not a subexponential algorithm.
"""

import argparse
import json
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

from cut_reflection import certify_cut, reflection
from sixteen_section import advance, certify_prefix_identity, is_catalan
from snaperz import sweep


def small_cycle(n):
    root = (1,) * n
    x, cycle = root, []
    while True:
        cycle.append(x)
        x = sweep(x)
        if x == root:
            return cycle


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def assess_computed_rows(rows):
    """Check consequences of freshly computed rows; not a standalone verifier."""
    assert [row["phase"] for row in rows] == [-1] + list(range(129))
    assert all(is_catalan(row["state"]) for row in rows)
    certify_prefix_identity()
    cycle = small_cycle(13)
    assert len(cycle) == 129
    phases = {x: i for i, x in enumerate(cycle)}
    start = tuple(rows[0]["state"])
    prefix = start[:56]
    assert start[:16] == (1,) * 16 and start[56:] == cycle[23]
    assert prefix.index(0) == 26
    assert rows[0]["sweeps"] == 366482

    # These checks use only the fixed prefix and certify all Catalan
    # tails of length 13, not just the 129 canonical phases.
    factor = certify_cut(prefix, 13, 93)
    target_prefix = factor["final_prefix"]
    assert target_prefix[:16] == (1,) * 16 and target_prefix.index(0) == 26
    for n in (13, 56, 69):
        root = (n,) + (0,) * (n - 1)
        assert reflection(root) == root
    assert reflection((1,) * 13) == cycle[105]

    clean, on_cycle, right_depth, equal, survivors = [], [], [], [], []
    for row in rows[1:]:
        q = row["phase"]
        x = prefix + cycle[q]
        y = tuple(row["state"])
        target = target_prefix + cycle[(69 - q) % 129]
        assert advance(reflection(x), 93) == target
        if row["first_bad_return"] == 0:
            survivors.append(q)
        if sum(y[:56]) == 56:
            clean.append(q)
            if y[56:] in phases:
                on_cycle.append([q, phases[y[56:]]])
        if y.index(0) == 26:
            right_depth.append(q)
        if y == target:
            equal.append(q)

    assert survivors == [19, 21, 23, 25]
    assert on_cycle == [[23, 46], [25, 62], [108, 63]]
    assert right_depth == [23, 68]
    assert set(clean) & set(right_depth) == {23}
    assert equal == [23]

    a, b = rows[0]["sweeps"], rows[24]["sweeps"]
    assert b == 392004
    # K(E_69)=A^-136(E_69). From A^(a+b)E=A^93 K(A^a E),
    # moving both sides gives this positive return exponent.
    period = 2 * a + b + 136 - 93
    assert period == 353 * 3187 and prime(353) and prime(3187)
    root = (1,) * 69
    witnesses = {}
    for divisor in (353, 3187):
        x = advance(root, period // divisor)
        assert x != root
        witnesses[str(period // divisor)] = x
    assert period % 2 == 1
    return {"checkpoint_sweeps": a, "middle_sweeps": b,
            "period": period, "epsilon": 0, "pulses": period - 68,
            "surviving_good_prefix": survivors, "clean_phases": clean,
            "canonical_tail_endpoints": on_cycle,
            "depth_26_phases": right_depth, "reflection_solutions": equal,
            "prefix": prefix, "reflected_section_prefix": target_prefix,
            "primitive_period_witnesses": witnesses}


def main():
    if not __debug__:
        raise RuntimeError("proof checks require Python assertions to be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="save the verified JSONL rows")
    args = parser.parse_args()
    source = Path(__file__).with_name("phase69.cpp")
    with tempfile.TemporaryDirectory(prefix="snaperz-phase69-") as tmp:
        exe = str(Path(tmp) / "phase69")
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", exe],
                       check=True, timeout=60)
        formula = subprocess.check_output([exe], timeout=120)
        literal = subprocess.check_output([exe, "--literal"], timeout=120)
    if formula != literal:
        raise AssertionError("the return formula and literal section evaluations disagree")
    rows = [json.loads(line) for line in formula.splitlines()]
    summary = assess_computed_rows(rows)
    summary["literal_and_formula_rows_identical"] = True
    if args.output:
        args.output.write_bytes(formula)
        args.output.with_suffix(".summary.json").write_text(
            json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k not in
                      ("prefix", "reflected_section_prefix", "primitive_period_witnesses")},
                     indent=2))


if __name__ == "__main__":
    main()
