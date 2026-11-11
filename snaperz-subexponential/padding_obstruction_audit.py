"""Finite certificate for the positive-power padding obstruction.

Run with Python's standard library. This audits a local theorem, not a
canonical period algorithm; no orbit is enumerated.
"""

import json

from arithmetic_return_family import inverse_sweep
from exploratory_leads import end_zero_lift, signed_family_step
from snaperz import states, sweep


def cone_head(q):
    """Evaluate the triangular dependency cone with independent gate code."""
    row = [1] * (q + 1)
    gates = 0
    for _ in range(q):
        for j in range(len(row) - 1):
            left, right = row[j], row[j + 1]
            if left == 1:
                row[j], row[j + 1] = right + 1, 0
            elif left > 1:
                row[j], row[j + 1] = left - 1, right + 1
            gates += 1
        row.pop()
    return row[0], gates


def main():
    prefix_checks = 0
    for width in range(1, 8):
        for state in states(width):
            advanced = sweep(state)
            for k in range(1, width + 1):
                assert sum(advanced[:k]) <= sum(state[:k + 1])
                prefix_checks += 1

    cone_checks = 0
    for q in range(65):
        expected, _ = cone_head(q)
        for width in (q + 1, q + 2, q + 9):
            state = (1,) * width
            for _ in range(q):
                state = sweep(state)
            assert state[0] == expected
            assert expected <= q + 1
            cone_checks += 1

    def power(state, exponent):
        action = sweep if exponent >= 0 else inverse_sweep
        for _ in range(abs(exponent)):
            state = action(state)
        return state

    correction_checks = 0
    for width in range(1, 6):
        for state in states(width):
            for r in (1, 2, 4):
                for d in (-2, 0, 3):
                    for q in (-r, 0, 1, 5):
                        reduced = signed_family_step(state, d, 0)
                        corrected = end_zero_lift(reduced, r)
                        corrected = (corrected[0],) + power(corrected[1:], -d)
                        corrected = power(corrected, q + r)
                        corrected = (corrected[0],) + power(corrected[1:], d)
                        assert corrected == signed_family_step(
                            end_zero_lift(state, r), d, q)
                        correction_checks += 1

    head, gates = cone_head(435)
    assert head == 2
    records = []
    for width in (436, 437, 512, 1024):
        root = (width,) + (0,) * (width - 1)
        image = signed_family_step(root, 31, 435)
        assert image[0] == head
        records.append({"width": width, "head": image[0]})

    print(json.dumps({
        "scope": "local padding obstruction; no canonical period computed",
        "prefix_mass_checks": prefix_checks,
        "cone_comparisons": cone_checks,
        "correction_identity_checks": correction_checks,
        "q": 435,
        "stable_head": head,
        "stability_threshold_width": 436,
        "triangular_certificate_gate_evaluations": gates,
        "maximum_possible_direct_padding": head - 1,
        "literal_family_root_checks": records,
    }, indent=2))


if __name__ == "__main__":
    main()
