"""Exact fibre/history compatibility, its separated rank, and compact product.

These are uniform finite-excursion interfaces, not a canonical counter.
The rank certificate uses real physical readouts of the witness family;
no numerical rank estimate or assumption about canonical periods is used.
"""

from math import comb

from fibre_readout import PackedFibre
from mass_prefix import partial_sweep, project
from snaperz import sweep


def physical_controls(state, retained, steps):
    """Observe actual distinct A/P decisions; reject ambiguous labels."""
    if type(steps) is not int or steps < 0:
        raise ValueError("nonnegative integer step count required")
    state = tuple(state)
    word, partial_gates = [], 0
    for _ in range(steps):
        before = project(state, retained)
        ordinary, held = sweep(before), partial_sweep(before)
        if ordinary == held:
            raise ValueError("the projected A/P choice is not distinguishable")
        partial_gates += max(i for i, value in enumerate(before) if value)
        state = sweep(state)
        after = project(state, retained)
        if after not in (ordinary, held):
            raise AssertionError("mass-prefix successor theorem failed")
        word.append(int(after == ordinary))
    return tuple(word), {
        "physical_sweeps": steps,
        "physical_gates": steps * (len(state) - 1),
        "projected_ordinary_gates": steps * (retained - 1),
        "projected_partial_gates": partial_gates,
    }


def bits(code, length):
    if (type(length) is not int or length < 0 or type(code) is not int or
            not 0 <= code < 1 << length):
        raise ValueError("nonnegative fixed-width binary code required")
    return tuple((code >> i) & 1 for i in range(length))


def product_compatibility(left, right):
    """An exact arithmetic formula with one factor per bit, over any field.

    The implementation evaluates integers; its intermediate values on bits
    are always zero or one. The formula remains valid after reduction in
    any characteristic, including two.
    """
    left, right = tuple(left), tuple(right)
    if len(left) != len(right) or any(type(b) is not int or b not in (0, 1)
                                    for b in left + right):
        raise ValueError("two equal-length binary words required")
    answer = 1
    for x, y in zip(left, right):
        answer *= 1 - x - y + 2 * x * y
    return answer


def partial_compatibility_count(length, observations):
    """Count witness words satisfying supplied control queries, without a table.

    Observations may arrive in any order or repeat. This count refers only
    to the certified r-step witness family, not arbitrary later resets.
    """
    if type(length) is not int or length < 0:
        raise ValueError("nonnegative integer length required")
    required = {}
    consistent = True
    for index, value in observations:
        if (type(index) is not int or not 0 <= index < length or
                type(value) is not int or value not in (0, 1)):
            raise ValueError("invalid indexed bit observation")
        if index in required and required[index] != value:
            consistent = False
        required[index] = value
    return (1 << (length - len(required))) if consistent else 0


def monomial_count(features, degree):
    if any(type(v) is not int or v < 0 for v in (features, degree)):
        raise ValueError("nonnegative integer feature count and degree required")
    return comb(features + degree, degree)


def minimum_degree(length, features):
    """Smallest degree whose monomial capacity can reach rank 2^length.

    This is a necessary capacity bound, not a decoder construction.
    """
    if type(length) is not int or length < 1 or type(features) is not int or features < 1:
        raise ValueError("positive integer length and feature count required")
    target = 1 << length
    low, high = 0, 1
    while monomial_count(features, high) < target:
        high *= 2
    while low + 1 < high:
        middle = (low + high) // 2
        if monomial_count(features, middle) >= target:
            high = middle
        else:
            low = middle
    return high


def rank_certificate(retained, removed, max_words=1024):
    """Verify distinct literal readouts; they certify an identity minor."""
    prototype = PackedFibre(retained, removed, 0)
    length, seen = prototype.length, set()
    size = 1 << length
    if type(max_words) is not int or max_words < size:
        raise ValueError("the explicit audit exceeds its word budget")
    work = dict(physical_sweeps=0, physical_gates=0,
                projected_ordinary_gates=0, projected_partial_gates=0)
    for code in range(size):
        witness = PackedFibre(retained, removed, code)
        word, cost = physical_controls(witness.physical_at(0), retained, length)
        assert word == bits(code, length)
        seen.add(word)
        for key in work:
            work[key] += cost[key]
    assert len(seen) == size
    return {"retained": retained, "removed": removed, "physical_width": retained + removed,
            "readout_steps": length, "identity_minor_order": size,
            "rank_over_every_field": size, "boolean_rectangle_cover": size,
            "literal_distinct_readouts": len(seen), "work": work}
