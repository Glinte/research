from random import Random

from rotor_clock_obstruction import (AUXILIARY_BITS, RELATION, canonical_boundaries,
                                     phase_assignment, separated_relation_balances)
from snaperz import sweep


def test_primitive_canonical_boundary_cycle():
    rows = canonical_boundaries()
    assert len(rows) == len(set(rows)) == 10
    for t in range(0, 10, 2):
        assert sweep(rows[t][0]) == rows[(t + 2) % 10][0]
    assert rows[1] == ((2, 1, 0), 1)
    assert rows[2] == ((2, 1, 0), 0)
    assert rows[3] == ((1, 2, 0), 1)
    assert rows[8] == ((1, 2, 0), 0)


def test_relation_survives_arbitrary_separate_encodings():
    assert separated_relation_balances()
    rows = canonical_boundaries()
    rng = Random(50)
    for _ in range(100):
        # No assumptions about how complicated the data or clock code is.
        data = {s: tuple(rng.randrange(2) for _ in range(80)) for s, _ in rows}
        clocks = [tuple(rng.randrange(2) for _ in range(20)) for _ in range(2)]
        memories = [data[s] + clocks[c] for s, c in rows]
        assert all(sum(coefficient * memories[t][bit] for t, coefficient in RELATION) == 0
                   for bit in range(100))
    time_sum = sum(t * c for t, c in RELATION)
    assert time_sum == 4
    assert time_sum % len(rows) != 0


def test_auxiliary_bit_removes_this_specific_affine_relation():
    assert phase_assignment() == tuple(range(10))
    assert sum(c * AUXILIARY_BITS[t] for t, c in RELATION) == 1
