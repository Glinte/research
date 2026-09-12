"""A canonical length-three witness against separated data/clock encodings.

The infinite-class proof is in round50.md. This module checks the finite
orbit, its affine memory relation, and one auxiliary-bit phase assignment.
It is not a Snaperz-to-ARRIVAL encoding.
"""

RELATION = ((1, 1), (2, -1), (3, -1), (8, 1))
AUXILIARY_BITS = (0, 0, 0, 0, 0, 1, 1, 1, 1, 0)


def canonical_boundaries():
    """One complete orbit, sampled after every raw gate, including its clock."""
    state, clock = (3, 0, 0), 0
    start = (state, clock)
    rows = []
    while (state, clock) not in rows:
        rows.append((state, clock))
        a = list(state)
        if a[clock] == 1:
            a[clock], a[clock + 1] = a[clock] + a[clock + 1], 0
        elif a[clock] >= 2:
            a[clock] -= 1
            a[clock + 1] += 1
        state, clock = tuple(a), 1 - clock
    assert (state, clock) == start
    return tuple(rows)


def separated_relation_balances():
    """The signed counts of each whole data state and each clock value cancel."""
    rows = canonical_boundaries()
    data, clock = {}, {}
    for t, coefficient in RELATION:
        state, phase = rows[t]
        data[state] = data.get(state, 0) + coefficient
        clock[phase] = clock.get(phase, 0) + coefficient
    return all(x == 0 for x in data.values()) and all(x == 0 for x in clock.values())


def phase_assignment():
    """An auxiliary bit repairs this necessary phase-charge condition only."""
    return tuple((2 * (state[1] + state[2]) + 9 * clock + 4 * auxiliary) % 10
                 for (state, clock), auxiliary in zip(canonical_boundaries(), AUXILIARY_BITS))


if __name__ == '__main__':
    import json

    print(json.dumps({
        'canonical_boundaries': canonical_boundaries(),
        'primitive_boundary_period': len(canonical_boundaries()),
        'separated_relation': RELATION,
        'data_and_clock_marginals_cancel': separated_relation_balances(),
        'relation_time_sum': sum(t * c for t, c in RELATION),
        'auxiliary_boundary_bits': AUXILIARY_BITS,
        'auxiliary_phase_charges_mod_10': phase_assignment(),
    }, indent=2))
