"""Exact finite witnesses beyond the cap-four sector theorem.

This audit replays supplied short cycles. It does not enumerate the cap-five
domain or claim a uniform upper bound on its periods.
"""

from collections import Counter
import hashlib
import json
from math import lcm
from pathlib import Path

from local_score_obstruction import sector
from scalar_counter import _advance
from sixteen_section import is_catalan
from snaperz import sweep


ROOTS = {
    4: (1, 3, 1, 1, 0, 0),
    18: (1, 1, 3, 1, 0, 2, 1, 3, 3, 3, 0, 2, 0, 2)+(0,)*8,
    30: (1, 1, 3, 1, 0, 2, 0, 2, 0, 0),
    60: (1, 1, 3, 1, 0, 2, 0, 2, 1, 1, 0, 0),
}
HEAD = ((1, 1, 3), (2, 0, 2), (1, 3, 0),
        (4, 0, 0), (3, 1, 0), (2, 1, 3))
FLUX = (1, 0, 0, 0, -2, 1)
MASKS = (42, 63, 21, 63, 4, 63)


def certify(root, period, work):
    assert is_catalan(root) and sector(root) == 0
    orbit, source = [], list(root)
    for phase in range(period):
        state = tuple(source)
        assert max(state) <= 5 and state[-1] == 0
        assert sector(state) == phase % 2
        orbit.append(state)
        _advance(source)
        work['source_sweeps'] += 1
        work['source_gates'] += len(root)-1
        assert tuple(source) == sweep(state)
        work['cross_check_sweeps'] += 1
        work['cross_check_gates'] += len(root)-1
    assert tuple(source) == root and len(set(orbit)) == period
    return orbit


def verify_driven_tail(orbit, work):
    """Check the exact six-phase incoming flux without simulating the head."""
    source = list(orbit[0][3:])
    for time, state in enumerate(orbit):
        phase = time % 6
        assert state[:3] == HEAD[phase] and tuple(source) == state[3:]
        assert MASKS[phase] & (1 << source[0])
        source[0] += FLUX[phase]
        assert source[0] >= 0
        _advance(source)
        work['driven_tail_sweeps'] += 1
        work['driven_tail_gates'] += len(source)-1
        assert tuple(source) == orbit[(time+1) % len(orbit)][3:]
    return dict(head_period=6, six_step_tail_period=len(orbit)//6,
                fourth_cell_at_six_step_returns=[state[3] for state in orbit[::6]])


def main():
    work = Counter()
    orbits = {period: certify(root, period, work) for period, root in ROOTS.items()}
    records = []
    for period, orbit in orbits.items():
        record = dict(root=ROOTS[period], width=len(ROOTS[period]), period=period,
                      maximum_occupancy=max(map(max, orbit)), terminal_visits=0,
                      orbit=orbit)
        if period != 4:
            record['driven_tail'] = verify_driven_tail(orbit, work)
        records.append(record)

    # Silent even-width sector blocks concatenate without boundary updates.
    periods = (4, 18, 30)
    product_root = sum((ROOTS[p] for p in periods), ())
    product_period = lcm(*periods)
    product_orbit = certify(product_root, product_period, work)
    for time, state in enumerate(product_orbit):
        assert state == sum((orbits[p][time % p] for p in periods), ())
    assert len(product_root) == 38 and product_period == 180

    here = Path(__file__).parent
    sources = ('sector_cap_five_witnesses.py', 'sector-cap-five-witnesses.md',
               'local_score_obstruction.py', 'scalar_counter.py',
               'sixteen_section.py', 'snaperz.py')
    result = dict(scope='Explicit native cap-five cycles; no period upper bound',
                  witnesses=records,
                  silent_product=dict(root=product_root, width=len(product_root),
                                      primitive_period=product_period,
                                      maximum_occupancy=5, terminal_visits=0),
                  work=dict(work),
                  discovery='Exploratory capped-sector censuses through width 22, a repeated width-22 witness extraction, local-graph probes, and a 3360-input template probe preceded this finite-witness audit; none of that search work is included in the validation totals.',
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    (here/'results'/'sector-cap-five-witnesses.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(witnesses=[{k: v for k, v in r.items() if k != 'orbit'}
                                    for r in records],
                         silent_product=result['silent_product'], work=dict(work)), indent=2))


if __name__ == '__main__':
    main()
