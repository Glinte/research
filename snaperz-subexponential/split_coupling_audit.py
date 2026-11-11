"""Whole-domain finite checks for the coupling and its physical clock."""

import hashlib
import json
from pathlib import Path

from arithmetic_return_family import Family, inverse_sweep, tail_power, work_ledger
from recursive_invariant_obstruction import leading_one_return
from snaperz import states, sweep
from split_return import split_first_prime


def inverse_tail(state, exponent):
    tail = state[1:]
    for _ in range(exponent):
        tail = inverse_sweep(tail)
    return (state[0],) + tail


def sections(state):
    raw = inverse_tail(state, 2)
    d = (raw[0] + 1, 0) + raw[1:]
    c = (1,) + d
    tail = inverse_tail(state, 1)[1:]
    q = (state[0] + 2, 0, 0) + tail
    return d, c, q


def sector_controls(max_width=9):
    rows = []
    for n in range(2, max_width + 1):
        checked = gates = heads = zeros = 0
        for x in states(n):
            if x[0] != 1 and x[1] != 0:
                continue
            assert (x[0] == 1) != (x[1] == 0)
            ledger = work_ledger()
            y, _ = leading_one_return(x, ledger)
            assert (x[0] == 1) == (y[1] == 0)
            assert (x[1] == 0) == (y[0] == 1)
            assert len(split_first_prime(x)[0]) != len(split_first_prime(y)[0])
            checked += 1
            heads += x[0] == 1
            zeros += x[1] == 0
            gates += ledger['gate_evaluations']
        assert heads == zeros
        rows.append(dict(width=n, sector_states=checked, head_one_states=heads,
                         second_zero_states=zeros, return_evaluation_gates=gates))
    return rows


def coupling_controls(max_width=8):
    rows = []
    for m in range(1, max_width + 1):
        checked = gates = physical_sweeps = nonzero_corrections = 0
        corrections = {str(k): 0 for k in (-1, 0, 1)}
        for v in states(m):
            d, c, q = sections(v)
            assert sweep(c) == q
            # Two section decoders use three inverse tail sweeps each.
            # One phase-identity check above applies a full physical sweep.
            gates += 3 * max(0, m - 2) + (m + 1)
            ledger = work_ledger()
            following, t1 = leading_one_return(d, ledger)
            following, t2 = leading_one_return(following, ledger)
            assert following[1] == 0
            actual = tail_power((following[0] - 1,) + following[2:], 2, ledger)
            expected, duration = Family(3, 1).step(v, ledger)
            assert actual == expected and t1 + t2 == duration == v[0] + 4
            d_next, c_next, q_next = sections(expected)
            gates += 3 * max(0, m - 2) + ledger['gate_evaluations']
            assert following == d_next
            a, b, count_c, count_q = c, q, 0, 0
            leading_one_times = []
            for t in range(duration):
                if a[0] == 1:
                    leading_one_times.append(t)
                if t:
                    assert not (b[0] >= 3 and b[1:3] == (0, 0))
                count_c += a[-1]
                count_q += b[-1]
                a, b = sweep(a), sweep(b)
                physical_sweeps += 2
                gates += 2 * (m + 1)
            assert leading_one_times == [0, t1]
            assert a == c_next and b == q_next
            correction = c_next[-1] - c[-1]
            assert count_q == count_c + correction
            nonzero_corrections += correction != 0
            corrections[str(correction)] += 1
            checked += 1
        rows.append(dict(reduced_width=m, physical_width=m + 2, reduced_states=checked,
                         verification_gates=gates, physical_replay_sweeps=physical_sweeps,
                         nonzero_parity_boundary_corrections=nonzero_corrections,
                         correction_histogram=corrections))
    return rows


def main():
    here = Path(__file__).resolve().parent
    sector, coupled = sector_controls(), coupling_controls()
    sources = ('split_coupling_audit.py', 'test_split_coupling.py', 'split-return-coupling.md',
               'split_return.py', 'arithmetic_return_family.py',
               'recursive_invariant_obstruction.py', 'snaperz.py')
    print(json.dumps(dict(
        scope='The canonical F orbit alternates coupling transitions; two-step elimination recovers the existing arithmetic family.',
        sector_controls=sector, coupling_controls=coupled,
        totals=dict(sector_states=sum(r['sector_states'] for r in sector),
                    reduced_states=sum(r['reduced_states'] for r in coupled),
                    gates=sum(r['return_evaluation_gates'] for r in sector)
                          + sum(r['verification_gates'] for r in coupled),
                    physical_replay_sweeps=sum(r['physical_replay_sweeps'] for r in coupled),
                    nonzero_boundary_corrections=sum(r['nonzero_parity_boundary_corrections'] for r in coupled),
                    canonical_period_traversals=0),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources}), indent=2))


if __name__ == '__main__':
    main()
