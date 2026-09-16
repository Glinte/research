"""Reconstruct canonical cap data; long runs are diagnostics, not proofs."""

import argparse
from collections import Counter
import json
from pathlib import Path
from time import perf_counter

from transposed_caps import (Lasso, direct_carrier_lasso, extend, is_catalan,
                             opposite_inverse)


def audit(max_width, full_checks=5000):
    started = perf_counter()
    current = Lasso((), (1,))
    onsets = [dict(width=0, period=1)]
    snapshots, changes = {}, Counter()
    minimum_mu = None
    checked = direct_checked = 0
    first_transient = None
    for m in range(1, max_width + 1):
        transition = extend(current)
        child = transition.child
        if child.rho != current.rho:
            onsets.append(dict(width=m, period=child.rho))
        if child.mu and first_transient is None:
            first_transient = m
        if m >= 436:
            minimum_mu = child.mu if minimum_mu is None else min(minimum_mu, child.mu)
        if m <= 64 or m in (435, 436, 451, 452, 500):
            direct, mu, rho = direct_carrier_lasso(m)
            assert child == direct and (child.mu, child.rho) == (mu, rho)
            direct_checked += 1
        if current.mu:
            a, w = transition.entry_carry, transition.sync_word
            assert 0 <= transition.sync_delay <= current.rho
            old_size, new_size = sum(current.prefix), sum(child.prefix)
            assert new_size - old_size == sum(w) - a
            changes['equal' if old_size == new_size else 'shrink' if new_size < old_size else 'grow'] += 1
            if sum(w) <= a:
                b = sum(w)
                assert w == (1,) * b + (0,) * (len(w) - b)
                if b < a:
                    assert len(w) == b
            if m <= full_checks or m in (246200, 250000, max_width):
                old_cap, new_cap = current.cap, child.cap
                assert is_catalan(old_cap) and is_catalan(new_cap)
                assert current.h == current.cycle_depth and child.h == child.cycle_depth
                r = current.h - a + 1
                assert r >= 0
                assert opposite_inverse(old_cap) == transition.common_output + (1,) * a + (0,) * r
                if new_size <= old_size:
                    assert new_cap == transition.common_output + (1,) * sum(w) + (0,) * r
                if new_size == old_size:
                    assert new_cap == opposite_inverse(old_cap)
                checked += 1
        if m in (435, 436, 451, 452, 500, 1000, 10000, 246200, 250000, max_width):
            snapshots[str(m)] = dict(mu=child.mu, rho=child.rho, h=child.h,
                                     cap_size=len(child.cap), prefix=child.prefix, cycle=child.cycle)
        current = child
    return dict(max_width=max_width, first_transient_width=first_transient,
                period_onsets=onsets, minimum_mu_from_436=minimum_mu,
                positive_parent_transitions=dict(changes), full_cap_checks=checked,
                direct_state_orbit_comparisons=direct_checked, snapshots=snapshots,
                elapsed_seconds=perf_counter() - started,
                scope='Finite reconstruction; does not prove the permanent front')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--width', type=int, default=5000)
    parser.add_argument('--full-checks', type=int, default=5000)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.width < 1 or args.full_checks < 0:
        parser.error('positive width and nonnegative full-checks required')
    result = audit(args.width, args.full_checks)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps({k: v for k, v in result.items() if k != 'snapshots'}, indent=2))
    else:
        print(json.dumps(result, indent=2))
