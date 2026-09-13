"""Stress the cap-only firewall proposal with explicitly chosen bulk tails.

The tail is replaced at each step. This is an adversarial overapproximation,
not the canonical width evolution and not a counterexample to permanence.
"""

import json
from pathlib import Path

from snaperz import states
from transposed_caps import Lasso, extend, is_catalan, opposite_inverse, scan


def trailing_zeros(cap):
    return len(cap) - 1 - max(i for i, value in enumerate(cap) if value)


def adversarial_parent(cap):
    """A proper power-of-two-period lasso with this cap and sync delay zero."""
    if not cap or not is_catalan(cap):
        raise ValueError('nonempty Catalan cap required')
    h = trailing_zeros(cap)
    prefix = cap[:len(cap) - h]
    _, a = scan(prefix[0], prefix[1:])
    q = 1 << (h + 4).bit_length()  # least power of two >= h+5
    if a == h + 1:
        cycle = (0,) * h + (1,) * (q - h - 2) + (h + 2, 0)
    else:
        assert 0 <= a <= h
        padding = q - h - 3
        filler = (2, 0, 1) + (1,) * (padding - 3) if padding % 2 else (1,) * padding
        cycle = (0,) * h + (h - a + 1,) + filler + (a + 2, 0)
    assert len(cycle) == q
    parent = Lasso(prefix, cycle).normalized()
    assert parent.cap == cap and parent.h == parent.cycle_depth
    assert parent.rho & (parent.rho - 1) == 0
    return parent


def erosion_trace(cap):
    initial_size = len(cap)
    trace = []
    while cap:
        parent = adversarial_parent(cap)
        step = extend(parent)
        child = step.child
        assert step.sync_delay == 0
        assert len(child.cap) == len(cap) - step.entry_carry
        trace.append(dict(cap=cap, h=parent.h, entry_carry=step.entry_carry,
                          driver=parent.cycle, child_cap=child.cap))
        cap = child.cap
        assert len(trace) <= 2 * initial_size
    return trace


def audit(max_size=8, canonical_data=Path('results/round54-caps.json')):
    counts, total, maximum_steps = [], 0, 0
    for n in range(1, max_size + 1):
        count = 0
        for cap in states(n):
            trace = erosion_trace(cap)
            count += 1
            maximum_steps = max(maximum_steps, len(trace))
        total += count
        counts.append(dict(size=n, caps=count))

    snapshot = json.loads(canonical_data.read_text())['snapshots']['250000']
    cap = tuple(snapshot['prefix']) + (0,) * snapshot['h']
    assert sum(cap[:4026]) == 4026 and sum(cap[:4072]) == 4072
    seed = cap[4026:4072]
    assert is_catalan(seed)
    x, period, last_ones, last_positive_ones = seed, 0, 0, 0
    while True:
        last_ones += x[-1] == 1
        last_positive_ones += next(a for a in reversed(x) if a) == 1
        x = opposite_inverse(x)
        period += 1
        if x == seed:
            break
        if period >= 1_000_000:
            raise RuntimeError('factor did not close within the explicit audit budget')
    return dict(exhaustive_caps=total, counts=counts, maximum_erosion_steps=maximum_steps,
                small_example=erosion_trace((1, 3, 0, 0)),
                recovered_factor=dict(width=250000, left_contact=4026, right_contact=4072,
                    seed=seed, period=period, terminal_ones=last_ones,
                    last_positive_ones=last_positive_ones, forced_erosion=erosion_trace(seed)),
                scope='Chosen fresh tails; does not describe the canonical bulk trajectory')


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
