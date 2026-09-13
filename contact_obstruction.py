"""Exact contact lifetimes and the bulk test for front extinction.

These are proof audits, not a claim of permanent-front positivity.
"""

import json
from pathlib import Path

from snaperz import states
from transposed_caps import Lasso, canonical_lassos, extend, opposite_inverse, scan


def terminal_wait(x, limit):
    """First t>=1 with F^t(x)[-1]=1, within an explicit search budget."""
    seed = x
    for t in range(1, limit + 1):
        x = opposite_inverse(x)
        if x[-1] == 1:
            return dict(status='hit', steps=t, state=x)
        if x == seed:
            return dict(status='zero-terminal cycle', steps=t, state=x)
    return dict(status='budget exhausted', steps=limit, state=x)


def cycle_catalog(n):
    """Map every Catalan state to its next terminal-one time and period."""
    catalog = {}
    for seed in states(n):
        if seed in catalog:
            continue
        cycle, x = [], seed
        while True:
            cycle.append(x)
            x = opposite_inverse(x)
            if x == seed:
                break
        period = len(cycle)
        terminal = [i for i, x in enumerate(cycle) if x[-1] == 1]
        if not terminal:
            catalog.update((x, (None, period)) for x in cycle)
            continue
        next_terminal = terminal[0] + period
        for i in range(period - 1, -1, -1):
            catalog[cycle[i]] = (next_terminal - i, period)
            if cycle[i][-1] == 1:
                next_terminal = i
    return catalog


def zero_delay(parent):
    """Whether a normalized positive-front lasso loses one transient cell.

    A driver lap has image size at most two. The entering carry is
    already periodic exactly when two laps return it to itself.
    """
    if not parent.mu:
        raise ValueError('positive parent preperiod required')
    _, a = scan(parent.prefix[0], parent.prefix[1:])
    _, b = scan(a, parent.cycle)
    _, c = scan(b, parent.cycle)
    return c == a


def extinction(parent):
    """Exact one-step extinction test for a normalized admissible lasso."""
    return parent.mu == 1 and zero_delay(parent)


def coherent_reentry():
    """A fixed initial stream; no replacement of its tail during evolution."""
    current = Lasso((), (1, 1, 1, 3, 0, 0, 1, 1))
    trace = []
    for t in range(108):
        trace.append(dict(step=t, mu=current.mu, rho=current.rho,
                          prefix=current.prefix, cycle=current.cycle))
        current = extend(current).child
    return trace


def audit(max_size=8, max_width=5000):
    catalogs = {n: cycle_catalog(n) for n in range(1, max_size + 1)}
    checked = ended = 0
    small_transients = []
    forbidden = sum(wait is None for c in catalogs.values() for wait, _ in c.values())
    previous = None
    for m, current in enumerate(canonical_lassos(max_width)):
        child = extend(current).child if m < max_width else None
        if m >= 436 and 0 < current.mu <= 3:
            _, a = scan(current.prefix[0], current.prefix[1:])
            _, b = scan(a, current.cycle)
            _, c = scan(b, current.cycle)
            last = max(i for i, v in enumerate(current.cycle) if v)
            q = current.cycle[last] - (current.rho - 1 - last)
            small_transients.append(dict(width=m, prefix=current.prefix,
                                         cycle=current.cycle, entry_carry=a,
                                         one_lap=b, two_laps=c,
                                         periodic_envelope=[max(q - 1, 0), max(q, 0)]))
        for n, catalog in catalogs.items():
            p = tuple(current.at(i) for i in range(n))
            if p not in catalog:
                continue
            wait, _ = catalog[p]
            assert wait is not None
            checked += 1
            if previous is None:
                assert p[-1] == 1
            else:
                old = tuple(previous.at(i) for i in range(n))
                if old not in catalog:
                    assert p[-1] == 1  # a new contact episode
            if m < max_width:
                q = tuple(child.at(i) for i in range(n))
                if wait == 1:
                    assert sum(q) == n + 1
                    ended += 1
                else:
                    assert q == opposite_inverse(p)
        previous = current

    snapshot = json.loads(Path('results/round54-caps.json').read_text())['snapshots']['250000']
    prefix = tuple(snapshot['prefix'][:56])
    prediction = terminal_wait(prefix, 200000)
    assert prediction['status'] == 'hit' and prediction['steps'] == 116776
    reentry = coherent_reentry()
    assert all(row['rho'] == 8 for row in reentry)
    assert [row['step'] for row in reentry if row['mu'] == 0] == [0, 1, 107]
    return dict(max_size=max_size, max_width=max_width,
                catalog_states=sum(map(len, catalogs.values())),
                zero_terminal_states=forbidden, canonical_contact_checks=checked,
                observed_episode_ends=ended,
                small_transients_from_width_436=small_transients,
                contact_prediction=dict(width=250000, contact=56, prefix=prefix,
                                        first_loss_width=366776, **prediction),
                coherent_reentry=reentry,
                scope='Contact-episode theorem and extinction tests; permanence remains open')


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
