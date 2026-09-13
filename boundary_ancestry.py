"""Exact backward reconstruction of admissible carrier lassos.

The canonical stream has the empty all-ones seed. Other Catalan prefixes
followed by ones are different seeds, even when their later bulk agrees.
This supplies an exact reachability check with a finite budget, not a
bounded-size invariant or a fast pulse-counting algorithm.
"""

from transposed_caps import Lasso, is_catalan, scan


def require_admissible(lasso):
    if lasso != lasso.normalized():
        raise ValueError('a normalized lasso is required')
    if not is_catalan(lasso.cap) or lasso.h != lasso.cycle_depth:
        raise ValueError('an admissible Catalan stream is required')


def high_carry_sector(cycle):
    """Test sector (S): the last symbol and unique periodic carry are h+1."""
    driver = Lasso((), cycle)
    h = driver.cycle_depth
    return (cycle[-1] == h + 1
            and scan(h, cycle)[1] == h + 1
            and scan(h + 1, cycle)[1] == h + 1)


def predecessor(child):
    """Return the unique parent, or None for a Catalan-prefix/all-ones seed.

    Carries are recovered backwards through runs of output ones. A non-one
    output anchors the carry, so one cyclic backwards pass suffices.
    """
    require_admissible(child)
    u, cycle = child.prefix, child.cycle
    if cycle == (1,):
        return None

    rho = child.rho
    anchor = next(i for i, d in enumerate(cycle) if d != 1)
    cyclic_carry = [0] * rho
    cyclic_carry[anchor] = max(cycle[anchor] - 1, 0)
    for offset in range(1, rho):
        i = (anchor - offset) % rho
        d = cycle[i]
        cyclic_carry[i] = (cyclic_carry[(i + 1) % rho] + 1
                           if d == 1 else max(d - 1, 0))

    carries = [0] * (len(u) + 1)
    carries[-1] = cyclic_carry[0]
    for i in range(len(u) - 1, -1, -1):
        d = u[i]
        carries[i] = carries[i + 1] + 1 if d == 1 else max(d - 1, 0)

    def input_symbol(d, next_carry):
        return 0 if d == 1 else next_carry + int(d >= 2)

    prefix = (carries[0],) + tuple(
        input_symbol(d, carries[i + 1]) for i, d in enumerate(u))
    parent_cycle = tuple(input_symbol(d, cyclic_carry[(i + 1) % rho])
                         for i, d in enumerate(cycle))
    parent = Lasso(prefix, parent_cycle).normalized()
    require_admissible(parent)
    return parent


def ancestry(lasso, max_steps):
    """Inspect at most max_steps inverse edges, without guessing at a timeout.

    A nonempty seed or a repeated state excludes canonical membership.
    Reaching the empty seed certifies its exact canonical width. A budget
    exhaustion leaves membership undecided.
    """
    if type(max_steps) is not int or max_steps < 0:
        raise ValueError('a nonnegative integer budget is required')
    require_admissible(lasso)
    current, seen = lasso, {}
    for step in range(max_steps + 1):
        if current.cycle == (1,):
            return dict(status='canonical' if not current.prefix else 'other seed',
                        steps=step, seed=current.prefix)
        if current in seen:
            return dict(status='cycle', steps=step,
                        cycle_length=step - seen[current])
        if step == max_steps:
            return dict(status='budget exhausted', steps=step)
        seen[current] = step
        current = predecessor(current)
    raise AssertionError('unreachable')
