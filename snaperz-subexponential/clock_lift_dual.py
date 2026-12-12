"""Forward jumps dual to erasure completion.

The first-terminal evaluator is literal. Suffix powers skip only periods
observed during the requested power. The limit caps elapsed ordinary time.
"""

from dataclasses import dataclass

from prefix_ages import first_prime_length
from sixteen_section import is_catalan
from snaperz import sweep


@dataclass(frozen=True)
class Stage:
    width: int
    wait: int
    suffix_sweeps: int


@dataclass(frozen=True)
class Jump:
    state: tuple
    sweeps: int
    terminals: int
    stages: tuple


def _offset(n, value):
    if value is None:
        return n - 1
    if type(value) is not int or not 0 <= value < n:
        raise ValueError("offset must be an integer in [0,n)")
    return value


def _power(z, ticks):
    """Endpoint and positive-time terminal count, charging cycle discovery."""
    source = z
    visits = work = 0
    while work < ticks:
        z = sweep(z)
        visits += z[-1]
        work += 1
        if z == source:
            copies, rest = divmod(ticks, work)
            visits *= copies
            for _ in range(rest):
                z = sweep(z)
                visits += z[-1]
            return z, visits, work + rest
    return z, visits, work


def jump(x, limit, offset=None):
    """Advance to the first phase with origin greater than the offset."""
    x = tuple(x)
    if not is_catalan(x):
        raise ValueError("a nonempty Catalan word is required")
    if type(limit) is not int or limit < 0:
        raise ValueError("a nonnegative time limit is required")
    elapsed = _offset(len(x), offset)
    if elapsed >= limit:
        return None
    terminals = 0
    for _ in range(elapsed):
        x = sweep(x)
        terminals += x[-1]
    k = first_prime_length(x)
    u, z = x[:k], x[k:]
    stages = []
    while True:
        for wait in range(1, limit - elapsed + 1):
            u = sweep(u)
            if u[-1]:
                break
        else:
            return None
        elapsed += wait
        if not z:
            stages.append(Stage(len(u), wait, 0))
            return Jump(u, elapsed, terminals + 1, tuple(stages))
        z, visits, work = _power(z, wait - 1)
        stages.append(Stage(len(u), wait, work))
        z = sweep((1,) + z)
        terminals += visits + z[-1]
        k = first_prime_length(z)
        u, z = u[:-1] + z[:k], z[k:]


def lap(n, limit, offset=None):
    """Count from all ones, stopping at its first positive return.

    The default offset n-1 takes exactly as many jumps as the synchronized
    completion cycle. Smaller offsets can give different subdivisions.
    """
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    if type(limit) is not int or limit < 0:
        raise ValueError("a nonnegative time limit is required")
    offset = _offset(n, offset)
    ones = x = (1,) * n
    ticks = visits = jumps = stages = full_waits = suffix_sweeps = 0
    while True:
        part = jump(x, limit - ticks, offset)
        if part is None:
            return None
        jumps += 1
        stages += len(part.stages)
        full_waits += part.stages[-1].wait
        suffix_sweeps += sum(v.suffix_sweeps for v in part.stages)
        ticks += part.sweeps
        visits += part.terminals
        x = part.state
        if x == ones:
            break
    epsilon = visits % 2 if n > 1 else 0
    return dict(period=ticks, terminal_visits=visits, epsilon=epsilon,
                pulses=(1 + epsilon) * ticks - n + 1, jumps=jumps,
                stages=stages, full_width_waits=full_waits,
                suffix_sweeps=suffix_sweeps)
