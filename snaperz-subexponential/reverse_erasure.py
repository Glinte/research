"""Erasing backwards. A deletion costs no inverse sweeps, a hold costs one."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from reflection_bridge import contact_reflection_diagonal
from snaperz import sweep


def dual(x):
    """E_m = D_m A_m^m, including the empty word."""
    return contact_reflection_diagonal(sweep(x))


def reverse_step(x):
    if not x:
        return ()
    return x[:-1] if x[-1] else inverse_sweep(x)


def record(x, limit):
    """Inverse times of the pop operations in order, or None at the step cap."""
    if type(limit) is not int or limit < 0:
        raise ValueError("nonnegative inverse-sweep cap required")
    times = []
    time = 0
    while x:
        if x[-1]:
            times.append(time)
            x = x[:-1]
        elif time < limit:
            x = inverse_sweep(x)
            time += 1
        else:
            return None
    return tuple(times)


@dataclass(frozen=True)
class Jump:
    state: tuple
    sweeps: int
    terminals: int


def jump(x, limit):
    """Advance the whole state and an erasing prefix simultaneously.

    State promised to be a nonempty Catalan word. Count terminal visits on
    [source, destination), in the inverse direction.
    """
    if type(limit) is not int or limit < 0:
        raise ValueError("nonnegative inverse-sweep cap required")
    marker = len(x)
    time = visits = 0
    while marker:
        if x[marker-1]:
            marker -= 1
        elif time < limit:
            visits += x[-1]
            x = inverse_sweep(x)
            time += 1
        else:
            return None
    return Jump(x, time, visits)


def lap(n, limit):
    """Inverse canonical lap, partitioned by greedy zero-cost pops."""
    if type(n) is not int or n < 1 or type(limit) is not int or limit < 1:
        raise ValueError("positive width and sweep cap required")
    ones = (1,)*n
    x = inverse_sweep(ones)
    elapsed = visits = 1
    while x != ones:
        j = jump(x, limit-elapsed)
        if j is None:
            return None
        x = j.state
        elapsed += j.sweeps
        visits += j.terminals
    epsilon = visits % 2 if n > 1 else 0
    return dict(period=elapsed, epsilon=epsilon, pulses=(1+epsilon)*elapsed-n+1)


def triangle(n, limit):
    """Forward deletion times of O_n via the inverse universal words.

    Literal triangular reference. Its width can grow to the erasure time.
    """
    if type(n) is not int or n < 0 or type(limit) is not int or limit < 0:
        raise ValueError("nonnegative width and sweep cap required")
    u = ()
    for _ in range(n):
        u = inverse_sweep(u+(1,))
    times = []
    m = n
    for t in range(1, limit+1):
        if not m:
            break
        if u[m-1]:
            times.append(t)
            m -= 1
        else:
            u = inverse_sweep(u+(1,))
    return tuple(times) if not m else None
