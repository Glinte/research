"""Literal census of the physical blocks charged by the forward debit counter."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep


class Block(NamedTuple):
    phase: int      # measured from the next packed root
    left: int
    right: int
    state: tuple
    digits: tuple


def blocks(n):
    """Scan one packed lap backwards, yielding every qualifying occurrence."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    root = (n,)+(0,)*(n-1)
    first = [1]*n
    future = [None]*n
    future[0] = ()
    y = root
    phase = 0
    while True:
        for i, size in enumerate(y):
            if size:
                first[i] = phase
        x = inverse_sweep(y)
        phase -= 1
        for h in range(n-1, 0, -1):
            if not x[h] or y[h]:
                continue
            # A positive site becoming zero is an active pull.
            later = future[h]
            now = future[h] = future[h-1]+(phase,)
            if x[h] != 1:
                continue
            digits = tuple(a-b-1 for a, b in zip(now, now[1:]))
            for q in reversed(range(1, h)):
                if first[q-1] > now[q-1]:
                    yield Block(phase, q, h, x[q:h+1], digits[q:])
                    if later and now[q-1] == later[q-1]:
                        break
            else:
                yield Block(phase, 0, h, x[:h+1], digits)
        y = x
        if y == root:
            break
