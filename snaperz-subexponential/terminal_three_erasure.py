"""Exact diagonal and erasure reductions for the sharp terminal witnesses.

Queries use the proved formulas, not an ordinary orbit or an erasure-clock
oracle. They accept a width in binary and return compressed endpoints.
"""

from dataclasses import dataclass


def natural(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


@dataclass(frozen=True)
class BlockEndpoint:
    block: tuple
    copies: int
    tail: tuple = ()

    @property
    def width(self):
        return len(self.block) * self.copies + len(self.tail)

    def at(self, index):
        natural(index, 'index')
        if index >= self.width:
            raise IndexError('coordinate outside the endpoint')
        bulk = len(self.block) * self.copies
        return self.block[index % len(self.block)] if index < bulk else self.tail[index - bulk]

    def materialize(self, max_width=10000):
        natural(max_width, 'max_width')
        if self.width > max_width:
            raise ValueError('endpoint exceeds the materialization cap')
        return self.block * self.copies + self.tail


def diagonal_endpoint(n):
    """A_n^n(x_n) = (120)^floor(n/3) || 1^(n mod 3)."""
    natural(n, 'width', 1)
    copies, remainder = divmod(n, 3)
    return BlockEndpoint((1, 2, 0), copies, (1,) * remainder)


def erasure_phase(n, elapsed):
    """G^t(x_n) = A_m^s(x_m) for 0 <= t <= n; return (m,s)."""
    natural(n, 'width', 1)
    natural(elapsed, 'elapsed')
    if elapsed > n:
        raise ValueError('elapsed exceeds the proved triangular window')
    if n % 3 == 0:
        deletions = (elapsed + 1) // 2
    elif n % 3 == 1:
        deletions = 0 if elapsed == 0 else 1 + elapsed // 2
    else:
        deletions = elapsed // 2
    return n - deletions, elapsed - deletions


def erasure_endpoint(n):
    """G^n(x_n), with about half the input width."""
    natural(n, 'width', 1)
    return BlockEndpoint((1, 2, 0), (n + 1) // 6,
                         (1,) * (((n + 1) // 3) % 2))


def ordinary_visit_count(n):
    """Terminal-one visits of the ORIGINAL width-n orbit at times 1..n.

    This is not the number of erasure deletions. Its parity is the
    ordinary section-count contribution of this finite interval.
    """
    natural(n, 'width', 1)
    return n - (2 * n) // 3 + n // 3
