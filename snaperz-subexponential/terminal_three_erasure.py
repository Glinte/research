"""Exact diagonal and erasure reductions for the sharp terminal witnesses.

Queries use the proved formulas, not an ordinary orbit or an erasure-clock
oracle. They accept a width in binary and return compressed endpoints.
"""

from dataclasses import dataclass

from erasure_block_transforms import BLOCKS, PAIR_CLOCKS, TAIL_BLOCK, TAIL_PREFIX, TAIL_TIME


def natural(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


@dataclass(frozen=True)
class BlockEndpoint:
    block: tuple
    copies: int
    tail: tuple = ()
    prefix: tuple = ()

    @property
    def width(self):
        return len(self.prefix) + len(self.block) * self.copies + len(self.tail)

    def at(self, index):
        natural(index, 'index')
        if index >= self.width:
            raise IndexError('coordinate outside the endpoint')
        if index < len(self.prefix):
            return self.prefix[index]
        index -= len(self.prefix)
        bulk = len(self.block) * self.copies
        return self.block[index % len(self.block)] if index < bulk else self.tail[index - bulk]

    def materialize(self, max_width=10000):
        natural(max_width, 'max_width')
        if self.width > max_width:
            raise ValueError('endpoint exceeds the materialization cap')
        return self.prefix + self.block * self.copies + self.tail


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


def paired_endpoint(n, stages=3):
    """Return (elapsed, G^elapsed(x_n)) after 0..3 certified pair stages.

    Empty endpoints at late checkpoints need not give first-empty times.
    """
    natural(n, 'width', 1)
    natural(stages, 'stages')
    if stages > len(PAIR_CLOCKS):
        raise ValueError('only three pair stages are certified')
    if stages == 0:
        return n, erasure_endpoint(n)
    return (n + sum(PAIR_CLOCKS[:stages]),
            BlockEndpoint(BLOCKS[stages], (n + 1) // (6 * 2**stages)))


def boundary_endpoint(n):
    """The next exact checkpoint allows a distinct prefix and repeated tail."""
    elapsed, paired = paired_endpoint(n)
    elapsed += TAIL_TIME
    if paired.copies < 2:
        return elapsed, BlockEndpoint((), 0)
    return elapsed, BlockEndpoint(TAIL_BLOCK, paired.copies - 2, prefix=TAIL_PREFIX)
