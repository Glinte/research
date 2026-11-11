"""Exact first interaction at arbitrary spatial cuts, with charged discovery.

Both factors take ordinary sweeps, including unbalanced factors. This is
an independent-product test, not an accelerated first-event constructor.
"""

from snaperz import sweep


class CutLimit(Exception):
    """The discovery budget expired without a clock or infinite certificate."""


def first_interaction(state, cut, cap=1_000_000):
    """Find the first t>=1 when A^t(state) differs from its product evolution.

The right factor's head positivity is invariant. Only the left factor
is simulated. Returning to its initial state without hitting the test
certifies that the boundary is inactive forever. No cycle table is kept.
"""
    state = tuple(state)
    if any(type(a) is not int or a < 0 for a in state):
        raise ValueError('nonnegative integer coordinates required')
    if type(cut) is not int or not 1 <= cut < len(state):
        raise ValueError('a proper nonempty spatial cut is required')
    if type(cap) is not int or cap < 1:
        raise ValueError('positive integer discovery budget required')
    initial, current = state[:cut], state[:cut]
    threshold = 1 if state[cut] else 2
    for elapsed in range(1, cap+1):
        previous = current
        current = sweep(current)
        if current[-1] >= threshold:
            return dict(cut=cut, prefix_mass=sum(initial), threshold=threshold,
                        first_interaction=elapsed, independent_sweeps=elapsed-1,
                        prefix_before_interaction=previous,
                        prefix_after_isolated_step=current,
                        no_interaction_cycle_period=None,
                        source_sweeps=elapsed, source_gates=(cut-1)*elapsed)
        if current == initial:
            return dict(cut=cut, prefix_mass=sum(initial), threshold=threshold,
                        first_interaction=None, independent_sweeps=None,
                        prefix_before_interaction=None,
                        prefix_after_isolated_step=None,
                        no_interaction_cycle_period=elapsed,
                        source_sweeps=elapsed, source_gates=(cut-1)*elapsed)
    raise CutLimit('prefix discovery budget exhausted')
