"""Verify predicted forward and reflected collision bits by nested powers."""

from functools import partial

from rank_mask_clock import MaskClock, Verify
from rank_power_words import PowerRelation


class PowerVerify(Verify):
    relation = PowerRelation


class PowerClock(MaskClock):
    """The depth is an algorithm parameter independent of all lap data."""

    def __init__(self, depth=2, width=None):
        if type(depth) is not int or depth < 0:
            raise ValueError("use a nonnegative nesting depth")
        if width is not None and (type(width) is not int or width < 1):
            raise ValueError("use a positive power width")
        self.depth = depth
        self.width = width

    def verifier(self, words, n):
        verify = PowerVerify(words, n)
        verify.relation = partial(PowerRelation, depth=self.depth, width=self.width)
        return verify
