"""A permanent balanced cut in the established three-cell color-one fiber."""

from completion_from_code import catalan


def color_one(source):
    """Known three-cell color; source is assumed to be a Catalan word."""
    if len(source) < 3:
        return False
    a, b, c = source[:3]
    if a == 1:
        return b >= 2 and c > 0
    if b == 0:
        return a >= 3 and c > 0
    return b >= 2


def barrier_cut(source):
    """First balanced cut of length >=2, or None outside color one.

    The returned prefix is silent forever, without orbit construction.
    This is a sufficient recognizer, not a complete silence test.
    """
    source = catalan(source, allow_empty=True)
    if not color_one(source):
        return None
    mass = 0
    for k, value in enumerate(source, 1):
        mass += value
        if k >= 2 and mass == k:
            return k
    raise AssertionError('validated Catalan word has no final cut')
