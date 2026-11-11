"""Use the complete b=1 counter alongside the certified corner counter."""

from seven_boundary_corner_counter import checked_point, count as corner_count
from seven_prefix_four_interval import count as prefix_count


def count(b, a, c, work=None):
    """Exact primitive period, or the corner counter's certified stop.

    Every b=1 input completes. For b>=2 this uses the existing strongest
    corner options; a stopped result still makes no claim about the rest
    of its orbit.
    """
    checked_point((b, a, c))
    if b == 1:
        return prefix_count(a, c, 1, work)
    return corner_count(b, a, c, work, three_lower=0, extra_transfers=True)
