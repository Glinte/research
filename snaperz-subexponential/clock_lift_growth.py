"""Large-width lower bounds from visible spatial period doublings."""

from clock_lift_records import minimum_toll, record_bound
from queue_cycles import step


def _excess(n):
    if type(n) is not int or n <= 5376:
        raise ValueError("an integer width above 5376 is required")
    return n-5376


def synchronization_steps(tile, drive):
    """Guaranteed prefix lengths after successive laps of a cycle containing drive.

    The terminal queue at this phase must be nonempty. The bound applies
    to every starting word with the same eventual cycle.
    """
    if not tile:
        raise ValueError("nonempty tile required")
    r = 0
    lengths = []
    while r < len(drive):
        end = min(len(drive), r+max(1, tile[0]-2))
        for bit in drive[r:end]:
            _, tile = step(tile, bit)
            if not tile:
                raise ValueError("the distinguished queue did not survive")
        r = end
        lengths.append(r)
    return tuple(lengths)


def _width_limit(idle):
    j = (idle+20)//34
    return (2*idle+j+7) << (j+6)


def uniform_growth(n):
    """Invert the width bound from the window and an idle-sensitive transient."""
    m = _excess(n)
    low, high = -1, 34*m.bit_length()
    while high-low > 1:
        mid = (low+high)//2
        if m < _width_limit(mid):
            high = mid
        else:
            low = mid
    h = n+244978+high
    return h + (1-h % 2)


def record_growth(n):
    """Lower bound under the promise H(O_n)>H(O_(n-1))."""
    m = _excess(n)
    basic = record_bound(n)
    early = 2*max(0, ((m.bit_length()-1)-19)//2 + 1)
    late = minimum_toll(n//2)
    return max(basic, 2*n+243653+early+late)
