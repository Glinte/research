"""Large-width lower bounds from visible spatial period doublings."""

from clock_lift_records import minimum_toll, record_bound


def _excess(n):
    if type(n) is not int or n <= 5376:
        raise ValueError("an integer width above 5376 is required")
    return n-5376


def uniform_growth(n):
    """Lower bound on H(O_n) using the window and the idle count."""
    m = _excess(n)
    idle = max(0, ((m**35).bit_length()-1)//4 - 139)
    h = n+244978+idle
    return h + (1-h % 2)


def record_growth(n):
    """Lower bound under the promise H(O_n)>H(O_(n-1))."""
    m = _excess(n)
    basic = record_bound(n)
    early = 2*max(0, ((m.bit_length()-1)-21)//4 + 1)
    late = minimum_toll(n//2)
    return max(basic, 2*n+243653+early+late)
