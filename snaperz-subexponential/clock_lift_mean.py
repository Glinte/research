"""Bounds for erodible orbits and for a lap of the completion map."""

from clock_lift_positive import _step


def margin(n, native=False):
    """Excess over 4(n-1) in the two-clock positive marginal inequality."""
    if type(n) is not int or n < 1:
        raise ValueError("positive integer width required")
    if type(native) is not bool or (native and n % 2):
        raise ValueError("the native improvement requires even width")
    if n in (2, 4):
        return 0
    if not native:
        return 1
    cap = (n+3)//4
    s, upper = 0, 9
    while upper < cap:
        s += 1
        upper = _step(upper, cap)
    return 2*max(1, (s+1)//2)


def jump_limit(n, period):
    """Upper bound on synchronized jumps per canonical lap."""
    if type(period) is not int or period < 1:
        raise ValueError("positive integer period required")
    extra = margin(n, native=type(n) is int and n % 2 == 0)
    return 3*period//(4*n-2+extra)
