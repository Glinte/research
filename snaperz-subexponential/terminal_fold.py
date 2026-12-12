"""When a suffix may be summed into one ordinary coordinate."""

from dataclasses import dataclass

from snaperz import sweep


def fold(x, k):
    if not 2 <= k < len(x):
        raise ValueError("expected a proper tail of at least two cells")
    return x[:-k]+(sum(x[-k:]),)


def forbidden(x, k):
    """Does the inverse sweep fail to commute with folding at this state?"""
    return x[-k-1] > 0 and x[-k] == 0 and any(x[1-k:])


def unfold_pair(x):
    """Inverse of the two-cell fold on the alternating sectors, n >= 4."""
    if x[0] % 2 and x[-1] == 2:
        return x[:-1]+(1, 1)
    return x+(0,)


def first_contact(left):
    if type(left) is not int or left <= 0:
        raise ValueError("expected a positive left width")
    return (436, 1, 2, 1, 6, 1, 2, 1, 16, 1, 2, 1, 6, 1, 2, 1)[left % 16]


def passes_first(left, k):
    """Test from O_(left+k) including the first pull at this cut."""
    return k == 2 and left % 2 == 0 or k == 4 and left % 8 == 0


@dataclass(frozen=True)
class Result:
    steps: int
    fail: bool
    visits: int

    def count(self, n):
        """Only for a closed orbit. A failed fold returns no physical count."""
        if self.fail:
            return None
        e = self.visits % 2
        return dict(period=self.steps, epsilon=e, pulses=(1+e)*self.steps-n+1)


def audit_fold(left, k):
    """First failed step from O or the full clock, using just the folded orbit.

    Visits counts terminal ones before a step, including the failed step.
    """
    if type(left) is not int or type(k) is not int or left < 1 or k < 2:
        raise ValueError("expected left >= 1 and tail >= 2")
    if not passes_first(left, k):
        d = first_contact(left)
        # During isolation the tail is independent. Large tails require
        # only d steps too, but are left explicit to supply the visit count.
        z = (1,)*k
        visits = 0
        for _ in range(d):
            visits += z[-1]
            z = sweep(z)
        return Result(d, True, visits)
    x = start = (1,)*left+(k,)
    t = visits = 0
    phase = 0
    while True:
        b = x[-1]
        if k == 2:
            visits += b == 2 and t % 2 == 0
        else:
            visits += b == 4 and phase == 0
        x = sweep(x)
        t += 1
        if k == 4:
            if x[-1] == 0 and (b == 3 or b == 4 and phase != 3):
                return Result(t, True, visits)
            phase = (phase+1) % 6 if b == x[-1] == 4 else 0
        if x == start:
            return Result(t, False, visits)
