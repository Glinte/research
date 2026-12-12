"""Finite lifetimes of newly blocked gaps. See frontier-birth.md."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep


def reduced_tail(u):
    """Discard everything up through the last pile larger than its distance."""
    u = tuple(u)
    if any(type(a) is not int or a < 1 for a in u):
        raise ValueError("the run after the head must be positive")
    for j in range(len(u)-1, -1, -1):
        if u[j] > len(u)-j:
            return u[j+1:]
    return u


def extension_time(u):
    """First extension of (a,u) for any a>=2, even for binary input masses."""
    v = reduced_tail(u)
    m = len(v)
    y = (2,) + v + (0,)
    for t in range(1, (m+1)*(m+2)//2+1):
        y = inverse_sweep(y)
        if y[-1]:
            return t
    raise AssertionError("extension deadline violated")


@dataclass(frozen=True)
class Birth:
    rank: int
    left: int
    run: tuple
    deadline: int

    @property
    def guard(self):
        """Number of source ticks when the older gap must stay blocked."""
        u = self.run[1:]
        if reduced_tail(u) != u:
            return 0
        return max(0, len(u)+2-self.run[0])


def births(internal):
    """Predictions from the internal gaps just before one inverse sweep.

    The terminal gap is omitted. Rank numbers start at one. Left zero
    denotes the fixed first particle. Times start at the newborn state.
    """
    z = tuple(internal)
    left = 0
    last_one = 0
    for right, value in enumerate(z + (2,), 1):
        if value == 1:
            last_one = right
        if value >= 2:
            if left < last_one < right-1:
                run = [2]
                for bit in z[left:last_one-1]:
                    if bit:
                        run.append(1)
                    else:
                        run[-1] += 1
                yield Birth(last_one+1, left, tuple(run), extension_time(run[1:]))
            left = right
