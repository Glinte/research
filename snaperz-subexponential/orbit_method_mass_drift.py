"""Finite all-parameter certificates for two escaping composition orbits."""

from dataclasses import dataclass

from orbit_method_mass import passage


# Each symbolic coordinate represents c + r*x for every x >= 0.
def _plus(y, z):
    return y[0] + z[0], y[1] + z[1]


def _minus(y, z):
    return y[0] - z[0], y[1] - z[1]


def _branch(y):
    """Certify one of the gate cases {0}, {1}, [2,infinity)."""
    c, r = y
    if c < 0 or r < 0 or (r and c < 2):
        raise ValueError(f"unverified branch {y}")
    return min(c, 2)


ZERO = (0, 0)
ONE = (1, 0)


def _sweep(word):
    y = list(word)
    for i in range(len(y)-1):
        a, b = y[i], y[i+1]
        branch = _branch(a)
        if branch == 1:
            y[i], y[i+1] = _plus(ONE, b), ZERO
        elif branch == 2:
            y[i], y[i+1] = _minus(a, ONE), _plus(b, ONE)
    return tuple(y)


def _reflect(word):
    """Compute A^k D(word || 1), including every injection bound."""
    z = ()
    for a in reversed(word + (ONE,)):
        cutoff = len(z)
        if a[1] < 0 or a[0] < 0 or (a[1] and a[0] < cutoff):
            raise ValueError("the saturation case varies")
        count = min(a[0], cutoff)
        z = (ZERO,) + z
        for _ in range(count):
            z = _sweep((_plus(z[0], ONE),) + z[1:])
        z = z[:-1] + (_plus(z[-1], _minus(a, (count, 0))),)
    for _ in word:
        z = _sweep(z)
    if z[-1] != ONE:
        raise ValueError("missing terminal singleton")
    return z[:-1]


@dataclass(frozen=True)
class Ray:
    base: tuple[int, ...]
    slot: int

    def symbol(self):
        return tuple((v, int(i == self.slot)) for i, v in enumerate(self.base))

    def shifted(self, x):
        return tuple(c + x*r for c, r in self.symbol())


@dataclass(frozen=True)
class AffinePassage:
    source: Ray
    partner: Ray
    target: Ray
    marker_time: int
    wait: int
    skip_at: int

    @property
    def threshold(self):
        return max(sum(self.source.base), sum(self.partner.base)) + 1


def _ray(word):
    if any(c < 1 or r not in (0, 1) for c, r in word) or word[0] != ONE:
        raise ValueError("expected an everywhere positive ray starting with one")
    slots = [i for i, (_, r) in enumerate(word) if r]
    if len(slots) != 1:
        raise ValueError("expected one moving coordinate")
    return Ray(tuple(c for c, _ in word), slots[0])


def affine_passage(source, cap):
    """Prove marker and reflection formulas on an entire ray or reject."""
    y = source.symbol()
    t = ZERO
    skipped = None
    drops = []
    while y:
        if t[0] >= cap:
            raise ValueError("symbolic sweep cap")
        if y[0][1] == 1 and all(c > 0 for c, _ in y):
            # x passes through the positive word and into the marker.
            skipped = t[0]
            t = _plus(t, (0, 1))
            y = ((y[0][0], 0),) + y[1:]
        t = _plus(t, ONE)
        y = _sweep(y)
        branch = _branch(y[-1])
        if branch == 1:
            drops.append(t)
            y = y[:-1]
        elif branch == 2:
            y = y[:-1] + (_minus(y[-1], ONE),)
    if skipped is None or t[1] != 1 or drops[0][1]:
        raise ValueError("wrong clock slopes")
    partner = (ONE,) + tuple(_minus(b, a) for a, b in reversed(list(zip(drops, drops[1:]))))
    return AffinePassage(source, _ray(partner), _ray(_reflect(partner)),
                         t[0], drops[0][0] - 1, skipped)


@dataclass(frozen=True)
class Drift:
    width: int
    initial: int
    delta: int
    phases: tuple[tuple[int, int, int, int], ...]


DRIFTS = {
    # Initial steps, parameter increment, moving slot within each final triple.
    12: Drift(12, 1, 74, ((3, 1, 11, 2), (11, 23, 7, 1),
                           (5, 41, 7, 1), (11, 1, 59, 2))),
    20: Drift(20, 4, 434, ((9, 433, 31, 1), (427, 441, 31, 1))),
}


def certify(width):
    """Check all ordinary finite starts and all infinite affine transitions."""
    data = DRIFTS[width]
    n = width - 1
    q = (1,) * n
    initial = []
    for _ in range(data.initial):
        p = passage(q)
        if p.target == (1,) * n:
            raise ValueError("unexpected finite lap")
        initial.append(p)
        q = p.target
    rays = tuple(Ray((1,) * (n - 3) + (a, b, c), n - 3 + slot)
                 for a, b, c, slot in data.phases)
    if rays[0].base != q or any(sum(r.base) <= n for r in rays):
        raise ValueError("incorrect entrance or possible return to the start")
    steps = tuple(affine_passage(r, 2000) for r in rays)
    for i, p in enumerate(steps):
        if i+1 < len(rays):
            expected = rays[i+1]
        else:
            expected = Ray(rays[0].shifted(data.delta), rays[0].slot)
        if p.target != expected:
            raise ValueError("incorrect affine transition")
    return tuple(initial), steps


def period_lower_bound(width, mass):
    """Count complete certified blocks in binary arithmetic."""
    if type(mass) is not int or mass < width:
        raise ValueError("expected mass at least the width")
    data = DRIFTS[width]
    initial, steps = certify(width)
    total = 0
    for p in initial:
        if mass < p.threshold:
            return total + 1
        total += p.duration(mass)
    block = sum(mass + width - 2 + p.wait for p in steps)
    threshold = max(p.threshold for p in steps)
    full = max(0, 1 + (mass - threshold) // data.delta)
    total += full * block
    for p in steps:
        if mass < p.threshold + full * data.delta:
            break
        total += mass + width - 2 + p.wait
    return total + 1
