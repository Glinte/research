"""Exact inverse-transposed carrier lassos and their Catalan caps.

The width-m carrier stream is F^m(1,1,...), where F scans inverse pair
gates from left to right. Lasso periods and preperiods are minimized.
This is dimension evolution, not fast-forwarding the Snaperz time orbit.
"""

from dataclasses import dataclass


def inverse_pair(a, b):
    """Left output and right carry of the inverse Snaperz pair gate."""
    if a == 0:
        return 0, b
    if b == 0:
        return 1, a - 1
    return a + 1, b - 1


def opposite_inverse(x):
    y = list(x)
    for i in range(len(y) - 1):
        y[i], y[i + 1] = inverse_pair(y[i], y[i + 1])
    return tuple(y)


def is_catalan(x):
    mass = 0
    for i, a in enumerate(x, 1):
        if a < 0:
            return False
        mass += a
        if mass < i:
            return False
    return mass == len(x)


def scan(carry, inputs):
    output = []
    for symbol in inputs:
        emitted, carry = inverse_pair(carry, symbol)
        output.append(emitted)
    return tuple(output), carry


@dataclass(frozen=True)
class Lasso:
    prefix: tuple[int, ...]
    cycle: tuple[int, ...]

    def __post_init__(self):
        if not self.cycle or any(type(a) is not int or a < 0 for a in self.prefix + self.cycle):
            raise ValueError('nonnegative integer symbols and a nonempty cycle required')
        if sum(self.cycle) != len(self.cycle):
            raise ValueError('the carrier cycle must have mean one')

    @property
    def mu(self):
        return len(self.prefix)

    @property
    def rho(self):
        return len(self.cycle)

    @property
    def h(self):
        return sum(self.prefix) - self.mu

    @property
    def cap(self):
        if self.h < 0:
            raise ValueError('negative cap completion')
        return self.prefix + (0,) * self.h

    @property
    def cycle_depth(self):
        potential = minimum = 0
        for symbol in self.cycle:
            potential += symbol - 1
            minimum = min(minimum, potential)
        return -minimum

    def at(self, t):
        if t < 0:
            raise ValueError('negative time')
        return self.prefix[t] if t < self.mu else self.cycle[(t - self.mu) % self.rho]

    def normalized(self):
        cycle = self.cycle
        for p in range(1, len(cycle) + 1):
            if len(cycle) % p == 0 and cycle == cycle[:p] * (len(cycle) // p):
                cycle = cycle[:p]
                break
        prefix = list(self.prefix)
        while prefix and prefix[-1] == cycle[-1]:
            prefix.pop()
            cycle = cycle[-1:] + cycle[:-1]
        return Lasso(tuple(prefix), cycle)


@dataclass(frozen=True)
class Extension:
    parent: Lasso
    child: Lasso
    common_output: tuple[int, ...]
    entry_carry: int
    periodic_walk_steps: int

    @property
    def sync_delay(self):
        return self.child.mu - len(self.common_output)

    @property
    def sync_word(self):
        if self.sync_delay < 0:
            raise ValueError('output preperiod precedes the parent-cycle entry')
        return self.child.prefix[len(self.common_output):]


def extend(parent):
    """Apply one inverse sweep to the infinite carrier stream exactly.

    Supply a normalized parent when interpreting the synchronization fields.
    The returned child is always normalized.
    """
    if parent.mu:
        common, carry = scan(parent.prefix[0], parent.prefix[1:])
        driver = parent.cycle
    else:
        common, carry = (), parent.cycle[0]
        driver = parent.cycle[1:] + parent.cycle[:1]
    entry = carry
    seen, output = {}, []
    phase = 0
    while (carry, phase) not in seen:
        seen[carry, phase] = len(output)
        emitted, carry = inverse_pair(carry, driver[phase])
        output.append(emitted)
        phase = (phase + 1) % len(driver)
        # A positive driver symbol maps every carry into two values. Thus
        # a lap has image size <=2 and repeats by the third lap.
        assert len(output) <= 3 * len(driver)
    start = seen[carry, phase]
    child = Lasso(common + tuple(output[:start]), tuple(output[start:])).normalized()
    return Extension(parent, child, common, entry, len(output))


def canonical_lassos(max_width):
    current = Lasso((), (1,))
    yield current
    for _ in range(max_width):
        current = extend(current).child
        yield current


def finite_transducer(x, append=False):
    """Direct spatial implementation of V_m, independent of lasso evolution."""
    carry, output = 1, []
    for a in x:
        if a == 0:
            a, carry = carry, 0
        elif carry == 0:
            a, carry = a - 1, 1
        else:
            a, carry = carry - 1, a + 1
        output.append(a)
    if append:
        output.append(carry)
    return tuple(output), carry


def universal_word(width):
    x = ()
    for _ in range(width):
        x, _ = finite_transducer(x, append=True)
    return x


def direct_carrier_lasso(width):
    """Full V_m-state orbit, deliberately slow and used only as a check."""
    x = universal_word(width)
    seen, carriers = {}, []
    while x not in seen:
        seen[x] = len(carriers)
        x, carry = finite_transducer(x)
        carriers.append(carry)
    mu = seen[x]
    lasso = Lasso(tuple(carriers[:mu]), tuple(carriers[mu:])).normalized()
    return lasso, mu, len(carriers) - mu
