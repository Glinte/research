"""Stop a synchronized XOR prediction at its first certified regular hit."""

from dataclasses import dataclass
from math import gcd

from arithmetic_return_family import inverse_sweep
from carry_return_basis import gate
from carry_return_union import Trial, default_tag
from carry_return_xor import Partial, conflict, discrepancy, emit, evaluate, repair, retained
from snaperz import sweep


def first_hit(start, end, size, initial, step, accept):
    """Minimum effective cost among words accepted by a deterministic scan."""
    seed = Partial(0, (), frozenset([start]), frozenset(), 0)
    current = {(start, initial): [seed]}
    for i in range(size):
        following = {}
        for (u, register), attempts in current.items():
            for record in retained(attempts, False):
                for a, options in u.out.items():
                    state = step(i, register, a)
                    if state is None:
                        continue
                    active = emit(record.sources, a)
                    for v, price in options.items():
                        item = Partial(record.cost+price, record.word+(a,),
                                       active, frozenset(), 0)
                        following.setdefault((v, state), []).append(item)
        current = following

    return min(((record.cost, record.word)
                for (_, state), attempts in current.items() if accept(state)
                for record in attempts if end in record.sources), default=None)


class Layers:
    """A layer bit and n gaps, alternating two disjoint involutions."""

    backward = False

    def __init__(self, n):
        self.n = n
        self.root = (0,)*n+(n,)

    def update(self, i, carrier, a, reverse):
        if not i:
            return (a ^ reverse, 1-a), None
        parity, b = carrier
        if i >= 2 and (self.n-i+parity) % 2 == 0:
            if b == 1:
                b, a = 0, a+1
            elif b == 0 and a:
                b, a = 1, a-1
        return (parity, a), b

    @staticmethod
    def flush(carrier):
        return carrier[1]

    def forward(self, word):
        carry = None
        out = []
        for i, a in enumerate(word):
            carry, b = self.update(i, carry, a, False)
            if i:
                out.append(b)
        return tuple(out)+(self.flush(carry),)

    def idle(self, i, carrier, a):
        next_state, b = self.update(i, carrier, a, False)
        return None if i >= 2 and b != carrier[1] else next_state

    def halt(self, start, end):
        return first_hit(start, end, self.n+1, (), self.idle, lambda _: True)


class Visits:
    """The ordinary sweep with a modular count of terminal-one arrivals."""

    backward = True

    def __init__(self, n, modulus):
        self.n = n
        self.root = (n,)+(0,)*n
        self.last = inverse_sweep(self.root[:-1])
        self.modulus = modulus

    def update(self, i, carrier, a, reverse):
        if reverse and i == 1:
            return a, (carrier-(a == 1)) % self.modulus
        if not reverse and i == self.n:
            return (a+(carrier == 1)) % self.modulus, carrier
        return gate(carrier, a, reverse)

    @staticmethod
    def flush(carrier):
        return carrier

    def forward(self, word):
        x = sweep(word[:-1])
        return x+((word[-1]+(x[-1] == 1)) % self.modulus,)

    def halt(self, start, end):
        hits = []
        for b in range(self.modulus):
            x = self.last+(b,)
            cost = evaluate(start, end, x)
            if cost is not None:
                hits.append((cost, x))
        return min(hits, default=None)


@dataclass(frozen=True)
class Result:
    period: int
    epsilon: int
    pulses: int
    witness: tuple
    forced: frozenset
    trials: tuple


def trial(t, system):
    """Return a certified (time, word) or the proper prefix for a new split."""
    t.insert(system.root, 0)
    while True:
        collision = conflict(t.start, t.end)
        if collision is not None:
            u, a = collision
            return None, u.prefix+(a,)
        hit = system.halt(t.start, t.end)
        error = discrepancy(t.start, t.end, system.root, system)
        if hit is not None and (error is None or hit[0] < error.phase):
            return hit, None
        if error is None:
            raise ValueError("the complete orbit misses the halting language")
        split = repair(t, error)
        if split is not None:
            return None, split


def solve(system, tag):
    """Compute the first hit and the total resources used by all trials."""
    forced = set()
    trials = []
    while True:
        t = Trial(forced, tag)
        hit, split = trial(t, system)
        trials.append((len(t.canonical)+1, t.insertions))
        if hit is not None:
            return hit, frozenset(forced), tuple(trials)
        assert split not in forced
        forced.update(split[:i] for i in range(1, len(split)+1))


def packed(n, tag=default_tag, *, ordinary=False):
    """Stop at the idle layer, or at the last ordinary phase with visit parity."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    system = Visits(n, 2) if ordinary else Layers(n)
    (q, word), forced, trials = solve(system, tag)
    p = q+1
    e = int(p % 2 == 0 and word[-1] == 1)
    return Result(p, e, (1+e)*p-n+1, word, forced, trials)


def exact_visits(n, tag=default_tag):
    """Recover the full terminal count by modular sweeps and the Chinese remainder theorem."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    v, m = 0, 1
    for q in range(2, 4*n+1):
        g = gcd(m, q)
        if g == q:
            continue
        (t, word), _, _ = solve(Visits(n, q), tag)
        a = word[-1]+(n == 1)
        v += m*((a-v)//g * pow(m//g, -1, q//g) % (q//g))
        m *= q//g
        if m > t+1:
            return t+1, v
    raise AssertionError("insufficient modulus product")
