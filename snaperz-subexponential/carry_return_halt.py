"""Stop a synchronized XOR prediction at its first certified regular hit."""

from dataclasses import dataclass

from carry_return_union import Trial, default_tag
from carry_return_xor import Partial, conflict, discrepancy, emit, repair, retained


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


@dataclass(frozen=True)
class Result:
    period: int
    epsilon: int
    pulses: int
    idle: tuple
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


def packed(n, tag=default_tag):
    """First idle alternating layer, including the final inactive tick."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    system = Layers(n)
    forced = set()
    trials = []
    while True:
        t = Trial(forced, tag)
        hit, split = trial(t, system)
        trials.append((len(t.canonical)+1, t.insertions))
        if hit is not None:
            q, idle = hit
            p = q+1
            e = int(p % 2 == 0 and idle[-1] == 1)
            return Result(p, e, (1+e)*p-n+1, idle, frozenset(forced), tuple(trials))
        assert split not in forced
        forced.update(split[:i] for i in range(1, len(split)+1))
