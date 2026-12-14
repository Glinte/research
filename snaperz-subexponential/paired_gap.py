"""Count even packed laps from separate rounded gaps. See paired-gap.md."""

from operator import neg
from typing import NamedTuple

from carry_return_linear import first_nonzero
from carry_return_patterns import SparseClocks, repeated
from level_history import Check


# At these cuts every contact on a packed lap is blocking.
KERNELS = {1, 3, 7}


class Record(NamedTuple):
    prior: int
    now: int
    after: int
    free: int

    def residual(self):
        return self.after - 2*self.now + self.prior - self.free


def initial(m):
    # The preceding row leaves the packed tape fixed.
    phase = (m-1) % 2
    return (tuple((i+1-phase) % 2 for i in range(1, m)),
            tuple((i-phase) % 2 for i in range(1, m)), phase)


def frame(state, contacts):
    """Advance the gaps by one paired row, with the old gaps giving the velocities."""
    prior, now, phase = state
    m = 1+len(now)
    left = 1-2*phase
    velocity = -left
    row = {('gap', 0): Record(-1, -1, -1, left)}
    blocked = [0]
    hits = [int(g == 0) for g in now]+[0]
    new = []
    for i, (a, b) in enumerate(zip(prior, now), 1):
        velocity += 2*(b-a)
        free = 0 if b == 1 else -velocity
        blocked.append(int(b == 1 and hits[i]))
        actual = free-blocked[i]
        c = 2*b-a+actual-left
        new.append(c)
        row['gap', i] = Record(a, b, c, free)
        left = actual

    for i in range(1, m):
        if contacts:
            u = blocked[i-1]+blocked[i]
            if u:
                row['U', i] = 1
            if hits[i-1]+hits[i]-u:
                row['V', i] = 1
        elif i < m-1 and i not in KERNELS and (now[i-1] == 1) != bool(hits[i]):
            row['R', i] = 1
    return row, (now, tuple(new), 1-phase)


def broken(a, b):
    # Applied only to copies of letters from earlier, true gap histories.
    free = (int(b.now == 0) if b.now < 2 else -1 if a.now < 2 else -a.free)
    return int((a.now, a.after, free) != (b.prior, b.now, b.free))


def phase_error(a, b):
    return int(b.free != -a.free)


def collision(g):
    return int(g.now == 0)


def one(g):
    return int(g.now == 1)


def left_term(g):
    return 2*g.free-one(g)


def middle_term(g):
    return 2*g.residual()+one(g)-collision(g)


def free_term(g):
    return g.free


class Verify(Check):
    def __init__(self, words, m, contacts):
        super().__init__(words)
        self.m = m
        self.contacts = contacts

    def laws(self, offers, ticks):
        w, image, m = self.w, self.image, self.m
        blank = repeated(w, ticks, 0)
        gaps = [offers['gap', i] for i in range(m)]
        b = [image(g, collision) for g in gaps]+[blank]
        if self.contacts:
            # U_i +/- Y_i must encode the same blocked bit at adjacent cuts.
            tail = []
            for i in range(1, m):
                u = offers.get(('U', i), blank)
                v = offers.get(('V', i), blank)
                yield [u, v, image(b[i], neg), image(b[i+1], neg)]
                y = [image(gaps[i], Record.residual), image(gaps[i-1], free_term)]
                yield tail + [u] + y
                tail = [image(u, neg)] + y
            yield tail
        else:
            prev = [b[1]]
            for i in range(1, m):
                if i == m-1:
                    r = [image(gaps[i], one)]
                elif i in KERNELS:
                    # Here R_i=A_i-B_{i+1}. Keep the two operands separate.
                    r = [image(gaps[i], one), image(b[i+1], neg)]
                else:
                    r = [offers.get(('R', i), blank)]
                yield [image(gaps[i-1], left_term), image(gaps[i], middle_term),
                       b[i+1], *prev, *(image(x, neg) for x in r)]
                prev = r

    def agree(self, first, offers, ticks):
        w = self.w
        if {key: w.at(x, 0) for key, x in offers.items() if w.at(x, 0)} != first:
            return 0
        if ticks == 1:
            return ticks
        good = ticks
        for i in range(self.m):
            check = broken if i else phase_error
            failures = self.image(offers['gap', i], check, pairs=True)
            good = min(good, 1 + first_nonzero(w, [failures]))
        for terms in self.laws(offers, ticks):
            good = min(good, first_nonzero(w, terms))
        return good

    def after(self, offers, index):
        gaps = [self.w.at(offers['gap', j], index) for j in range(self.m)]
        return (tuple(g.now for g in gaps[1:]), tuple(g.after for g in gaps[1:]),
                int(gaps[0].free > 0))


class Gaps(SparseClocks):
    def frame(self, state):
        return frame(state, self.contacts)

    def return_keys(self):
        return (('gap', i) for i in range(self.m))

    def packed(self, n, contacts=False):
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError('positive even width required')
        self.reset()
        self.m = m = n//2
        self.contacts = contacts
        self.verify = Verify(self.words, m, contacts)
        p = self.discover(initial(m))
        middle = [self.words.at(self.histories[key].data, p//2)
                  for key in self.return_keys()]
        last = int(middle[0].free < 0)+2*sum(g.now for g in middle[1:])
        epsilon = int(last == 3*m-2)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
