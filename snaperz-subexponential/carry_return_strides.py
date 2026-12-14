"""Independent time strides for compressed histories. See carry-return-strides.md."""

from math import gcd, isqrt, lcm
from operator import neg
from typing import NamedTuple

from carry_return_linear import first_nonzero
from carry_return_parity import frame as parity_frame
from carry_return_ties import bias, last, twice, zero, frame as gap_frame
from level_history import Check
from local_history import Predictor, Work
from local_history_words import Progression, Words, combine


def count(length, start, step):
    """Number of indices start, start+step, ... strictly below length."""
    return max(0, (length-start+step-1)//step)


class Stripe(NamedTuple):
    """Word X with lane a storing X[a::m], m the number of lanes."""
    lanes: tuple
    length: int

    @property
    def stride(self):
        return len(self.lanes)

    def at(self, w, index):
        q, a = divmod(index, self.stride)
        return w.at(self.lanes[a], q)

    def matches(self, w):
        """Starts 1..h of the prefix of length h in this word of length 2h."""
        h, m = self.length//2, self.stride
        assert self.length == 2*h and h > 0
        groups = []
        for a in range(min(h+1, m)):
            # Split the shift s=a+m*q. All tests below are on q.
            low, high = int(a == 0), (h-a)//m
            if low > high:
                continue
            part = Progression(low, high)
            for i in range(min(h, m)):
                length = count(h, i, m)
                pattern = w.slice(self.lanes[i], 0, length)
                extra, j = divmod(i+a, m)
                hit = w.near(pattern, self.lanes[j], low+extra, high+extra)
                part = part.intersect(hit.shift(-extra) if hit else None)
                if part is None:
                    break
            if part:
                groups.append(Progression(a + m*part.first, a + m*part.last, m*part.step))
        return combine(groups)


class Sample(Check):
    """Subsampled grammars shared by rebasing and local sum tests."""

    def __init__(self, words):
        super().__init__(words)
        self.parts = {}

    def sample(self, x, start, step):
        """Take x[start::step] where 0<=start<step."""
        w = self.w
        if start >= w.size[x]:
            return 0
        if step == 1 or w.size[x] == 1:
            return x
        key = x, start, step
        if key not in self.parts:
            a, b = w.children[x]
            right = (start-w.size[a]) % step
            self.parts[key] = w.join(self.sample(a, start, step), self.sample(b, right, step))
        return self.parts[key]

    def extract(self, stripe, start, step, size):
        """An arithmetic subsequence wholly in one lane of stripe."""
        m = stripe.stride
        assert step % m == 0
        index, a = divmod(start, m)
        skip = step//m
        q, r = divmod(index, skip)
        x = self.sample(stripe.lanes[a], r, skip)
        return self.w.slice(x, q, q+size)

    def common(self, x, stripe, start, step):
        """Compare a grammar x to an arbitrary-stride sample of stripe."""
        w = self.w
        length = w.size[x]
        cycle = stripe.stride//gcd(step, stripe.stride)
        good = length
        for i in range(min(cycle, length)):
            size = count(length, i, cycle)
            a = self.sample(x, i, cycle)
            b = self.extract(stripe, start+step*i, step*cycle, size)
            good = min(good, i + cycle*w.common(a, 0, b, 0, size))
        return good

    def sum(self, offers, law, ticks, modulus=None):
        """Check ticks 1..ticks-1. Each term is (key, offset in {-1,0}, map)."""
        stride = lcm(*(offers[key].stride for key, _, _ in law))
        good = ticks
        for i in range(1, min(stride+1, ticks)):
            if i >= good:
                break
            size = count(ticks, i, stride)
            terms = []
            for key, offset, f in law:
                x = self.extract(offers[key], i+offset, stride, size)
                terms.append(self.image(x, f) if f else x)
            bad = first_nonzero(self.w, terms, modulus=modulus)
            good = min(good, i + stride*bad)
        return good


class Model:
    """One predictor per residue. Charge only progress on that predictor."""

    def __init__(self, words, stride, budget):
        self.w = words
        self.lanes = [Predictor(words) for _ in range(stride)]
        self.budget = budget
        self.charges = 0

    def data(self, ticks):
        return Stripe(tuple(h.data for h in self.lanes), ticks)

    def fit(self, sample, source):
        """Reparse a previous model's text using only self copies and literals."""
        w, step = self.w, len(self.lanes)
        for a, h in enumerate(self.lanes):
            at = a
            while at < source.length:
                request = h.propose()
                if request:
                    length = min(request.length, count(source.length, at, step))
                    predicted = w.slice(h.data, request.start, request.start+length)
                    good = sample.common(predicted, source, at, step)
                    if good:
                        h.copy(request.start, good)
                        at += step*good
                    if good == request.length:
                        self.charges += 1
                    if self.charges > self.budget:
                        return False
                    if good == length:
                        continue
                h.put(source.at(w, at))
                self.charges += 1
                at += step
                if self.charges > self.budget:
                    return False
        return True

    def propose(self, ticks):
        """Bound the next block by the time of the earliest running-out lane."""
        m = len(self.lanes)
        trials = [h.propose() for h in self.lanes]
        limit = min((a-ticks) % m + (m*c.length if c else 0)
                    for a, c in enumerate(trials))
        return trials, limit

    def block(self, ticks, trials, length):
        m = len(self.lanes)
        lanes = [0]*m
        for i in range(min(m, length)):
            a = (ticks+i) % m
            pos = trials[a].start
            lanes[i] = self.w.slice(self.lanes[a].data, pos, pos+count(length, i, m))
        return Stripe(tuple(lanes), length)

    def accept(self, ticks, trials, good, literal):
        m = len(self.lanes)
        for a, h in enumerate(self.lanes):
            used = count(good, (a-ticks) % m, m)
            c = trials[a]
            if used:
                h.copy(c.start, used)
                self.charges += int(used == c.length)
            if literal is not None and (ticks+good) % m == a:
                if c is None or self.w.at(h.data, c.start+used) != literal:
                    self.charges += 1
                h.put(literal)


def candidates(initial, fixed=None):
    if fixed is not None:
        if type(fixed) is not int or fixed <= 0:
            raise ValueError('use positive strides')
        yield fixed, None
        return
    budget = initial
    while True:
        for stride in range(1, isqrt(budget)+1):
            yield stride, budget
        budget *= 2


class History:
    """Try strides independently. A switch reparses only this history."""

    def __init__(self, sample, initial, fixed):
        self.sample = sample
        self.start = 0
        self.options = candidates(initial, fixed)
        self.model = Model(sample.w, *next(self.options))
        self.reparses = 0

    def propose(self, ticks):
        return self.model.propose(ticks-self.start)

    def block(self, ticks, trials, length):
        return self.model.block(ticks-self.start, trials, length)

    def data(self, ticks):
        return self.model.data(ticks)

    def accept(self, ticks, trials, good, literal):
        self.model.accept(ticks, trials, good, literal)
        if self.model.budget is None or self.model.charges <= self.model.budget:
            return
        source = self.model.data(ticks+good+int(literal is not None))
        for stride, budget in self.options:
            self.reparses += 1
            successor = Model(self.sample.w, stride, budget)
            if successor.fit(self.sample, source):
                self.model = successor
                return


class Gaps:
    """The two local equations of carry-return-ties.md."""

    frame = staticmethod(gap_frame)

    def __init__(self, n):
        width = n-1
        self.initial = (0,)*width
        self.state_keys = [('A', i) for i in range(width)]
        self.keys = self.state_keys.copy()
        self.laws = []
        c, time = ('A', 0), -1
        for i in range(width-1):
            a, b = ('A', i), ('A', i+1)
            after, r = ('C', i+1), ('R', i)
            self.keys.extend((after, r))
            self.laws.append((None, [(a, 0, twice), (c, time, bias), (b, -1, zero), (r, 0, neg)]))
            self.laws.append((None, [(a, 0, None), (after, 0, None), (c, time, neg), (b, -1, neg)]))
            c, time = after, 0
        self.laws.append((None, [(('A', width-1), 0, None), (c, time, last)]))

    @staticmethod
    def terminal(state):
        return int(sum(state) == len(state))


class Parities:
    """Prefix parities and one equation mod four per gate."""

    def __init__(self, n):
        length = 2*n
        self.initial = tuple(min(i+1, n) % 2 for i in range(length))
        self.state_keys = list(range(length))
        self.keys = self.state_keys + [~i for i in range(length-2)]
        self.laws = [(None, [(i, 0, None), (i, -1, neg)]) for i in (0, length-1)]
        for i in range(length-2):
            terms = [(i+1, 0, twice), (i+1, -1, twice), (i, 0, None),
                     (i+2, -1, neg), (~i, 0, None)]
            if i:
                terms.append((i-1, 0, neg))
            self.laws.append((4, terms))

    @staticmethod
    def frame(state):
        ones, after = parity_frame(state)
        ones.add(0)
        if after[-1]:
            ones.add(len(after)-1)
        return dict.fromkeys(ones, 1), after

    @staticmethod
    def terminal(state):
        return state[-2] ^ state[-3]


class Strides:
    """Packed counter with automatic per-history strides or a fixed partial map."""

    history = History
    word_table = Words
    sample_table = Sample

    def __init__(self, initial_budget=128, circuit=Gaps):
        if type(initial_budget) is not int or initial_budget <= 0:
            raise ValueError('use a positive budget')
        self.initial_budget = initial_budget
        self.circuit = circuit

    def agree(self, first, offers, ticks):
        if any(s.at(self.words, 0) != first.get(key, 0) for key, s in offers.items()):
            return 0
        good = ticks
        for modulus, law in self.spec.laws:
            if good <= 1:
                break
            good = self.sample.sum(offers, law, good, modulus)
        return good

    def state(self, offers, index):
        return tuple(offers[key].at(self.words, index) for key in self.spec.state_keys)

    def advance(self, state, ticks, horizon):
        histories, work = self.histories, self.work
        while ticks < horizon:
            work.rounds += 1
            trials = {}
            length = horizon-ticks
            for key, h in histories.items():
                trials[key], limit = h.propose(ticks)
                length = min(length, limit)
            first, successor = self.spec.frame(state)
            good = 0
            if length:
                offers = {key: h.block(ticks, trials[key], length)
                          for key, h in histories.items()}
                good = self.agree(first, offers, length)
                if good:
                    state = self.state(offers, good-1)
                    work.copied += good
                    work.longest = max(work.longest, good)
                if good < length:
                    work.conflicts += 1
                    if good:
                        first, successor = self.spec.frame(state)
            literal = not length or good < length
            if literal:
                state = successor
                work.literals += 1
            for key, h in histories.items():
                value = first.get(key, 0) if literal else None
                h.accept(ticks, trials[key], good, value)
            ticks += good+int(literal)
        return state

    def packed(self, n, strides=None):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.words = self.word_table()
        self.sample = self.sample_table(self.words)
        self.work = Work()
        self.histories = {}
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        self.spec = self.circuit(n)
        if strides is None:
            strides = {}
        for key in self.spec.keys:
            self.histories[key] = self.history(self.sample, self.initial_budget, strides.get(key))
        ticks, half = 0, 1
        state = self.spec.initial
        while True:
            state = self.advance(state, ticks, 2*half)
            data = {key: self.histories[key].data(2*half) for key in self.spec.state_keys}
            hits = Progression(1, half)
            for text in data.values():
                hits = hits.intersect(text.matches(self.words))
                if hits is None:
                    break
            if hits is not None:
                p = hits.first
                break
            ticks, half = 2*half, 2*half
        epsilon = 0 if p % 2 else self.spec.terminal(self.state(data, p//2-1))
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
