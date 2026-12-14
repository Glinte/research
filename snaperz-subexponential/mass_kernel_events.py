"""Verify active rank gates without listing or timing their skipped ticks."""

from dataclasses import dataclass
from functools import cache
from typing import NamedTuple

from level_history import Check as Projections
from local_history import Predictor, Work
from local_history_words import Words
from rank_history import D, F, J, U, sweep


LEFT = 0
RIGHT = 1
GATE = 2
TRACKS = (LEFT, RIGHT, GATE)


@dataclass(frozen=True)
class Link:
    neighbor: int
    resume: bool


@dataclass(frozen=True)
class Gate:
    motion: int
    left: bool
    right: bool
    resume: bool


def events(row):
    """Three separate letters per active cut. Cuts zero and n are sentinels."""
    after, visits = sweep(row)
    active = [0]+[i for (i, _), v in visits.items() if v.move != F]+[len(row)]
    output = {}
    for left, i, right in zip(active, active[1:], active[2:]):
        move = visits[i, row[i]].move
        resume = row[i]-row[i-1] > 1
        output[i, LEFT] = left
        output[i, RIGHT] = Link(right, resume)
        output[i, GATE] = Gate(move, left == i-1, right == i+1, resume)
    return after, output


def local_left(e):
    return e.left


def local_right(e):
    return e.right, e.resume


@cache
def adjacent_left(i):
    return lambda p: p == i-1


@cache
def adjacent_right(i):
    return lambda q: (q.neighbor == i+1, q.resume)


def invalid_gap(e, following):
    if following.resume and e.motion != D:
        return 1
    return None


@cache
def invalid_predecessor(i):
    minimum = 0 if i == 1 else 1

    def test(prev, p):
        if not minimum <= p < i or p < prev-1:
            return 1
        return None

    return test


@cache
def invalid_successor(i, n):
    def test(prev, q):
        if not i < q.neighbor <= n:
            return 1
        if min(q.neighbor, prev.neighbor) > i+1 and q.neighbor != prev.neighbor:
            return 1
        return None

    return test


@cache
def invalid_gate(i):
    def test(prev, e):
        if e.motion not in (U, D, J):
            return 1
        if i == 1 or not e.left:
            if e.resume or (e.motion == U) != (prev.motion == D):
                return 1
        elif e.resume:
            if e.motion != U:
                return 1
        elif prev.motion == D and e.motion == U:
            return 1
        return None

    return test


def send_near(prev, e):
    return (e.motion, not prev.right) if e.right else None


def receive_near(prev, e):
    if not e.left:
        return None
    if e.resume or prev.motion == D:
        return D, e.resume
    return (U if e.motion == U else J), False


@cache
def send_far(h, j):
    return lambda prev, q: prev.neighbor == h+1 if q.neighbor == j else None


@cache
def receive_far(h):
    return lambda prev, p: prev == h+1 if p == h else None


@cache
def gap_out(j):
    return lambda e, following: following.resume if e.neighbor == j else None


@cache
def gap_in(h):
    return lambda p, following: following == h-1 if p == h else None


@cache
def bypass(h):
    """Successor on the first event skipping a newly inactive h+1."""
    def project(prev, e):
        if prev.neighbor == h+1 and e.neighbor > h+1:
            return e.neighbor
        return None

    return project


def before_gap(e, following):
    return e.neighbor if following.resume else None


@cache
def routed(j):
    return lambda e: 1 if e.neighbor == j else None


class Prefix(NamedTuple):
    row: tuple
    counts: dict


class EventCheck:
    """Read proposed histories from the root, using only compressed words."""

    def __init__(self, words):
        self.w = words
        self.maps = Projections(words)
        self.outgoing = cache(self._outgoing)
        self.displacement = cache(self._displacement)

    def _outgoing(self, n, h, x, state):
        """Track the excursion of rank h+1 while cut h+1 is inactive."""
        if self.w.children[x]:
            a, b = self.w.children[x]
            state = self.outgoing(n, h, a, state)
            return None if state is None else self.outgoing(n, h, b, state)
        e = self.w.value[x]
        if h == n-1 and e.motion == J:
            return None
        if e.right:
            if state and (state != 1 or e.motion != D):
                return None
            return 0
        if e.motion == J:
            return None
        state -= e.motion
        return state if 0 < state <= n else None

    def _displacement(self, x):
        """Total and minimum displacement over nonempty prefixes."""
        if self.w.children[x]:
            a, b = self.w.children[x]
            u, low = self.displacement(a)
            v, rest = self.displacement(b)
            return u+v, min(low, u+rest)
        k = self.w.value[x].motion
        d = 0 if k == J else k
        return d, d

    def read(self, n, offers, ticks):
        """Read the routed lengths in increasing order, rejecting any shortage."""
        w = self.w
        counts = [0]*n
        counts[1] = ticks
        data = {}
        for i in range(1, n):
            length = counts[i]
            if not 0 < length <= ticks:
                return None
            for side in TRACKS:
                x = offers.get((i, side), 0)
                if w.size[x] < length:
                    return None
                data[i, side] = w.slice(x, 0, length)
            for j in range(i+1, n):
                counts[j] += w.size[self.maps.image(data[i, RIGHT], routed(j))]
        return data

    def prefix(self, n, offers, ticks, exclude_return=True):
        if n < 2 or ticks <= 0:
            raise ValueError("need at least two particles and a positive duration")
        data = self.read(n, offers, ticks)
        if data is None:
            return None
        w, image = self.w, self.maps.image
        row = [0]
        before, after = {}, {}
        active = True
        for i in range(1, n):
            a, b, gate = (data[i, k] for k in TRACKS)
            motion = D if i == n-1 else J
            if (w.at(a, 0) != i-1 or w.at(b, 0) != Link(i+1, False)
                    or w.at(gate, 0) != Gate(motion, True, True, False)
                    or not w.equal(image(a, adjacent_left(i)), image(gate, local_left))
                    or not w.equal(image(b, adjacent_right(i)), image(gate, local_right))):
                return None
            heads = i-1, Link(i+1, False), Gate(J, True, True, False)
            tails = -1, Link(-1, not active), Gate(F, False, False, not active)
            for side in TRACKS:
                word = data[i, side]
                before[i, side] = w.join(w.letter(heads[side]), word)
                after[i, side] = w.join(word, w.letter(tails[side]))
            if (image(before[i, LEFT], invalid_predecessor(i), True)
                    or image(before[i, RIGHT], invalid_successor(i, n), True)
                    or image(before[i, GATE], invalid_gate(i), True)
                    or image(after[i, GATE], invalid_gap, True)
                    or self.outgoing(n, i, gate, 0) is None):
                return None
            active = w.at(b, w.size[b]-1).neighbor == i+1
            end, low = self.displacement(gate)
            if exclude_return and i == n-1 and low <= 0:
                return None
            row.append(end)

        for h in range(1, n-1):
            x = image(before[h, RIGHT], bypass(h), True)
            y = image(after[h+1, RIGHT], before_gap, True)
            if not w.equal(x, y):
                return None
            for j in range(h+1, n):
                if j == h+1:
                    x = image(before[h, GATE], send_near, True)
                    y = image(before[j, GATE], receive_near, True)
                else:
                    x = image(before[h, RIGHT], send_far(h, j), True)
                    y = image(before[j, LEFT], receive_far(h), True)
                if not w.equal(x, y):
                    return None
                x = image(after[h, RIGHT], gap_out(j), True)
                y = image(after[j, LEFT], gap_in(h), True)
                if not w.equal(x, y):
                    return None
        return Prefix(tuple(row), {k: w.size[x] for k, x in data.items()})


class EventHistories:
    """Discover the active event lists with independent predictors on each side."""

    emit = staticmethod(events)
    checker = EventCheck
    clocks = tuple((1, side) for side in TRACKS)

    def __init__(self):
        self._reset()

    def _reset(self):
        self.words = Words()
        self.verify = self.checker(self.words)
        self.histories = {}
        self.work = Work()

    def _propose(self, after, letters):
        w, table = self.words, self.histories
        trials = {key: copy for key, h in table.items() if (copy := h.propose())}
        if any(key not in trials or w.at(table[key].data, trials[key].start) != e
               for key, e in letters.items()):
            return None

        # Cut one sees every sweep. Other offers can last for more ticks
        # than their lengths, or be empty during an entire proposed copy.
        upper = min(trials[key].length for key in self.clocks)
        lengths = {key: w.size[h.data] for key, h in table.items()}
        done = lengths[self.clocks[0]]
        used = dict.fromkeys(letters, 1)
        lower = 1
        if upper > 1:
            data = {key: h.data for key, h in table.items()}
            for key, c in trials.items():
                x = data[key]
                data[key] = w.join(x, w.slice(x, c.start, c.start+c.length))
            while lower < upper:
                mid = (lower+upper+1)//2
                result = self.verify.prefix(len(after), data, done+mid)
                if result is None:
                    upper = mid-1
                else:
                    after = result.row
                    used = {k: size-lengths[k] for k, size in result.counts.items()
                            if size > lengths[k]}
                    lower = mid
        exhausted = False
        for key, length in used.items():
            trial = trials[key]
            table[key].copy(trial.start, length)
            exhausted |= length == trial.length
        self.work.copied += lower
        self.work.longest = max(self.work.longest, lower)
        return after, exhausted

    def _last_position(self, n, data, ticks):
        prefix = self.verify.read(n, data, ticks)
        last, _ = self.verify.displacement(prefix[n-1, GATE])
        return last

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self._reset()
        row = (0,)*n
        while True:
            after, letters = self.emit(row)
            if not after[-1]:
                break
            self.work.rounds += 1
            result = self._propose(after, letters)
            if result is not None:
                row, exhausted = result
                if exhausted:
                    continue
                after, letters = self.emit(row)
                if not after[-1]:
                    break
                self.work.conflicts += 1
            for key, e in letters.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(self.words)
                self.histories[key].put(e)
            row = after
            self.work.literals += 1

        period = self.work.literals+self.work.copied+1
        epsilon = 0
        if period % 2 == 0:
            data = {key: h.data for key, h in self.histories.items()}
            epsilon = int(self._last_position(n, data, period//2) == n-1)
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
