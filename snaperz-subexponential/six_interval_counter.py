"""Compile six-cell returns into weighted interval isometries and count orbits.

Compilation follows the proved bounded return program symbolically in
one residue-class coordinate. All interval lengths and masses are binary;
neither a mass-sized section nor a source orbit is enumerated.
"""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product

from affine_interval_orbits import Weight, marked_orbit_sum, pairing
from four_cell_dynamics import checked_word, inject
from six_cell_returns import checked_tail, count_orbit as reference_counter, enter_section, smaller_piece


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(x, factor):
    return x[0] * factor, x[1] * factor


def value(expression, point):
    return expression[0] * point + expression[1]


def restrict(domain, expression, lower=None, upper=None):
    lo, hi = domain
    slope, offset = expression
    if slope == 0:
        return domain if ((lower is None or lower <= offset)
                          and (upper is None or offset <= upper)) else None
    if slope < 0:
        return restrict(domain, (-slope, -offset),
                        None if upper is None else -upper,
                        None if lower is None else -lower)
    if lower is not None:
        lo = max(lo, -((offset - lower) // slope))
    if upper is not None:
        hi = min(hi, (upper - offset) // slope)
    return (lo, hi) if lo <= hi else None


def match(domain, tests):
    failures = []
    for expression, lower, upper in tests:
        if lower is not None:
            part = restrict(domain, expression, None, lower - 1)
            if part is not None:
                failures.append(part)
        if upper is not None:
            part = restrict(domain, expression, upper + 1, None)
            if part is not None:
                failures.append(part)
        domain = restrict(domain, expression, lower, upper)
        if domain is None:
            break
    return domain, failures


def gate(domain, state, index, work):
    work['symbolic_gate_nodes'] += 1
    for low, high in ((0, 0), (1, 1), (2, None)):
        part = restrict(domain, state[index], low, high)
        if part is None:
            continue
        target = list(state)
        if low == 1:
            target[index:index + 2] = add(state[index + 1], (0, 1)), (0, 0)
        elif low == 2:
            target[index:index + 2] = add(state[index], (0, -1)), add(state[index + 1], (0, 1))
        yield part, tuple(target)


def sweep(domain, state, work):
    pending = [(domain, state)]
    for index in range(len(state) - 1):
        pending = [result for part, word in pending for result in gate(part, word, index, work)]
    return pending


def transition(domain, tail, work):
    for count in range(5):
        part = restrict(domain, tail[0], count, count if count < 4 else None)
        if part is None:
            continue
        pending = sweep(part, ((0, 0),) + tail[1:], work)
        for _ in range(count):
            pending = [result for region, word in pending
                       for result in sweep(region, (add(word[0], (0, 1)),) + word[1:], work)]
        for region, word in pending:
            if count == 4:
                if any(value(word[-1], t) != 0 for t in region):
                    raise AssertionError('symbolic injection did not saturate')
                word = word[:-1] + (add(tail[0], (0, -4)),)
            yield region, word


def observation(domain, tail, work):
    """Exact integer terminal count on one head-one excursion."""
    for lower, upper in ((0, 0), (1, 1), (2, 2), (3, 3), (4, 5), (6, None)):
        part = restrict(domain, tail[0], lower, upper)
        if part is None:
            continue
        pending = [(part, ((0, 1),) + tail, int(lower == 6))]
        explicit = min(lower + 1, 5)
        for step in range(explicit):
            following = []
            for region, word, visits in pending:
                yes, no = match(region, ((word[-1], 1, 1),))
                pieces = [(p, visits) for p in no]
                if yes is not None:
                    pieces.append((yes, visits + 1))
                for p, count in pieces:
                    if step + 1 == explicit:
                        following.append((p, word, count))
                    else:
                        following.extend((q, target, count) for q, target in sweep(p, word, work))
            pending = following
        for region, _, visits in pending:
            yield region, visits


def section_parts(domain, state):
    pending, inside, outside = [(domain, 0, 0)], [], []
    while pending:
        region, index, small = pending.pop()
        if small >= 3:
            inside.append(region)
        elif small + 5 - index < 3:
            outside.append(region)
        else:
            for lower, upper, increment in ((0, 5, 1), (6, None, 0)):
                part = restrict(region, state[index], lower, upper)
                if part is not None:
                    pending.append((part, index + 1, small + increment))
    return inside, outside


def corridor_tests(state):
    return tuple((expression, low, high) for expression, low, high in
                 zip(state, (1, 10, 3, 8, 6), (1, None, 3, None, None)))


@dataclass(frozen=True)
class Chart:
    key: tuple
    lo: int
    hi: int
    state: tuple
    start: int


@dataclass(frozen=True)
class ReturnPiece:
    lo: int
    hi: int
    sign: int
    shift: int
    clock: tuple
    visits: tuple


def chart_key(tail):
    large = tuple(i for i, a in enumerate(tail) if a > 5)
    small = tuple(a for a in tail if a <= 5)
    return large, small, tail[large[0]] % 4 if len(large) == 2 else 0


class SectionModel:
    def __init__(self, mass, work=None, *, max_pieces=None):
        if (type(mass) is not int or mass < 1 or max_pieces is not None
                and (type(max_pieces) is not int or max_pieces < 1)):
            raise ValueError('positive integer mass and optional positive piece cap required')
        self.mass = mass
        self.work = Counter() if work is None else work
        self.charts, self.size = [], 0
        self._charts()
        self.by_key = {chart.key: chart for chart in self.charts}
        self.starts = [chart.start for chart in self.charts]
        self.pieces = []
        for chart in self.charts:
            for domain, target, clock, visits in self._returns(chart):
                self._export(chart, domain, target, clock, visits)
                if max_pieces is not None and len(self.pieces) > max_pieces:
                    raise RuntimeError('interval compilation piece cap exceeded')
        self.pieces.sort(key=lambda piece: piece.lo)
        merged = []
        for p in self.pieces:
            if (merged and merged[-1].hi + 1 == p.lo
                    and (merged[-1].sign, merged[-1].shift, merged[-1].clock, merged[-1].visits)
                    == (p.sign, p.shift, p.clock, p.visits)):
                previous = merged.pop()
                p = ReturnPiece(previous.lo, p.hi, p.sign, p.shift, p.clock, p.visits)
            merged.append(p)
        self.pieces = merged
        self.piece_starts = [p.lo for p in self.pieces]
        self.pairings, self.weights = [], []
        images, cursor = [], 1
        for p in self.pieces:
            if p.lo != cursor:
                raise AssertionError('source interval partition failed')
            cursor = p.hi + 1
            ends = sorted((p.sign * p.lo + p.shift, p.sign * p.hi + p.shift))
            images.append(tuple(ends))
            g = pairing(p.lo, p.hi, *ends, p.sign)
            if not g.identity:
                self.pairings.append(g)
            self.weights.append(Weight(p.lo, p.hi, (p.clock[0], p.visits[0], 0),
                                       (p.clock[1], p.visits[1], 1)))
            if min(value(p.clock, p.lo), value(p.clock, p.hi)) <= 0:
                raise AssertionError('nonpositive return clock')
            if min(value(p.visits, p.lo), value(p.visits, p.hi)) < 0:
                raise AssertionError('negative terminal count')
        if cursor != self.size + 1:
            raise AssertionError('incomplete source coverage')
        cursor = 1
        for lo, hi in sorted(images):
            if lo != cursor:
                raise AssertionError('target intervals do not form a permutation')
            cursor = hi + 1
        if cursor != self.size + 1:
            raise AssertionError('incomplete image coverage')
        self.work['compiled_charts'] += len(self.charts)
        self.work['compiled_pieces'] += len(self.pieces)

    def _charts(self):
        for large_count in range(3):
            for large in combinations(range(5), large_count):
                small_positions = tuple(i for i in range(5) if i not in large)
                for small in product(range(6), repeat=5 - large_count):
                    remainder = self.mass - 1 - sum(small)
                    if (large_count == 0 and remainder != 0) or (large_count and remainder < 6 * large_count):
                        continue
                    state = [(0, 0)] * 5
                    for i, a in zip(small_positions, small):
                        state[i] = (0, a)
                    for residue in range(4) if large_count == 2 else (0,):
                        if large_count == 2:
                            lo, hi = -((residue - 6) // 4), (remainder - 6 - residue) // 4
                            if lo > hi:
                                continue
                            state[large[0]], state[large[1]] = (4, residue), (-4, remainder - residue)
                        else:
                            lo = hi = 0
                            if large_count:
                                state[large[0]] = (0, remainder)
                        sample = tuple(value(x, lo) for x in state)
                        if smaller_piece(sample):
                            continue
                        key = large, small, residue
                        self.charts.append(Chart(key, lo, hi, tuple(state), self.size + 1))
                        self.size += hi - lo + 1

    def rank(self, tail):
        z = checked_tail(tail)
        if sum(z) != self.mass - 1 or chart_key(z) not in self.by_key:
            raise ValueError('tail outside this section mass shell')
        chart = self.by_key[chart_key(z)]
        large, _, residue = chart.key
        parameter = (z[large[0]] - residue) // 4 if len(large) == 2 else 0
        return chart.start + parameter - chart.lo

    def unrank(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('section rank outside range')
        chart = self.charts[bisect_right(self.starts, rank) - 1]
        parameter = rank - chart.start + chart.lo
        return tuple(value(x, parameter) for x in chart.state)

    def return_at(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('section rank outside range')
        p = self.pieces[bisect_right(self.piece_starts, rank) - 1]
        return dict(tail=self.unrank(p.sign * rank + p.shift),
                    elapsed=value(p.clock, rank), terminal_visits=value(p.visits, rank))

    def _returns(self, chart):
        pending = [((chart.lo, chart.hi), chart.state, (0, 0), (0, 0), 0)]
        while pending:
            domain, state, clock, visits, steps = pending.pop()
            self.work['symbolic_return_nodes'] += 1
            self.work['maximum_explicit_returns'] = max(self.work['maximum_explicit_returns'], steps)
            if domain[0] == domain[1]:
                state = tuple((0, value(x, domain[0])) for x in state)
            outside = [domain]
            if steps:
                inside, outside = section_parts(domain, state)
                for part in inside:
                    yield part, state, clock, visits
            remaining = []
            for region in outside:
                yes, no = match(region, corridor_tests(state)) if steps else (None, [region])
                if yes is not None:
                    _, a, _, b, c = state
                    if a[0] % 4:
                        raise AssertionError('corridor parameter lost its residue class')
                    q = (a[0] // 4, (a[1] - 6) // 4)
                    final = add(a, scale(q, -4))
                    target = ((0, 1), add(b, add(scale(q, 4), (0, 2))), (0, 1),
                              add(c, (0, 4)), add(final, (0, -4)))
                    self.work['compiled_corridor_branches'] += 1
                    yield (yes, target,
                           add(clock, add(scale(q, self.mass + 10), add(final, (0, 3)))),
                           add(visits, add(scale(q, 4), (0, 1))))
                remaining.extend(no)
            for region in remaining:
                if steps == 13:
                    raise AssertionError('symbolic return exceeded the universal bound')
                for part, count in observation(region, state, self.work):
                    for piece, target in transition(part, state, self.work):
                        pending.append((piece, target, add(clock, add(state[0], (0, 1))),
                                        add(visits, (0, count)), steps + 1))

    def _export(self, source, domain, target, clock, visits):
        pending = [(domain, 0)]
        while pending:
            region, index = pending.pop()
            if index < 5:
                for low in range(7):
                    part = restrict(region, target[index], low, low if low < 6 else None)
                    if part is not None:
                        pending.append((part, index + 1))
                continue
            sample = tuple(value(x, region[0]) for x in target)
            chart = self.by_key[chart_key(sample)]
            large, _, residue = chart.key
            if len(large) == 2:
                a, b = target[large[0]]
                if a % 4:
                    raise AssertionError('output residue chart is not fixed')
                target_rank = a // 4, (b - residue) // 4 + chart.start - chart.lo
            else:
                target_rank = 0, chart.start
            lo, hi = (source.start + t - source.lo for t in region)
            shift_parameter = source.lo - source.start
            if lo == hi:
                sign, shift = 1, value(target_rank, region[0]) - lo
            else:
                sign, shift = target_rank[0], target_rank[1] + target_rank[0] * shift_parameter
                if sign not in (-1, 1):
                    raise AssertionError('return piece is not an interval isometry')
            self.pieces.append(ReturnPiece(
                lo, hi, sign, shift,
                (clock[0], clock[1] + clock[0] * shift_parameter),
                (visits[0], visits[1] + visits[0] * shift_parameter)))


def count_orbit(state, work=None, *, model=None):
    x = checked_word(state)
    if len(x) != 6:
        raise ValueError('six coordinates required')
    work = Counter() if work is None else work
    if x[0] == 0:
        return reference_counter(x, work)
    z = inject(x[1:], x[0] - 1, work)
    entrance = enter_section(z, work)
    if entrance['kind'] != 'section':
        result = reference_counter(x, work)
        if result['mode'] == 'section':
            raise AssertionError('unbounded section iteration entered a bounded fallback')
        return result
    if model is None:
        model = SectionModel(sum(x), work)
    elif model.mass != sum(x):
        raise ValueError('compiled model has the wrong mass')
    period, visits, returns = marked_orbit_sum(model.size, model.pairings, model.weights,
                                              model.rank(entrance['tail']), work)
    return dict(period=period, terminal_visits=visits, section_returns=returns, mode='interval')
