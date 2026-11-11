"""Complete exact first Q returns for (1,1,b,1,a,c,1), b>=18, a=4,5,6, c>=19.

The compiler explores unbounded residue boxes once. Its finite output is
independent of queried mass. It does not claim that this source family is
invariant or that its component sums are full periods.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from five_cell_certificate import match
from six_return_certificate import transition
from seven_boundary_drift_certificate import verify_drifts
from seven_channel_certificate import INITIAL, observations


# Dense bivariate degree-two basis: 1,b,c,b^2,bc,c^2.
POWERS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
ZERO = (Fraction(0),) * 6


def add(*polynomials):
    return tuple(sum(terms) for terms in zip(*polynomials))


def scale(polynomial, scalar):
    return tuple(value * scalar for value in polynomial)


def constant(value):
    return (Fraction(value),) + ZERO[1:]


def multiply(first, second):
    result = list(ZERO)
    for x, (bx, cx) in zip(first, POWERS):
        for y, (by, cy) in zip(second, POWERS):
            if not x or not y:
                continue
            power = bx + by, cx + cy
            if power not in POWERS:
                raise AssertionError('clock degree exceeded two')
            result[POWERS.index(power)] += x * y
    return tuple(result)


def evaluate(polynomial, b, c):
    value = sum(coefficient * b**i * c**j for coefficient, (i, j) in zip(polynomial, POWERS))
    if value.denominator != 1:
        raise AssertionError('nonintegral weight on its residue domain')
    return value.numerator


def normalize(box, residues):
    if box is None:
        return None
    result = list(box)
    for index, residue in residues.items():
        low, high = result[index]
        low += (residue - low) % 4
        if high is not None:
            high -= (high - residue) % 4
            if low > high:
                return None
        result[index] = low, high
    return tuple(result)


def expression(box, value):
    index, offset = value
    return ((-1, box[index][0] + offset)
            if index >= 0 and box[index][0] == box[index][1] else value)


def polynomial(box, value):
    index, offset = expression(box, value)
    result = list(constant(offset))
    if index >= 0:
        if index not in (1, 4):
            raise AssertionError('unexpected free variable')
        result[1 if index == 1 else 2] += 1
    return tuple(result)


def combine(box, first, second, offset):
    first, second = expression(box, first), expression(box, second)
    if first[0] >= 0 and second[0] >= 0:
        raise AssertionError('unhandled merger of two free coordinates')
    return max(first[0], second[0]), first[1] + second[1] + offset


def split(box, tests, residues):
    yes, no = match(box, tests)
    return normalize(yes, residues), [part for old in no if (part := normalize(old, residues)) is not None]


@dataclass(frozen=True)
class Rule:
    small_a: int
    residues: tuple
    bounds: tuple
    tail: tuple
    clock: tuple
    visits: tuple
    returns: tuple
    operations: int
    jumps: int

    def contains(self, b, a, c):
        return (a == self.small_a and (b % 4, c % 4) == self.residues
                and all(value >= low and (high is None or value <= high)
                        for value, (low, high) in zip((b, c), self.bounds)))

    def apply(self, b, a, c):
        if not self.contains(b, a, c):
            raise ValueError('source outside the rule domain')
        original = (1, b, 1, a, c, 1)
        endpoint = (1,) + tuple((original[index] if index >= 0 else 0) + offset
                                for index, offset in self.tail)
        return dict(endpoint=endpoint, elapsed=evaluate(self.clock, b, c),
                    terminal_visits=evaluate(self.visits, b, c),
                    head_one_returns=evaluate(self.returns, b, c))


def _compile(small_a, rb, rc, cap=256):
    residues = {1: rb, 4: rc}
    initial = normalize(((1, 1), (18, None), (1, 1), (small_a, small_a),
                         (19, None), (1, 1)), residues)
    mass_plus_eight = (Fraction(small_a + 12), Fraction(1), Fraction(1), *ZERO[3:])
    pending = [(initial, INITIAL, ZERO, ZERO, ZERO, 0, 0)]
    rules, work = [], Counter()
    while pending:
        box, state, clock, visits, returns, depth, jumps = pending.pop()
        work['symbolic_pre_states'] += 1
        state = tuple(expression(box, value) for value in state)
        if depth:
            hit, rest = split(box, ((state[0], 1, 1), (state[2], 1, 1), (state[5], 1, 1)), residues)
            if hit is not None:
                rules.append(Rule(small_a, (rb, rc), (hit[1], hit[4]), state,
                                  clock, visits, returns, depth, jumps))
                work['maximum_operations'] = max(work['maximum_operations'], depth)
                work['maximum_jumps'] = max(work['maximum_jumps'], jumps)
        else:
            rest = [box]
        if depth >= cap and rest:
            raise AssertionError('unclassified unbounded domain at operation cap')
        for kind, low_b, high_b in (('wide', 2, 2), ('wide', 6, None), ('thin', 3, 3), ('thin', 4, None)):
            following = []
            tests = ((state[0], 1, 1), (state[2], 1, 1), (state[1], low_b, high_b),
                     (state[3], 2 if kind == 'wide' else 8, None),
                     (state[4], 4 if kind == 'wide' else 2, None if kind == 'wide' else 2),
                     (state[5], 4 if kind == 'wide' else 2, None))
            for domain in rest:
                yes, no = split(domain, tests, residues)
                following.extend(no)
                if yes is None:
                    continue
                work[kind + '_jump_domains'] += 1
                tail = [expression(yes, value) for value in state]
                if kind == 'wide':
                    index, offset = tail[-1]
                    residue = (offset + (residues[index] if index >= 0 else 0)) % 4
                    repeats = scale(add(polynomial(yes, tail[-1]), constant(-residue)), Fraction(1, 4))
                    added_visits = add(scale(repeats, 5), constant(-int(residue <= 1)))
                    added_returns = scale(repeats, 8)
                    tail[1] = combine(yes, tail[1], tail[-1], -residue)
                    tail[-1] = (-1, residue)
                else:
                    repeats = add(polynomial(yes, tail[-1]), constant(-1))
                    added_visits = add(scale(repeats, 8), constant(int(low_b == 3) - 1))
                    added_returns = scale(repeats, 6)
                    tail[1] = combine(yes, tail[1], tail[-1], -1)
                    tail[-1] = (-1, 1)
                pending.append((yes, tuple(tail), add(clock, multiply(repeats, mass_plus_eight)),
                                add(visits, added_visits), add(returns, added_returns), depth + 1, jumps + 1))
            rest = following
        for domain in rest:
            for observed, added in observations(domain, state):
                observed = normalize(observed, residues)
                if observed is None:
                    continue
                for part, target in transition(observed, state):
                    part = normalize(part, residues)
                    if part is not None:
                        pending.append((part, target, add(clock, polynomial(part, state[0]), constant(1)),
                                        add(visits, constant(added)), add(returns, constant(1)), depth + 1, jumps))
    return rules, work


def verify_partition(rules):
    """Exact disjoint geometric coverage on each of the 48 residue quadrants."""
    for small_a in (4, 5, 6):
        for rb in range(4):
            for rc in range(4):
                group = [rule for rule in rules if (rule.small_a, rule.residues) == (small_a, (rb, rc))]
                base = (18 + (rb - 18) % 4, 19 + (rc - 19) % 4)
                total = Fraction(0)
                for rule in group:
                    mass = Fraction(1)
                    for origin, (low, high) in zip(base, rule.bounds):
                        if low < origin or (low - origin) % 4 or (high is not None and (high < low or (high - origin) % 4)):
                            raise AssertionError('invalid residue-box bounds')
                        lo, hi = (low - origin) // 4, None if high is None else (high - origin) // 4
                        mass *= Fraction(1, 2**lo) - (Fraction(1, 2**(hi + 1)) if hi is not None else 0)
                    total += mass
                for first, second in combinations(group, 2):
                    if not any((hi is not None and hi < other_lo) or (other_hi is not None and other_hi < lo)
                               for (lo, hi), (other_lo, other_hi) in zip(first.bounds, second.bounds)):
                        raise AssertionError('overlapping residue rules')
                if total != 1:
                    raise AssertionError('rules do not cover the complete residue quadrant')


@lru_cache(maxsize=1)
def compiled_rules():
    verify_drifts()
    rules, work = [], Counter()
    for a in (4, 5, 6):
        for rb in range(4):
            for rc in range(4):
                local, costs = _compile(a, rb, rc)
                rules.extend(local)
                for key, value in costs.items():
                    work[key] = max(work[key], value) if key.startswith('maximum_') else work[key] + value
    verify_partition(rules)
    work.setdefault('wide_jump_domains', 0)
    work.setdefault('thin_jump_domains', 0)
    return tuple(rules), dict(work)


def first_return(b, a, c):
    if any(type(value) is not int for value in (b, a, c)) or b < 18 or a not in (4, 5, 6) or c < 19:
        raise ValueError('integers b>=18, a in {4,5,6}, c>=19 required')
    rules, _ = compiled_rules()
    matches = [rule for rule in rules if rule.contains(b, a, c)]
    if len(matches) != 1:
        raise AssertionError('invalid source-rule partition')
    return matches[0].apply(b, a, c)


if __name__ == '__main__':
    import json
    rules, work = compiled_rules()
    print(json.dumps(dict(rules=len(rules), by_small_a=dict(Counter(rule.small_a for rule in rules)), work=work), indent=2))
