"""Exact unbounded-domain certificate for the six-cell arithmetic section.

This is distinct from six_cell_certificate.py, the older six-cell floor
invariant. Here the variables are the five cells after a leading one.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations

from five_cell_certificate import equal, gate, match, plus, restrict


INITIAL = tuple((i, 0) for i in range(5))


def sweep_parts(box, state):
    parts = [(box, state)]
    for index in range(len(state) - 1):
        parts = [piece for domain, word in parts for piece in gate(domain, word, index)]
    return parts


def transition(box, state):
    """Symbolic T=J^a A(0,tail), using the proved injection saturation."""
    width = len(state)
    for count in range(width):
        domain = restrict(box, state[0], count, count if count < width - 1 else None)
        if domain is None:
            continue
        parts = sweep_parts(domain, ((-1, 0),) + state[1:])
        for _ in range(count):
            parts = [piece for part, word in parts
                     for piece in sweep_parts(part, (plus(word[0], 1),) + word[1:])]
        for part, word in parts:
            if count == width - 1:
                if not equal(word[-1], (-1, 0), part):
                    raise AssertionError('failed saturation identity')
                word = word[:-1] + (plus(state[0], -count),)
            yield part, word


def section_parts(box, state):
    """Partition by at least three of the five coordinates being <=5."""
    pending, inside, outside = [(box, 0, 0)], [], []
    while pending:
        domain, index, small = pending.pop()
        if small >= 3:
            inside.append(domain)
            continue
        if small + len(state) - index < 3:
            outside.append(domain)
            continue
        low = restrict(domain, state[index], 0, 5)
        high = restrict(domain, state[index], 6, None)
        if low is not None:
            pending.append((low, index + 1, small + 1))
        if high is not None:
            pending.append((high, index + 1, small))
    return inside, outside


def corridor_tests(state):
    a, b, c, d, e = state
    return ((a, 1, 1), (b, 10, None), (c, 3, 3), (d, 8, None), (e, 6, None))


def certificate():
    cases = []
    pending = [(tuple((0, None) for _ in range(5)), INITIAL, 0)]
    while pending:
        box, state, depth = pending.pop()
        if depth == 0:
            remaining = [box]
            for kind, tests in (
                    ('zero', ((state[0], 0, 0),)),
                    ('pair', ((state[0], 1, 1), (state[1], 0, 0)))):
                rest = []
                for domain in remaining:
                    yes, no = match(domain, tests)
                    if yes is not None:
                        cases.append((yes, kind, 0))
                    rest.extend(no)
                remaining = rest
            if remaining != [box]:
                pending.extend((domain, state, 0) for domain in remaining)
                continue
        if depth and all(equal(a, b, box) for a, b in zip(state, INITIAL)):
            cases.append((box, 'short', depth))
            continue
        inside, outside = section_parts(box, state)
        cases.extend((domain, 'section', depth) for domain in inside)
        rest = []
        for domain in outside:
            yes, no = match(domain, corridor_tests(state))
            if yes is not None:
                cases.append((yes, 'corridor', depth))
            rest.extend(no)
        for domain in rest:
            if depth == 12:
                raise AssertionError('unclassified symbolic domain')
            pending.extend((part, target, depth + 1)
                           for part, target in transition(domain, state))
    return tuple(cases)


def verify_partition(cases):
    """Check disjointness and exact geometric-measure coverage of N^5.

    Give x probability 2^(-sum(x)-5). Each integer has positive mass.
    A finite disjoint union of boxes covers N^5 iff its exact mass is one.
    """
    total = Fraction()
    for box, _, _ in cases:
        if len(box) != 5:
            raise AssertionError('wrong dimension')
        mass = Fraction(1)
        for low, high in box:
            if type(low) is not int or low < 0 or (high is not None and
                    (type(high) is not int or high < low)):
                raise AssertionError('invalid interval')
            mass *= Fraction(1, 2**low) - (Fraction(1, 2**(high + 1))
                                          if high is not None else 0)
        total += mass
    for (first, _, _), (second, _, _) in combinations(cases, 2):
        if not any((high is not None and high < other_low)
                   or (other_high is not None and other_high < low)
                   for (low, high), (other_low, other_high) in zip(first, second)):
            raise AssertionError('overlapping certificate boxes')
    if total != 1:
        raise AssertionError('certificate does not cover the unbounded domain')


def one_transition(box, state):
    outputs = list(transition(box, state))
    if len(outputs) != 1 or outputs[0][0] != box:
        raise AssertionError('unresolved symbolic branch')
    return outputs[0][1]


def _bounds(box, expression):
    index, offset = expression
    if index < 0:
        return offset, offset
    low, high = box[index]
    return low + offset, None if high is None else high + offset


def _section_visits(box, tail):
    """Certify the bounded prefix plus single late visit for corridor paths."""
    low, high = _bounds(box, tail[0])
    if low >= 6:
        explicit, result = 5, 1
    elif low == high:
        explicit, result = min(low + 1, 5), int(low >= 6)
    else:
        raise AssertionError('unresolved excursion duration')
    state = ((-1, 1),) + tail
    for time in range(explicit):
        low, high = _bounds(box, state[-1])
        if low == high == 1:
            result += 1
        elif not (low > 1 or high is not None and high < 1):
            raise AssertionError('unresolved terminal observation')
        if time + 1 < explicit:
            outputs = sweep_parts(box, state)
            if len(outputs) != 1 or outputs[0][0] != box:
                raise AssertionError('unresolved physical-prefix gate')
            state = outputs[0][1]
    return result


def verify_corridor():
    """Six T steps, their clock/readout, and the final two-step exit."""
    box = ((1, 1), (10, None), (3, 3), (8, None), (6, None))
    state, visits, head_terms = INITIAL, [], []
    for _ in range(6):
        inside, _ = section_parts(box, state)
        if inside:
            raise AssertionError('premature section visit in corridor')
        visits.append(_section_visits(box, state))
        head_terms.append(plus(state[0], 1))
        state = one_transition(box, state)
    expected = ((-1, 1), (1, -4), (-1, 3), (3, 4), (4, 0))
    if not all(equal(a, b, box) for a, b in zip(state, expected)):
        raise AssertionError('false six-step drift')
    coefficients, constant = [0] * 5, 0
    for index, offset in head_terms:
        constant += offset
        if index >= 0:
            if box[index][0] == box[index][1]:
                constant += box[index][0]
            else:
                coefficients[index] += 1
    if coefficients != [0, 1, 0, 1, 1] or constant != 15 or sum(visits) != 4:
        raise AssertionError('false corridor clock or observation')
    exit_box = ((1, 1), (6, 9), (3, 3), (8, None), (6, None))
    state, exit_visits = INITIAL, 0
    for _ in range(2):
        if section_parts(exit_box, state)[0]:
            raise AssertionError('premature exit-section visit')
        exit_visits += _section_visits(exit_box, state)
        state = one_transition(exit_box, state)
    expected = ((-1, 1), (3, 2), (-1, 1), (4, 4), (1, -4))
    if (not all(equal(a, b, exit_box) for a, b in zip(state, expected))
            or section_parts(exit_box, state)[1] or exit_visits != 1):
        raise AssertionError('false corridor exit')
    return dict(macro_returns=6, macro_visits=visits,
                macro_clock='A+B+C+15 = M+10', exit_returns=2, exit_visits=1)


def verify_certificate(cases=None):
    cases = certificate() if cases is None else cases
    verify_partition(cases)
    statistics = Counter()
    for box, kind, depth in cases:
        if depth not in range(13):
            raise AssertionError('wrong depth')
        state = INITIAL
        for _ in range(depth):
            state = one_transition(box, state)
        if kind == 'short':
            if depth not in (3, 4, 5, 6, 8, 9, 12) or not all(
                    equal(a, b, box) for a, b in zip(state, INITIAL)):
                raise AssertionError('false return identity')
        elif kind == 'section':
            if depth > 11 or section_parts(box, state)[1]:
                raise AssertionError('false section entrance')
        else:
            tests = (corridor_tests(state) if kind == 'corridor'
                     else ((state[0], 0, 0),) if kind == 'zero'
                     else ((state[0], 1, 1), (state[1], 0, 0)) if kind == 'pair'
                     else None)
            if tests is None or match(box, tests) != (box, []):
                raise AssertionError('false distinguished entrance')
            if (kind == 'corridor' and depth > 5) or (kind != 'corridor' and depth != 0):
                raise AssertionError('wrong entrance depth')
        statistics[f'{kind}:{depth}'] += 1
    return dict(cases=len(cases), cases_by_claim=dict(sorted(statistics.items())),
                corridor=verify_corridor(), coverage='disjoint boxes of exact geometric mass one')


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))
