"""Exact interval-box certificate for the arbitrary-mass five-cell section.

Expressions are (original-coordinate index, integer offset); index -1
denotes a constant. Boxes are products of integer intervals, with None
as an infinite upper bound. No sampled large number represents infinity.
"""

from collections import Counter
from itertools import product


INITIAL = tuple((i, 0) for i in range(4))


def plus(expression, amount):
    return expression[0], expression[1] + amount


def restrict(box, expression, lower, upper):
    index, offset = expression
    if index < 0:
        return box if lower <= offset and (upper is None or offset <= upper) else None
    low, high = box[index]
    low = max(low, lower - offset)
    if upper is not None:
        high = upper - offset if high is None else min(high, upper - offset)
    if high is not None and low > high:
        return None
    return box[:index] + ((low, high),) + box[index + 1:]


def match(box, tests):
    """Partition into a conjunction's true box and disjoint false boxes."""
    failures = []
    for expression, lower, upper in tests:
        if lower > 0:
            no = restrict(box, expression, 0, lower - 1)
            if no is not None:
                failures.append(no)
        if upper is not None:
            no = restrict(box, expression, upper + 1, None)
            if no is not None:
                failures.append(no)
        box = restrict(box, expression, lower, upper)
        if box is None:
            break
    return box, failures


def equal(first, second, box):
    def normalize(expression):
        index, offset = expression
        if index >= 0 and box[index][0] == box[index][1]:
            return -1, offset + box[index][0]
        return expression
    return normalize(first) == normalize(second)


def gate(box, state, index):
    for lower, upper in ((0, 0), (1, 1), (2, None)):
        domain = restrict(box, state[index], lower, upper)
        if domain is None:
            continue
        result = list(state)
        if lower == 1:
            result[index:index + 2] = plus(state[index + 1], 1), (-1, 0)
        elif lower == 2:
            result[index:index + 2] = plus(state[index], -1), plus(state[index + 1], 1)
        yield domain, tuple(result)


def transition(box, state):
    """The proved saturated T formula, with exact branch splitting."""
    for box1, state1 in gate(box, state, 1):
        for box2, state2 in gate(box1, state1, 2):
            for lower, upper in ((0, 0), (1, 1), (2, 2), (3, None)):
                box3 = restrict(box2, state[0], lower, upper)
                if box3 is None:
                    continue
                a, b, c, d = state2
                if lower == 0:
                    yield box3, ((-1, 0), b, c, d)
                    continue
                for box4, (_, b, c, d) in gate(box3, state2, 2):
                    if lower == 1:
                        result = plus(b, 1), (-1, 0), c, d
                    elif lower == 2:
                        result = plus(b, 1), plus(c, 1), (-1, 0), d
                    else:
                        result = plus(b, 1), plus(c, 1), plus(d, 1), plus(a, -3)
                    yield box4, result


def conditions(state):
    a, b, c, _ = state
    return (
        ('zero', ((a, 0, 0),)),
        ('pair', ((a, 1, 1), (b, 0, 0))),
        ('quadratic', ((a, 1, 1), (b, 2, None), (c, 1, 1))),
    )


def certificate():
    result = []
    pending = [(tuple((0, None) for _ in range(4)), INITIAL, 0)]
    while pending:
        box, state, depth = pending.pop()
        if depth and all(equal(a, b, box) for a, b in zip(state, INITIAL)):
            result.append((box, 'short', depth))
            continue
        remaining = [box]
        for name, tests in conditions(state):
            rest = []
            for domain in remaining:
                yes, no = match(domain, tests)
                if yes is not None:
                    result.append((yes, name, depth))
                rest.extend(no)
            remaining = rest
        for domain in remaining:
            if depth == 6:
                raise AssertionError('unclassified symbolic domain')
            pending.extend((part, target, depth + 1)
                           for part, target in transition(domain, state))
    return tuple(result)


def verify_certificate(cases=None):
    """Check coverage, disjointness, symbolic claims and the linear clock bound.

    Coverage uses the exact finite partition induced by ALL box endpoints.
    Its last atom is unbounded. This test does not infer a bound from samples.
    Each identity is then checked with coordinate expressions on its whole box.
    """
    cases = certificate() if cases is None else cases
    cuts = []
    for i in range(4):
        boundaries = {0}
        for box, _, _ in cases:
            low, high = box[i]
            if type(low) is not int or low < 0 or (high is not None and
                    (type(high) is not int or high < low)):
                raise AssertionError('invalid interval')
            boundaries.add(low)
            if high is not None:
                boundaries.add(high + 1)
        cuts.append(sorted(boundaries))
    atoms = 0
    for point in product(*cuts):
        covering = sum(all(low <= x and (high is None or x <= high)
                           for x, (low, high) in zip(point, box))
                       for box, _, _ in cases)
        if covering != 1:
            raise AssertionError('certificate is not a partition')
        atoms += 1
    summary = Counter()
    clock_excess = None
    for box, kind, depth in cases:
        if depth not in range(7):
            raise AssertionError('invalid depth')
        state = INITIAL
        # Clock minus physical mass 1+a+b+c+d.
        coefficients, constant = [-1] * 4, depth - 1
        for _ in range(depth):
            index, offset = state[0]
            constant += offset
            if index >= 0:
                coefficients[index] += 1
            successors = list(transition(box, state))
            if len(successors) != 1 or successors[0][0] != box:
                raise AssertionError('unresolved branch inside certificate box')
            _, state = successors[0]
        if kind == 'short':
            if depth not in (2, 3, 4, 6) or not all(
                    equal(a, b, box) for a, b in zip(state, INITIAL)):
                raise AssertionError('false return identity')
            for coefficient, (low, high) in zip(coefficients, box):
                if coefficient > 0 and high is None:
                    raise AssertionError('unbounded clock excess')
                constant += coefficient * (high if coefficient > 0 else low)
            if constant > 9:
                raise AssertionError('short return exceeds M+9')
            clock_excess = constant if clock_excess is None else max(clock_excess, constant)
        else:
            tests = dict(conditions(state)).get(kind)
            if tests is None or match(box, tests) != (box, []):
                raise AssertionError('false entrance identity')
            if (kind in ('zero', 'pair') and depth != 0) or depth > 5:
                raise AssertionError('wrong entrance bound')
        summary[f'{kind}:{depth}'] += 1
    return dict(cases=len(cases), coverage_atoms=atoms,
                cases_by_claim=dict(sorted(summary.items())),
                maximum_short_clock_excess=clock_excess)


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))
