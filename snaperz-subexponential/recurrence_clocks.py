"""All permanent-step clocks compatible with a supplied polynomial recurrence.

This is an exact certificate readout, not a Snaperz recurrence constructor.
Polynomials have dense integer coefficients in increasing degree order.
Root isolation uses rational Sturm arithmetic, never a horizon-length scan.
"""

from fractions import Fraction
from math import gcd, lcm


class AuditLimit(Exception):
    pass


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def add(p, q):
    return trim((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                for i in range(max(len(p), len(q))))


def multiply(p, q):
    if not p or not q:
        return ()
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return trim(out)


def evaluate(p, t):
    value = 0
    for a in reversed(p):
        value = value * t + a
    return value


def _primitive(p):
    p = trim(p)
    if not p:
        return ()
    denominator = lcm(*(Fraction(a).denominator for a in p))
    integers = [int(a * denominator) for a in p]
    content = gcd(*integers)
    # Only positive rescaling: the Sturm remainder signs must be retained.
    return tuple(a // content for a in integers)


def _divide(p, q, work):
    if not q:
        raise ZeroDivisionError('zero polynomial divisor')
    work['polynomial_divisions'] += 1
    remainder = list(map(Fraction, p))
    quotient = [Fraction(0)] * max(0, len(p) - len(q) + 1)
    while remainder and len(remainder) >= len(q):
        shift = len(remainder) - len(q)
        coefficient = remainder[-1] / q[-1]
        quotient[shift] = coefficient
        for i, value in enumerate(q):
            remainder[i + shift] -= coefficient * value
        while remainder and remainder[-1] == 0:
            remainder.pop()
    return trim(quotient), trim(remainder)


def _gcd(p, q, work):
    while q:
        _, remainder = _divide(p, q, work)
        p, q = q, _primitive(remainder)
    return _primitive(p)


def _sturm(p, work):
    derivative = tuple(i * p[i] for i in range(1, len(p)))
    common = _gcd(p, derivative, work)
    squarefree, remainder = _divide(p, common, work)
    assert not remainder
    squarefree = _primitive(squarefree)
    derivative = tuple(i * squarefree[i] for i in range(1, len(squarefree)))
    chain = [squarefree]
    if derivative:
        chain.append(_primitive(derivative))
    while len(chain[-1]) > 1:
        _, remainder = _divide(chain[-2], chain[-1], work)
        assert remainder
        chain.append(_primitive(tuple(-a for a in remainder)))
    return chain


def _checked_polynomial(p):
    p = tuple(p)
    if any(type(a) is not int for a in p):
        raise ValueError('integer polynomial coefficients required')
    p = trim(p)
    if len(p) > 65 or any(abs(a).bit_length() > 4096 for a in p):
        raise AuditLimit('dense polynomial degree/bit cap exceeded')
    return p


def integer_roots(p, lower, upper):
    """Distinct integer roots in [lower,upper], with explicit audit caps.

    Each integer bin (k-1,k] may contain noninteger roots; a leaf is
    accepted only after exact evaluation at k. Roots at the left endpoint
    are excluded by the right-limit Sturm variation convention.
    """
    p = _checked_polynomial(p)
    if not p:
        raise ValueError('a nonzero polynomial is required')
    if any(type(v) is not int for v in (lower, upper)):
        raise ValueError('integer root-search endpoints required')
    if max(abs(lower).bit_length(), abs(upper).bit_length()) > 4096:
        raise AuditLimit('root-search endpoint bit cap exceeded')
    work = dict(polynomial_divisions=0, sturm_evaluations=0,
                visited_intervals=0, integer_leaf_checks=0)
    if lower > upper or len(p) == 1:
        return dict(roots=[], work=work)
    chain = _sturm(p, work)
    variations = {}

    def variation(t):
        if t not in variations:
            work['sturm_evaluations'] += 1
            signs = [value > 0 for poly in chain if (value := evaluate(poly, t)) != 0]
            variations[t] = sum(a != b for a, b in zip(signs, signs[1:]))
        return variations[t]

    roots, stack = [], [(lower, upper)]
    while stack:
        left, right = stack.pop()
        work['visited_intervals'] += 1
        if work['visited_intervals'] > 600000:
            raise AuditLimit('Sturm interval cap exceeded; no complete root list')
        count = variation(left - 1) - variation(right)
        assert count >= 0
        if not count:
            continue
        if left == right:
            work['integer_leaf_checks'] += 1
            if evaluate(p, left) == 0:
                roots.append(left)
            continue
        middle = (left + right) // 2
        stack.append((middle + 1, right))
        stack.append((left, middle))
    return dict(roots=sorted(roots), work=work)


def _step_satisfies(coefficients, delay, total, work):
    order = len(coefficients) - 1
    all_one_length = max(0, delay - order)
    if total:
        if all_one_length >= len(total):
            return False  # Too many distinct roots for this nonzero sum.
        for t in range(all_one_length):
            work['all_one_polynomial_checks'] += 1
            if evaluate(total, t):
                return False
    for t in range(max(0, delay - order), delay):
        work['transition_equation_checks'] += 1
        if sum(evaluate(p, t) for p in coefficients[:delay - t]):
            return False
    return True


def step_clock_candidates(coefficients, maximum_delay):
    """Exactly classify 1[t<tau] solutions with 1<=tau<=maximum_delay.

    The recurrence is sum_j a_j(t)*b_(t+j)=0 for every t>=0.
    Its validity for a physical trajectory is an external proof obligation.
    A unique candidate is deliberately not labelled a verified Snaperz clock.
    """
    if type(maximum_delay) is not int or maximum_delay < 1:
        raise ValueError('positive integer maximum delay required')
    if maximum_delay.bit_length() > 4096:
        raise AuditLimit('maximum-delay bit cap exceeded')
    coefficients = tuple(_checked_polynomial(p) for p in coefficients)
    if not coefficients or len(coefficients) > 65:
        raise AuditLimit('one to 65 explicit recurrence coefficients required')
    nonzero = [i for i, p in enumerate(coefficients) if p]
    if not nonzero:
        raise ValueError('a nonzero recurrence is required')
    first, last = nonzero[0], nonzero[-1]
    coefficients = coefficients[first:last + 1]
    total = ()
    for p in coefficients:
        total = add(total, p)
    root_result = integer_roots(coefficients[0], 0, maximum_delay - first - 1)
    work = dict(root_result['work'], all_one_polynomial_checks=0, transition_equation_checks=0)
    candidates = list(range(1, min(first, maximum_delay) + 1))
    for root in root_result['roots']:
        delay = root + 1
        if _step_satisfies(coefficients, delay, total, work):
            candidates.append(first + delay)
    candidates.sort()
    status = 'unique_candidate' if len(candidates) == 1 else ('ambiguous' if candidates else 'inconsistent')
    return dict(status=status, candidate_clocks=candidates, first_nonzero_shift=first,
                last_nonzero_shift=last, leading_polynomial_integer_roots=root_result['roots'],
                leading_polynomial_degree=len(coefficients[0]) - 1,
                all_one_sum_is_identically_zero=not total,
                maximum_delay_bits=maximum_delay.bit_length(), work=work,
                scope='complete conditional clock set; recurrence validity for Snaperz is not checked')


def supplied_clock_recurrence(delay):
    """Order-one identity for an already supplied delay: no clock discovery."""
    if type(delay) is not int or delay < 1:
        raise ValueError('positive integer supplied delay required')
    return ((1 - delay, 1), (delay - 1, -1))
