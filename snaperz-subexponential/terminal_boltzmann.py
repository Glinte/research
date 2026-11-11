"""Terminal-window polynomials and their Catalan Boltzmann interpretation.

The frontier compiler extends each inverse cone once, and can prune a
specified terminal word. It still has an exponential worst-case tree.
All probabilities concern the full Catalan ensemble, not canonical phases.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from math import comb

from snaperz import catalan_number


class PolynomialLimit(Exception):
    def __init__(self, reason, work):
        super().__init__(reason)
        self.work = dict(work)


def natural(value, name):
    if type(value) is not int or value < 0:
        raise ValueError(f'{name} must be a nonnegative integer')


def parameter(z):
    if type(z) not in (int, Fraction) or not 0 <= z <= Fraction(1, 4):
        raise ValueError('exact rational parameter in [0,1/4] required')
    return Fraction(z)


def path_polynomial(height):
    """D_h(z): signed matching polynomial of a path with h+1 vertices."""
    natural(height, 'height')
    return tuple((-1) ** j * comb(height + 1 - j, j)
                 for j in range((height + 1) // 2 + 1))


def evaluate(coefficients, z):
    result = Fraction()
    for coefficient in reversed(coefficients):
        result = result * z + coefficient
    return result


def boltzmann_transition(height, occupancy, z):
    natural(height, 'height')
    natural(occupancy, 'occupancy')
    z = parameter(z)
    if occupancy > height + 1:
        return Fraction()
    return (z ** occupancy * evaluate(path_polynomial(height + 1 - occupancy), z)
            / evaluate(path_polynomial(height), z))


def critical_tail(cutoff):
    """Probability that critical Boltzmann width exceeds cutoff."""
    natural(cutoff, 'cutoff')
    return Fraction(comb(2 * cutoff + 2, cutoff + 1), 4 ** (cutoff + 1))


def extend_frontier(frontier, incoming):
    """One new input cell through the right-to-left inverse-sweep cascade.

    Return the updated temporal frontier and its newly exposed terminal
    bit. On ballot suffixes that bit is zero or one. Total mass is kept.
    """
    result = []
    for right in frontier:
        if incoming == 0:
            carry, incoming = 0, right
        elif right == 0:
            carry, incoming = 1, incoming - 1
        else:
            carry, incoming = incoming + 1, right - 1
        result.append(carry)
    result.append(incoming)
    return tuple(result), incoming


@dataclass(frozen=True)
class TerminalPolynomials:
    horizon: int
    target: str | None
    coefficients: dict
    polynomials: dict
    work: dict

    def _word(self, word):
        if (not isinstance(word, str) or len(word) != self.horizon
                or set(word) - {'0', '1'} or self.target is not None and word != self.target):
            raise ValueError('a compiled binary word is required')

    def polynomial(self, word):
        self._word(word)
        return self.polynomials.get(word, ())

    def probability(self, word, z=Fraction(1, 4)):
        return evaluate(self.polynomial(word), parameter(z))

    def count(self, word, width):
        """Exact all-state count; includes the silent empty state at width 0."""
        natural(width, 'width')
        return sum(c * catalan_number(width - j)
                   for j, c in enumerate(self.polynomial(word)) if j <= width)


def compile_polynomials(horizon, *, target=None, max_frontiers=200000, max_gates=2000000):
    natural(horizon, 'horizon')
    if horizon == 0:
        raise ValueError('positive observation horizon required')
    if target is not None and (not isinstance(target, str) or len(target) != horizon
                               or set(target) - {'0', '1'}):
        raise ValueError('target must be a binary word of the supplied horizon')
    for cap in (max_frontiers, max_gates):
        if type(cap) is not int or cap < 1:
            raise ValueError('positive integer construction caps required')
    work, coefficients = Counter(), defaultdict(Counter)
    # Keep one next-child iterator at each depth, not all child frontiers.
    stack, live_cells = [[(), 0, 0, 0]], 0
    while stack:
        frontier, height, code, next_input = stack[-1]
        depth = len(frontier)
        if depth == horizon:
            coefficients[format(code, f'0{horizon}b')][height] += 1
            work['complete_suffixes'] += 1
            stack.pop()
            live_cells -= depth
            continue
        if next_input > height + 1:
            stack.pop()
            live_cells -= depth
            continue
        if work['frontier_attempts'] >= max_frontiers:
            raise PolynomialLimit('frontier cap exhausted', work)
        if work['frontier_gates'] + depth > max_gates:
            raise PolynomialLimit('inverse gate cap exhausted', work)
        stack[-1][3] += 1
        work['frontier_attempts'] += 1
        work['frontier_gates'] += depth
        work['frontier_cells'] += depth + 1
        child, bit = extend_frontier(frontier, next_input)
        assert bit in (0, 1)
        if target is not None and bit != int(target[horizon - 1 - depth]):
            work['pruned_frontiers'] += 1
            continue
        stack.append([child, height + 1 - next_input, code | bit << depth, 0])
        live_cells += depth + 1
        work['peak_live_frontier_cells'] = max(work['peak_live_frontier_cells'], live_cells)
    needed = {h for deficits in coefficients.values() for h in deficits}
    basis = {h: path_polynomial(h) for h in needed}
    work['path_polynomial_terms'] = sum(map(len, basis.values()))
    polynomials = {}
    for word, deficits in coefficients.items():
        polynomial = [0] * (horizon + 1)
        for h, count in deficits.items():
            for j, coefficient in enumerate(basis[h]):
                polynomial[horizon - h + j] += count * coefficient
                work['coefficient_updates'] += 1
        while polynomial and polynomial[-1] == 0:
            polynomial.pop()
        polynomials[word] = tuple(polynomial)
    return TerminalPolynomials(horizon, target,
                               {w: dict(c) for w, c in sorted(coefficients.items())},
                               dict(sorted(polynomials.items())), dict(work))
