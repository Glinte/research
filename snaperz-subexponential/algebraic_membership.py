"""Exact moment and polynomial compilers for weighted canonical predicates.

This implements aggregation, not a general existential-real solver. Budget
exceptions are inconclusive. No orbit is used by the compiler.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from binary_sweep_transducer import TRANSITIONS, FINAL


class SynthesisLimit(Exception):
    pass


class Poly:
    """Small exact expanded polynomials, with explicit audit safety caps."""
    max_terms = 100000
    max_pair_products = 2000000

    def __init__(self, variables, terms):
        if type(variables) is not int or variables < 1:
            raise ValueError('positive variable count required')
        self.variables = variables
        self.terms = {}
        for powers, value in terms.items():
            if len(powers) != variables or any(type(e) is not int or e < 0 for e in powers):
                raise ValueError('invalid monomial')
            if type(value) not in (int, Fraction):
                raise ValueError('exact rational coefficient required')
            if value:
                self.terms[tuple(powers)] = Fraction(value)
        if len(self.terms) > self.max_terms:
            raise SynthesisLimit('expanded-polynomial term cap; no feasibility conclusion')

    @classmethod
    def variable(cls, variables, index):
        if type(index) is not int or not 0 <= index < variables:
            raise ValueError('invalid variable index')
        powers = [0]*variables
        powers[index] = 1
        return cls(variables, {tuple(powers): 1})

    def coerce(self, other):
        if isinstance(other, Poly):
            if self.variables != other.variables:
                raise ValueError('different parameter rings')
            return other
        if type(other) not in (int, Fraction):
            raise ValueError('exact rational scalar required')
        return Poly(self.variables, {(0,)*self.variables: other})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        other = self.coerce(other)
        return self.terms == other.terms

    def __add__(self, other):
        other = self.coerce(other)
        result = dict(self.terms)
        for powers, value in other.terms.items():
            result[powers] = result.get(powers, 0)+value
        return Poly(self.variables, result)

    __radd__ = __add__

    def __neg__(self):
        return Poly(self.variables, {powers: -value for powers, value in self.terms.items()})

    def __sub__(self, other):
        return self+-self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other)+-self

    def __mul__(self, other):
        other = self.coerce(other)
        if len(self.terms)*len(other.terms) > self.max_pair_products:
            raise SynthesisLimit('polynomial product cap; no feasibility conclusion')
        result = {}
        for a, av in self.terms.items():
            for b, bv in other.terms.items():
                powers = tuple(x+y for x, y in zip(a, b))
                result[powers] = result.get(powers, 0)+av*bv
        return Poly(self.variables, result)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if type(exponent) is not int or exponent < 0:
            raise ValueError('nonnegative integer power required')
        result, base = self.coerce(1), self
        while exponent:
            if exponent & 1:
                result *= base
            exponent >>= 1
            if exponent:
                base *= base
        return result

    def evaluate(self, values):
        if len(values) != self.variables or any(type(v) not in (int, Fraction) for v in values):
            raise ValueError('one exact rational value per parameter required')
        total = 0
        for powers, coefficient in self.terms.items():
            term = coefficient
            for value, exponent in zip(values, powers):
                term *= value**exponent
            total += term
        return total

    def record(self):
        return {'variables': self.variables,
                'terms': [{'powers': list(p), 'numerator': v.numerator, 'denominator': v.denominator}
                          for p, v in sorted(self.terms.items())]}


def _multiply(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


@dataclass
class Automaton:
    matrices: tuple  # Two lists of sparse rows {column: exact weight}.
    alpha: dict
    beta: dict

    def __post_init__(self):
        if len(self.matrices) != 2:
            raise ValueError('two matrices required')
        self.dimension = len(self.matrices[0])
        if self.dimension < 1 or len(self.matrices[1]) != self.dimension:
            raise ValueError('two equally sized nonempty square matrices required')
        for row in list(self.matrices[0])+list(self.matrices[1])+[self.alpha, self.beta]:
            for index, value in row.items():
                if type(index) is not int or not 0 <= index < self.dimension:
                    raise ValueError('automaton state outside dimension')
                if type(value) not in (int, Fraction, Poly):
                    raise ValueError('exact rational or polynomial weight required')


class Work:
    def __init__(self, limit):
        self.limit = limit
        self.updates = self.layers = self.peak_states = 0

    def charge(self):
        self.updates += 1
        if self.updates > self.limit:
            raise SynthesisLimit('aggregation update cap; no certificate produced')

    def layer(self, current):
        self.layers += 1
        self.peak_states = max(self.peak_states, len(current))

    def record(self):
        return {'weighted_path_updates': self.updates, 'dp_layers': self.layers,
                'peak_dp_entries': self.peak_states, 'update_limit': self.limit}


def _advance(vector, matrix, work):
    following = {}
    for state, weight in vector.items():
        for target, coefficient in matrix[state].items():
            work.charge()
            value = weight*coefficient
            if value:
                following[target] = following.get(target, 0)+value
    return {key: value for key, value in following.items() if value}


def evaluate_word(model, word, work=None):
    work = Work(2000000) if work is None else work
    current = model.alpha
    for bit in word:
        if bit not in '01':
            raise ValueError('binary word required')
        current = _advance(current, model.matrices[int(bit)], work)
    return sum(weight*model.beta.get(state, 0) for state, weight in current.items())


def _allowed_bits(position, height, length, terminal):
    for bit, increment in ((0, -1), (1, 1)):
        if terminal and position >= length-2 and bit != int(position == length-2):
            continue
        after = height+increment
        if 0 <= after <= length-position-1:
            yield bit, after


def moment(width, model, order, work, terminal=False):
    current = {}
    for choices in product(model.alpha.items(), repeat=order):
        weight = _multiply(value for _, value in choices)
        if weight:
            current[(0, tuple(state for state, _ in choices))] = weight
    for position in range(2*width):
        work.layer(current)
        following = {}
        for (height, states), weight in current.items():
            for bit, after in _allowed_bits(position, height, 2*width, terminal):
                for choices in product(*(model.matrices[bit][state].items() for state in states)):
                    work.charge()
                    value = weight*_multiply(c for _, c in choices)
                    key = (after, tuple(state for state, _ in choices))
                    if value:
                        following[key] = following.get(key, 0)+value
        current = {key: value for key, value in following.items() if value}
    return sum(weight*_multiply(model.beta.get(state, 0) for state in states)
               for (height, states), weight in current.items() if height == 0)


def correlation(width, model, work, output_model=None):
    output_model = model if output_model is None else output_model
    # Cache only one-copy short output-word rows, never a trajectory table.
    output_rows = {}
    for word in ('', '0', '1', '00'):
        rows = []
        for start in range(output_model.dimension):
            row = {start: 1}
            for bit in word:
                row = _advance(row, output_model.matrices[int(bit)], work)
            rows.append(row)
        output_rows[word] = rows
    current = {(0, 'N', i, j): a*b for i, a in model.alpha.items()
               for j, b in output_model.alpha.items() if a and b}
    for position in range(2*width):
        work.layer(current)
        following = {}
        for (height, control, i, j), weight in current.items():
            for bit, after in _allowed_bits(position, height, 2*width, False):
                emitted, next_control = TRANSITIONS[control][str(bit)]
                for ni, a in model.matrices[bit][i].items():
                    for nj, b in output_rows[emitted][j].items():
                        work.charge()
                        key = (after, next_control, ni, nj)
                        value = weight*a*b
                        if value:
                            following[key] = following.get(key, 0)+value
        current = {key: value for key, value in following.items() if value}
    answer = 0
    for (height, control, i, j), weight in current.items():
        assert height == 0
        terminal = sum(value*output_model.beta.get(target, 0)
                       for target, value in output_rows[FINAL[control]][j].items())
        answer += weight*model.beta.get(i, 0)*terminal
    return answer


def _compile(width, model, work):
    moments = [moment(width, model, j, work) for j in range(1, 5)]
    mixed = correlation(width, model, work)
    return {'cardinality': moments[0],
            'terminal_one_count': moment(width, model, 1, work, terminal=True),
            'booleanity': moments[3]-2*moments[2]+moments[1],
            'invariance': 2*(moments[1]-mixed),
            'root_equation': evaluate_word(model, '1'*width+'0'*width, work)-1,
            'moments': moments, 'sweep_correlation': mixed, 'work': work.record()}


def compile_certificate(width, model, max_updates=2000000):
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive integer width and update limit required')
    return _compile(width, model, Work(max_updates))


def sum_model(first, second):
    offset = first.dimension
    matrices = tuple(list(first.matrices[bit])+
                     [{offset+j: value for j, value in row.items()} for row in second.matrices[bit]]
                     for bit in (0, 1))
    return Automaton(matrices,
                     {**first.alpha, **{offset+j: value for j, value in second.alpha.items()}},
                     {**first.beta, **{offset+j: value for j, value in second.beta.items()}})


def compile_root_isolation(width, indicator, potential, max_updates=2000000):
    """Zero errors certify the canonical counts, without a model-size promise."""
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive integer width and update limit required')
    work = Work(max_updates)
    result = _compile(width, indicator, work)
    h2 = moment(width, potential, 2, work)
    hh = correlation(width, potential, work)
    fh_prime = correlation(width, indicator, work, output_model=potential)
    mixed_sum = moment(width, sum_model(indicator, potential), 2, work)
    twice_fh = mixed_sum-result['moments'][1]-h2
    root_word = '1'*width+'0'*width
    image_word = root_word if width == 1 else '1'*(width-1)+'01'+'0'*(width-1)
    boundary = (evaluate_word(potential, image_word, work)
                -evaluate_word(potential, root_word, work)-result['root_equation']-1)
    size = result['cardinality']
    result['root_isolation'] = (2*(h2-hh)+result['moments'][1]-2*fh_prime+twice_fh
                                +2*size*boundary+size*size)
    result['work'] = work.record()
    # A polynomial constraint must be solved, not treated as a sampled or
    # numerical certificate. The numeric branch accepts exact rationals only.
    errors = [result[key] for key in ('booleanity', 'invariance', 'root_equation', 'root_isolation')]
    result['canonical_certified'] = None if any(isinstance(value, Poly) for value in errors) else all(value == 0 for value in errors)
    if result['canonical_certified']:
        period, visits = Fraction(size), Fraction(result['terminal_one_count'])
        assert period.denominator == visits.denominator == 1
        period, visits = int(period), int(visits)
        epsilon = visits % 2 if width >= 2 else 0
        result['canonical_counts'] = {'period': period, 'terminal_one_visits': visits,
                                      'epsilon': epsilon, 'pulses': (1+epsilon)*period-width+1}
    return result


def generic_automaton(dimension, variables=None, offset=0):
    if type(dimension) is not int or dimension < 1:
        raise ValueError('positive integer dimension required')
    required = 2*dimension**2+2*dimension
    variables = required if variables is None else variables
    if type(offset) is not int or offset < 0 or type(variables) is not int or variables < offset+required:
        raise ValueError('parameter ring too small for this automaton')
    index = offset

    def fresh():
        nonlocal index
        value = Poly.variable(variables, index)
        index += 1
        return value

    matrices = tuple([{j: fresh() for j in range(dimension)} for _ in range(dimension)]
                     for _ in range(2))
    alpha = {i: fresh() for i in range(dimension)}
    beta = {i: fresh() for i in range(dimension)}
    assert index == offset+required
    return Automaton(matrices, alpha, beta)


def generic_pair(indicator_dimension, potential_dimension):
    first = 2*indicator_dimension**2+2*indicator_dimension
    second = 2*potential_dimension**2+2*potential_dimension
    return (generic_automaton(indicator_dimension, variables=first+second),
            generic_automaton(potential_dimension, variables=first+second, offset=first))


def root_only_model():
    return Automaton(([{1: 1}, {1: 1}], [{0: 1}, {}]), {0: 1}, {0: 1, 1: 1})


def color_family(parameter):
    """Uniform DFA with output 1-parameter*chi, valid at widths >=3."""
    from template_synthesis import prefix_color
    caps = (3, 2, 1)
    initial = ((), 0)
    labels, indices = [initial], {initial: 0}
    matrices = ([], [])
    for state in labels:
        for bit in (0, 1):
            if state[0] == 'done':
                after = state
            else:
                prefix, count = state
                if bit:
                    after = (prefix, min(caps[len(prefix)], count+1))
                elif len(prefix) == 2:
                    after = ('done', prefix_color(prefix+(count,)))
                else:
                    after = (prefix+(count,), 0)
            if after not in indices:
                indices[after] = len(labels)
                labels.append(after)
            matrices[bit].append({indices[after]: 1})
    beta = {i: 1-parameter*state[1] for i, state in enumerate(labels) if state[0] == 'done'}
    return Automaton(matrices, {0: 1}, beta)


def trie_model(words):
    """Paid finite-language control, not a canonical-language constructor."""
    rows = ([{}], [{}])
    beta = {}
    for word in words:
        state = 0
        for char in word:
            if char not in '01':
                raise ValueError('binary words required')
            bit = int(char)
            if not rows[bit][state]:
                target = len(rows[0])
                rows[bit][state][target] = 1
                rows[0].append({})
                rows[1].append({})
            state = next(iter(rows[bit][state]))
        beta[state] = 1
    return Automaton(rows, {0: 1}, beta)


def weighted_trie(values):
    model = trie_model(values)
    model.beta = {}
    for word, value in values.items():
        if type(value) not in (int, Fraction, Poly):
            raise ValueError('exact rational or polynomial output required')
        state = 0
        for bit in word:
            state = next(iter(model.matrices[int(bit)][state]))
        model.beta[state] = value
    return model
