"""Polynomial counting and ranking of reflection-fixed Catalan states.

This does not select the canonical cycle or compute a return clock.
Coordinate construction charges literal powers for the supplied phase.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan
from snaperz import sweep


def _word(state):
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integer word required')
    return x


def forest_blocks(state):
    """Unique Catalan blocks separated by record-zero cells; empty allowed."""
    x = _word(state)
    blocks, start, balance = [], 0, 0
    for i, a in enumerate(x):
        balance += a - 1
        if balance == -1:
            blocks.append(x[start:i])
            start, balance = i + 1, 0
    if balance:
        raise ValueError('parked forest required: every suffix mass is at most its width')
    blocks.append(x[start:])
    return tuple(blocks)


def _power(x, exponent, work):
    if len(x) < 2:
        return x
    action = sweep if exponent >= 0 else inverse_sweep
    work['phase_sweeps'] += abs(exponent)
    work['gate_evaluations'] += abs(exponent) * (len(x) - 1)
    for _ in range(abs(exponent)):
        x = action(x)
    return x


def _inject(x, inverse, work):
    work['injection_sweeps'] += 1
    work['gate_evaluations'] += len(x) - 1
    if inverse:
        if not x or x[0] == 0:
            raise ValueError('inverse injection requires a positive head')
        y = inverse_sweep(x)
        return (y[0] - 1,) + y[1:]
    return sweep((x[0] + 1,) + x[1:])


def algebraic_counts(max_width):
    """Counts of Fix(D) and Fix(A^-1 D) in O(n^2) integer operations.

    Uses the proved quartic for U(t), not a fitted recurrence. Return
    arrays indexed by Catalan width, including the empty state.
    """
    if type(max_width) is not int or max_width < 0:
        raise ValueError('nonnegative integer width required')
    limit = (max_width + 1) // 2
    u = [0] * (limit + 1)
    powers = [[0] * (limit + 1) for _ in range(5)]
    e = [1] + [0] * limit
    for k in range(1, limit + 1):
        for degree in range(2, 5):
            other = u if degree == 2 else powers[degree - 1]
            powers[degree][k] = sum(u[j] * other[k - j] for j in range(1, k))
        u[k] = ((k == 1) - 4 * u[k - 1]
                + 5 * powers[2][k] + 8 * powers[2][k - 1]
                - 8 * powers[3][k] - 8 * powers[3][k - 1]
                + 4 * powers[4][k] + 4 * powers[4][k - 1])
        e[k] = 2 * powers[2][k] + 2 * sum(u[j] * e[k - j] for j in range(1, k))
    even_phase, odd_phase = [], []
    for n in range(max_width + 1):
        if n % 2:
            even_phase.append(u[(n + 1) // 2])
            odd_phase.append(u[(n + 1) // 2])
        else:
            even_phase.append(e[n // 2])
            odd_phase.append(e[n // 2] + 2 * u[n // 2])
    return even_phase, odd_phase


def family_algebraic_counts(max_width):
    """All Fix(C_d) counts through width n in O(n^2) integer operations.

    Return arrays for even and odd d. Index zero is set to zero because
    the family domain here starts at positive width.
    """
    f, h = algebraic_counts(max_width)
    v = [[1] + [0] * max_width for _ in range(2)]
    for n in range(1, max_width + 1):
        v[0][n] = sum(f[j] * v[j % 2][n - j - 1] for j in range(n))
        v[1][n] = sum(h[j] * v[(1 + j) % 2][n - j - 1] for j in range(n))
    return [0] + v[0][1:], [0] + v[1][1:]


class ReflectionTable:
    """O(n^3) arithmetic construction of counts and exact ranking data.

    Phase s denotes Fix(A^s D). Base representatives are D and A^-1 D;
    conjugation by A^k changes s by 2k. Counts depend only on s mod 2,
    but coordinate transformations cost literal |k| sweeps.
    """

    def __init__(self, max_width, work=None):
        if type(max_width) is not int or max_width < 0:
            raise ValueError('nonnegative integer width required')
        self.max_width = max_width
        self.work = Counter() if work is None else work
        self.fixed = [[1], [1]]
        self.forests = {(0, 0, 0): 1, (0, 0, 1): 1}
        for n in range(1, max_width + 1):
            d_count = int(n == 1) + sum(
                self.forest_count(n - 2 * a + 1, 2 * a - 3, 1)
                for a in range(2, (n + 1) // 2 + 1))
            h_count = self._build_forest(n - 1, 1, 0)
            self.fixed[0].append(d_count)
            self.fixed[1].append(h_count)
            for s in (0, 1):
                self.forests[n, 0, s] = self.fixed[s][n]
            for zeros in range(1, n + 1):
                for s in (0, 1):
                    self._build_forest(n - zeros, zeros, s)
        self.work['fixed_count_entries'] += 2 * (max_width + 1)

    def _build_forest(self, mass, zeros, phase):
        key = (mass, zeros, phase)
        if key not in self.forests:
            self.forests[key] = sum(
                self.fixed[phase][j] * self.forests[mass - j, zeros - 1, (phase + j) % 2]
                for j in range(mass + 1))
            self.work['forest_convolution_terms'] += mass + 1
            self.work['forest_count_entries'] += 1
        return self.forests[key]

    def count(self, width, phase=0):
        if (type(width) is not int or not 0 <= width <= self.max_width
                or type(phase) is not int):
            raise ValueError('integer phase and width within the constructed table required')
        return self.fixed[phase % 2][width]

    def forest_count(self, mass, zeros, phase=0):
        if (type(mass) is not int or type(zeros) is not int or type(phase) is not int
                or min(mass, zeros) < 0 or mass + zeros > self.max_width):
            raise ValueError('nonnegative forest sizes within the table and integer phase required')
        return self.forests[mass, zeros, phase % 2]

    def family_count(self, width, d):
        if type(width) is not int or not 1 <= width <= self.max_width or type(d) is not int:
            raise ValueError('positive table width and integer family parameter required')
        return sum(self.forest_count(width - a, a - 1, d) for a in range(1, width + 1))

    @staticmethod
    def _check_rank(rank, count):
        if type(rank) is not int or not 0 <= rank < count:
            raise ValueError('rank outside the fixed-point set')

    def unrank(self, width, phase, rank):
        self._check_rank(rank, self.count(width, phase))
        base = phase % 2
        if width == 0:
            return ()
        if base:
            z = self.unrank_forest(width - 1, 1, 0, rank)
            x = (z[0] + 1,) + z[1:]
        elif width == 1:
            x = (1,)
        else:
            for a in range(2, (width + 1) // 2 + 1):
                count = self.forest_count(width - 2 * a + 1, 2 * a - 3, 1)
                self.work['rank_branches'] += 1
                if rank < count:
                    z = self.unrank_forest(width - 2 * a + 1, 2 * a - 3, 1, rank)
                    tail = (0,) + z
                    for _ in range(a - 1):
                        tail = _inject(tail, False, self.work)
                    x = (a,) + tail
                    break
                rank -= count
            else:
                raise AssertionError('counted fixed-point branch missing')
        return _power(x, (phase + base) // 2, self.work)

    def rank(self, state, phase=0):
        x = _word(state)
        n = len(x)
        self.count(n, phase)
        if not n:
            return 0
        catalan(x)
        base = phase % 2
        x = _power(x, -(phase + base) // 2, self.work)
        if base:
            return self.rank_forest((x[0] - 1,) + x[1:], 0)
        if n == 1:
            return 0
        a = x[0]
        if not 2 <= a <= (n + 1) // 2:
            raise ValueError('state is not fixed by the requested reflection')
        tail = x[1:]
        for _ in range(a - 1):
            tail = _inject(tail, True, self.work)
        if tail[0] != 0:
            raise ValueError('fixed-point peeling must reach a zero tail head')
        offset = sum(self.forest_count(n - 2 * b + 1, 2 * b - 3, 1) for b in range(2, a))
        return offset + self.rank_forest(tail[1:], 1)

    def unrank_forest(self, mass, zeros, phase, rank):
        self._check_rank(rank, self.forest_count(mass, zeros, phase))
        pieces = []
        while zeros:
            for j in range(mass + 1):
                suffix_count = self.forest_count(mass - j, zeros - 1, phase + j)
                count = self.count(j, phase) * suffix_count
                self.work['rank_branches'] += 1
                if rank < count:
                    block_rank, rank = divmod(rank, suffix_count)
                    pieces.extend((self.unrank(j, phase, block_rank), (0,)))
                    mass, zeros, phase = mass - j, zeros - 1, phase + j
                    break
                rank -= count
            else:
                raise AssertionError('counted forest branch missing')
        pieces.append(self.unrank(mass, phase, rank))
        return tuple(a for piece in pieces for a in piece)

    def rank_forest(self, state, phase=0):
        blocks = forest_blocks(state)
        mass, zeros = sum(map(len, blocks)), len(blocks) - 1
        self.forest_count(mass, zeros, phase)
        answer = 0
        for block in blocks[:-1]:
            j = len(block)
            for h in range(j):
                answer += self.count(h, phase) * self.forest_count(mass - h, zeros - 1, phase + h)
                self.work['rank_branches'] += 1
            suffix_count = self.forest_count(mass - j, zeros - 1, phase + j)
            answer += self.rank(block, phase) * suffix_count
            mass, zeros, phase = mass - j, zeros - 1, phase + j
        return answer + self.rank(blocks[-1], phase)

    def unrank_family(self, width, d, rank):
        self._check_rank(rank, self.family_count(width, d))
        for a in range(1, width + 1):
            count = self.forest_count(width - a, a - 1, d)
            self.work['rank_branches'] += 1
            if rank < count:
                return (a,) + self.unrank_forest(width - a, a - 1, d, rank)
            rank -= count
        raise AssertionError('counted family branch missing')

    def rank_family(self, state, d):
        x = catalan(state)
        self.family_count(len(x), d)
        offset = sum(self.forest_count(len(x) - a, a - 1, d) for a in range(1, x[0]))
        return offset + self.rank_forest(x[1:], d)

    def unrank_edge(self, width, d, q, rank):
        """Fix(F_(d,q) C_d)=P^d Fix(A^q D); literal powers are charged."""
        self.family_count(width, d)  # Validate positive width and integer d.
        x = self.unrank(width, q, rank)
        return (x[0],) + _power(x[1:], d, self.work)

    def rank_edge(self, state, d, q):
        x = catalan(state)
        self.family_count(len(x), d)
        x = (x[0],) + _power(x[1:], -d, self.work)
        return self.rank(x, q)

    def reversible_cycles(self, width, d, q):
        """Number of F cycles preserved by C_d, not their lengths or clocks."""
        incidences = self.family_count(width, d) + self.count(width, q)
        assert incidences % 2 == 0
        return incidences // 2
