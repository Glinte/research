"""Count and rank reflection-fixed nonnegative words with binary total mass.

The domain is every width-N, mass-M word, not just Catalan states.
F_N(t) counts D-fixed words and H_N(t) counts (A^-1 D)-fixed words.
Their denominators divide (1-t^2)^ceil(N/2).
"""

from collections import Counter
from math import comb

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import injection_power, retiming_word_fast
from snaperz import sweep


def fixed_counts(width, mass, work=None):
    """Return (D-fixed, H-fixed) counts without a width-sized table.

    The positive binomial sums have O(min(width,mass)+1) terms and
    permit either dimension to be supplied as a huge binary integer.
    """
    if type(width) is not int or type(mass) is not int or min(width, mass) < 0:
        raise ValueError('nonnegative integer width and mass required')
    if width == 0:
        return (1, 1) if mass == 0 else (0, 0)
    if mass == 0:
        return 1, 1
    work = Counter() if work is None else work
    k = mass // 2
    if mass % 2:
        total = sum(comb(k, j) * comb(width, 2*j + 1)
                    for j in range(min(k, (width - 1) // 2) + 1))
        work['binomial_terms'] += min(k, (width - 1) // 2) + 1
        return total, total
    f = sum(comb(k, j) * comb(width - 1, 2*j)
            for j in range(min(k, (width - 1) // 2) + 1))
    difference = sum(comb(k - 1, j) * comb(width - 1, 2*j + 1)
                     for j in range(min(k - 1, (width - 2) // 2) + 1))
    work['binomial_terms'] += (min(k, (width - 1) // 2) + 1
                               + min(k - 1, (width - 2) // 2) + 1)
    return f, f + 2*difference


def reversible_cycle_count(width, mass):
    """Exact number of ordinary mass-shell cycles preserved by D."""
    f, h = fixed_counts(width, mass)
    return (f + h) // 2


def mass_shell_parities(width, mass):
    """All-cycle parity and sweep sign in O(log(width+1)+log(mass+1)) bit work."""
    if type(width) is not int or type(mass) is not int or min(width, mass) < 0:
        raise ValueError('nonnegative integer width and mass required')
    if width == 0:
        return dict(all_cycles_mod2=int(mass == 0), permutation_sign=1)
    if mass == 0:
        return dict(all_cycles_mod2=1, permutation_sign=1)
    k = mass // 2
    if width % 2:
        cycles = int(k & (width // 2) == 0)
        odd = False
    elif mass % 2:
        cycles, odd = 0, False
    else:
        mask = width // 2 - 1
        odd = (k - 1) & mask == 0
        cycles = int(k & mask == 0) ^ int(odd)
    return dict(all_cycles_mod2=cycles, permutation_sign=-1 if odd else 1)


def _add(a, b):
    result = [0] * max(len(a), len(b))
    for i, value in enumerate(a):
        result[i] += value
    for i, value in enumerate(b):
        result[i] += value
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return tuple(result)


def _times_q(a):
    return _add(a, (0, 0) + tuple(-v for v in a))


class MassShellReflections:
    def __init__(self, max_width, work=None):
        if type(max_width) is not int or max_width < 0:
            raise ValueError('nonnegative integer maximum width required')
        self.max_width = max_width
        self.work = Counter() if work is None else work
        self.numerators = {'D': [(1,)], 'H': [(1,)]}
        if max_width:
            self.numerators['D'].append((1, 1))
            self.numerators['H'].append((1, 1))
        for n in range(2, max_width + 1):
            f, h = self.numerators['D'], self.numerators['H']
            old_f = _times_q(f[n - 1]) if n % 2 else f[n - 1]
            old_h = _times_q(h[n - 1]) if n % 2 else h[n - 1]
            f.append(_add(old_f, (0,) + h[n - 2]))
            h.append(_add(old_h, (0,) + f[n]))
        self.work['numerator_coefficients'] += sum(len(p) for row in self.numerators.values() for p in row)

    def _check(self, width, mass, kind):
        if (type(width) is not int or not 0 <= width <= self.max_width
                or type(mass) is not int or mass < 0 or kind not in ('D', 'H')):
            raise ValueError('table width, nonnegative integer mass and kind D or H required')

    def _count(self, width, mass, kind):
        self.work['count_queries'] += 1
        if mass < 0:
            return 0
        return fixed_counts(width, mass, self.work)[kind == 'H']

    def coefficient_count(self, width, mass, kind='D'):
        """Independent coefficient extraction from the rational numerator."""
        self._check(width, mass, kind)
        self.work['coefficient_queries'] += 1
        if width == 0:
            return int(mass == 0)
        degree = (width + 1) // 2
        result = 0
        for j, coefficient in enumerate(self.numerators[kind][width]):
            if coefficient and mass >= j and (mass - j) % 2 == 0:
                result += coefficient * comb((mass - j) // 2 + degree - 1, degree - 1)
                self.work['coefficient_binomial_terms'] += 1
        assert result >= 0
        return result

    def count(self, width, mass, kind='D'):
        self._check(width, mass, kind)
        return self._count(width, mass, kind)

    def reversible_cycles(self, width, mass):
        return (self.count(width, mass, 'D') + self.count(width, mass, 'H')) // 2

    def _positive_count(self, width, mass):
        return self._count(width, mass, 'D') - self._count(width - 1, mass, 'D')

    def _power_one(self, x, inverse=False):
        self.work['coordinate_sweeps'] += len(x) > 1
        self.work['coordinate_gates'] += max(0, len(x) - 1)
        return inverse_sweep(x) if inverse else sweep(x)

    def unrank(self, width, mass, rank, kind='D'):
        self._check(width, mass, kind)
        if type(rank) is not int or not 0 <= rank < self._count(width, mass, kind):
            raise ValueError('rank outside the fixed-point set')
        return self._unrank(width, mass, rank, kind)

    def _unrank(self, width, mass, rank, kind):
        if width <= 1:
            return () if width == 0 else (mass,)
        zero_count = self._count(width - 1, mass, kind)
        if rank < zero_count:
            return (0,) + self._unrank(width - 1, mass, rank, kind)
        rank -= zero_count
        if kind == 'H':
            x = self._unrank(width, mass - 1, rank, 'D')
            return (x[0] + 1,) + x[1:]
        positive = self._positive_count(width, mass)
        low, high = 1, (mass + 1) // 2
        while low < high:
            middle = (low + high) // 2
            cumulative = positive - self._positive_count(width, mass - 2 * middle)
            self.work['head_binary_search_steps'] += 1
            if rank < cumulative:
                high = middle
            else:
                low = middle + 1
        head = low
        rank -= positive - self._positive_count(width, mass - 2 * (head - 1))
        w = self._unrank(width - 2, mass - 2 * head + 1, rank, 'H')
        z = self._power_one(w)
        bounded = min(head, width - 1)
        tail = injection_power((0,) + z, bounded - 1, self.work)
        x = (bounded,) + tail
        extra = head - bounded
        if extra:
            x = (x[0] + extra,) + x[1:-1] + (x[-1] + extra,)
            self.work['paired_end_additions'] += 1
        return x

    def rank(self, state, kind='D'):
        x = tuple(state)
        if any(type(a) is not int or a < 0 for a in x):
            raise ValueError('nonnegative integer word required')
        self._check(len(x), sum(x), kind)
        image = retiming_word_fast(x, self.work)
        if kind == 'H':
            image = self._power_one(image, True)
        if image != x:
            raise ValueError('state is not fixed by the requested reflection')
        return self._rank(x, kind)

    def _rank(self, x, kind):
        width, mass = len(x), sum(x)
        if width <= 1:
            return 0
        if x[0] == 0:
            return self._rank(x[1:], kind)
        offset = self._count(width - 1, mass, kind)
        if kind == 'H':
            return offset + self._rank((x[0] - 1,) + x[1:], 'D')
        head = x[0]
        offset += self._positive_count(width, mass) - self._positive_count(width, mass - 2 * (head - 1))
        bounded = min(head, width - 1)
        extra = head - bounded
        base = (bounded,) + x[1:-1] + (x[-1] - extra,)
        assert min(base) >= 0
        tail = base[1:]
        for _ in range(bounded - 1):
            tail = self._power_one(tail, True)
            tail = (tail[0] - 1,) + tail[1:]
            assert min(tail) >= 0
        assert tail[0] == 0
        w = self._power_one(tail[1:], True)
        return offset + self._rank(w, 'H')
