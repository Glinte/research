"""Polynomial Catalan ranking that linearizes one retiming reflection.

Fixed states come first; the remaining two-cycles are paired across one
reflected interval. No orbit longer than an involution pair is discovered.
The other reflection need not have a small interval representation.
"""

from collections import Counter
from functools import cache
from math import comb

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan, retiming_word
from interval_order import rank as lex_rank, unrank as lex_unrank
from reflection_fixed_points import ReflectionTable, forest_blocks
from snaperz import catalan_number, sweep


@cache
def forest_size(mass, zeros):
    if min(mass, zeros) < 0:
        return 0
    return (zeros + 1) * comb(2 * mass + zeros + 1, mass) // (2 * mass + zeros + 1)


class ReflectionOrder:
    def __init__(self, max_width, work=None, *, recursive_fallback=False):
        if type(recursive_fallback) is not bool:
            raise ValueError('boolean fallback choice required')
        self.work = Counter() if work is None else work
        self.fixed = ReflectionTable(max_width, self.work)
        self.max_width = max_width
        self.recursive_fallback = recursive_fallback
        self._branches = {}

    def ordinary_rank(self, x):
        if not x:
            return 0
        return self.rank(x) if self.recursive_fallback else lex_rank(x)

    def ordinary_unrank(self, n, index):
        if not n:
            return ()
        return self.unrank(n, index) if self.recursive_fallback else lex_unrank(n, index)

    def power(self, x, exponent):
        if len(x) < 2:
            return x
        self.work['ordinary_sweeps'] += abs(exponent)
        self.work['gate_evaluations'] += abs(exponent) * (len(x) - 1)
        action = sweep if exponent >= 0 else inverse_sweep
        for _ in range(abs(exponent)):
            x = action(x)
        return x

    def reflect(self, x, phase):
        return self.power(retiming_word(x, self.work), phase)

    def inject(self, x, inverse=False):
        self.work['injection_sweeps'] += 1
        self.work['gate_evaluations'] += len(x) - 1
        if inverse:
            if not x or x[0] == 0:
                raise ValueError('inverse injection needs positive head')
            y = inverse_sweep(x)
            return (y[0] - 1,) + y[1:]
        return sweep((x[0] + 1,) + x[1:])

    def encode_head_run(self, a, b, z):
        tail = (0,) + tuple(z)
        for _ in range(b - 1):
            tail = self.inject(tail)
        return (a,) + tail

    def decode_head_run(self, x):
        if len(x) < 2:
            raise ValueError('head/run decomposition requires width at least two')
        a = x[0]
        b = next((i for i, value in enumerate(x) if value == 0), len(x))
        tail = x[1:]
        for _ in range(b - 1):
            tail = self.inject(tail, True)
        assert tail[0] == 0
        z = tail[1:]
        assert sum(z) == len(x) - a - b + 1
        forest_blocks(z)
        return a, b, z

    def forest_pairs(self, mass, zeros, phase):
        return (forest_size(mass, zeros) - self.fixed.forest_count(mass, zeros, phase)) // 2

    def cat_pairs(self, n, phase):
        return (catalan_number(n) - self.fixed.count(n, phase)) // 2

    def branches(self, n):
        """Canonical D-pair branches, in increasing (a,b), a<=b."""
        if n not in self._branches:
            result, offset = [], 0
            for a in range(1, n + 1):
                for b in range(max(a, 3 - a), n + 2 - a):
                    mass, zeros = n - a - b + 1, a + b - 3
                    count = (forest_size(mass, zeros) if a < b else
                             self.forest_pairs(mass, zeros, 1))
                    if count:
                        result.append((a, b, offset, count))
                    offset += count
                    self.work['pair_branch_count_terms'] += 1
            assert offset == self.cat_pairs(n, 0)
            self._branches[n] = result
        return self._branches[n]

    def all_forest_rank(self, z):
        blocks = forest_blocks(z)
        mass, zeros, answer = sum(map(len, blocks)), len(blocks) - 1, 0
        for block in blocks[:-1]:
            j = len(block)
            answer += sum(catalan_number(h) * forest_size(mass - h, zeros - 1) for h in range(j))
            answer += self.ordinary_rank(block) * forest_size(mass - j, zeros - 1)
            mass, zeros = mass - j, zeros - 1
            self.work['ordinary_forest_rank_terms'] += j + 1
        return answer + self.ordinary_rank(blocks[-1])

    def all_forest_unrank(self, mass, zeros, index):
        ReflectionTable._check_rank(index, forest_size(mass, zeros))
        parts = []
        while zeros:
            for j in range(mass + 1):
                suffix = forest_size(mass - j, zeros - 1)
                count = catalan_number(j) * suffix
                self.work['ordinary_forest_rank_terms'] += 1
                if index < count:
                    block, index = divmod(index, suffix)
                    parts.extend((self.ordinary_unrank(j, block), (0,)))
                    mass, zeros = mass - j, zeros - 1
                    break
                index -= count
            else:
                raise AssertionError('forest partition failed')
        parts.append(self.ordinary_unrank(mass, index))
        return tuple(a for part in parts for a in part)

    def label(self, state, phase=0):
        """Return ('fixed'/'left'/'right', rank within that category)."""
        x = tuple(state)
        n = len(x)
        self.fixed.count(n, phase)
        if not n:
            return 'fixed', 0
        catalan(x)
        base = phase % 2
        x = self.power(x, -(phase + base) // 2)
        if base:
            return self.forest_label((x[0] - 1,) + x[1:], 0)
        if n == 1:
            return 'fixed', 0
        a, b, z = self.decode_head_run(x)
        if a == b:
            kind, index = self.forest_label(z, 1)
            if kind == 'fixed':
                offset = sum(self.fixed.forest_count(n - 2 * h + 1, 2 * h - 3, 1)
                             for h in range(2, a))
                return kind, offset + index
        else:
            kind = 'left' if a < b else 'right'
            if a > b:
                a, b, z = b, a, self.reflect(z, 1)
            index = self.all_forest_rank(z)
        offset = next(offset for aa, bb, offset, _ in self.branches(n) if (aa, bb) == (a, b))
        return kind, offset + index

    def forest_label(self, state, phase):
        z = tuple(state)
        blocks = forest_blocks(z)
        mass, zeros = sum(map(len, blocks)), len(blocks) - 1
        self.fixed.forest_count(mass, zeros, phase)
        if not zeros:
            return self.label(z, phase)
        first, j = blocks[0], len(blocks[0])
        rest = z[j + 1:]
        offset = sum((catalan_number(h) * forest_size(mass - h, zeros - 1)
                      - self.fixed.count(h, phase) * self.fixed.forest_count(mass - h, zeros - 1, phase + h)) // 2
                     for h in range(j))
        first_kind, first_rank = self.label(first, phase)
        rest_size = forest_size(mass - j, zeros - 1)
        if first_kind != 'fixed':
            if first_kind == 'right':
                rest = self.reflect(rest, phase + j)
            return first_kind, offset + first_rank * rest_size + self.all_forest_rank(rest)
        rest_kind, rest_rank = self.forest_label(rest, phase + j)
        if rest_kind == 'fixed':
            fixed_offset = sum(self.fixed.count(h, phase)
                               * self.fixed.forest_count(mass - h, zeros - 1, phase + h) for h in range(j))
            return 'fixed', fixed_offset + first_rank * self.fixed.forest_count(mass - j, zeros - 1, phase + j) + rest_rank
        return (rest_kind, offset + self.cat_pairs(j, phase) * rest_size
                + first_rank * self.forest_pairs(mass - j, zeros - 1, phase + j) + rest_rank)

    def unrank_pair(self, n, phase, index):
        """Construct the chosen left representative of an involution pair."""
        ReflectionTable._check_rank(index, self.cat_pairs(n, phase))
        base = phase % 2
        if base:
            z = self.unrank_forest_pair(n - 1, 1, 0, index)
            x = (z[0] + 1,) + z[1:]
        else:
            for a, b, offset, count in self.branches(n):
                if offset <= index < offset + count:
                    mass, zeros = n - a - b + 1, a + b - 3
                    z = (self.all_forest_unrank(mass, zeros, index - offset) if a < b else
                         self.unrank_forest_pair(mass, zeros, 1, index - offset))
                    x = self.encode_head_run(a, b, z)
                    break
            else:
                raise AssertionError('D-pair partition failed')
        return self.power(x, (phase + base) // 2)

    def unrank_forest_pair(self, mass, zeros, phase, index):
        ReflectionTable._check_rank(index, self.forest_pairs(mass, zeros, phase))
        if not zeros:
            return self.unrank_pair(mass, phase, index)
        for j in range(mass + 1):
            rest_size = forest_size(mass - j, zeros - 1)
            first_pairs = self.cat_pairs(j, phase) * rest_size
            rest_pairs = self.forest_pairs(mass - j, zeros - 1, phase + j)
            count = first_pairs + self.fixed.count(j, phase) * rest_pairs
            if index < count:
                if index < first_pairs:
                    first_rank, rest_rank = divmod(index, rest_size)
                    first = self.unrank_pair(j, phase, first_rank)
                    rest = self.all_forest_unrank(mass - j, zeros - 1, rest_rank)
                else:
                    first_rank, rest_rank = divmod(index - first_pairs, rest_pairs)
                    first = self.fixed.unrank(j, phase, first_rank)
                    rest = self.unrank_forest_pair(mass - j, zeros - 1, phase + j, rest_rank)
                return first + (0,) + rest
            index -= count
        raise AssertionError('forest-pair partition failed')

    def rank(self, state, phase=0):
        kind, index = self.label(state, phase)
        n = len(state)
        if kind == 'fixed':
            return index
        if kind == 'left':
            return self.fixed.count(n, phase) + index
        return catalan_number(n) - 1 - index

    def unrank(self, n, index, phase=0):
        fixed, total = self.fixed.count(n, phase), catalan_number(n)
        ReflectionTable._check_rank(index, total)
        if index < fixed:
            return self.fixed.unrank(n, phase, index)
        left = index < (total + fixed) // 2
        pair_rank = index - fixed if left else total - 1 - index
        x = self.unrank_pair(n, phase, pair_rank)
        return x if left else self.reflect(x, phase)

    def reflected_rank(self, n, index, phase=0):
        fixed, total = self.fixed.count(n, phase), catalan_number(n)
        ReflectionTable._check_rank(index, total)
        return index if index < fixed else total + fixed - 1 - index


def piece_bound(width):
    """All-width lower bound for the default, lex-fallback D-normal order."""
    if type(width) is not int or width < 7:
        raise ValueError('integer width at least seven required')
    forced = catalan_number(width - 7)
    return dict(width=width, fallback='lex', forced_bad_edges=forced,
                companion_piece_lower_bound=forced + 1,
                sweep_piece_lower_bound=forced,
                companion_partial_pairing_lower_bound=(forced + 3) // 4,
                canonical_period_computed=False)


def primitive(x):
    return ((x[0] + 1,) + x[1:] + (0,)) if x else (1,)


def embedded_witness(prefix, order):
    """One certified bad edge for each supplied Catalan prefix of size n-7."""
    if order.recursive_fallback:
        raise ValueError('the lex embedding requires lex fallback')
    u = tuple(prefix)
    if u:
        catalan(u)
    k, n = len(u), len(u) + 7
    edge = (0, 0, 0, 1, 1)[k % 5]
    left_tail, right_tail = lex_unrank(3, edge), lex_unrank(3, edge + 1)
    v, w = primitive(u) + left_tail, primitive(u) + right_tail
    x, y = (1, 2, 0) + order.power(v, 1), (1, 2, 0) + order.power(w, 1)
    hx, hy = order.reflect(x, -1), order.reflect(y, -1)
    inputs, outputs = (order.rank(x), order.rank(y)), (order.rank(hx), order.rank(hy))
    assert inputs[1] == inputs[0] + 1 and abs(outputs[1] - outputs[0]) > 1
    return dict(width=n, prefix=u, phase=k % 5, source_pair=(x, y),
                image_pair=(hx, hy), input_ranks=inputs, output_ranks=outputs,
                rank_gap=abs(outputs[1] - outputs[0]))


def recursive_piece_bound(width, table=None):
    """Exponential-subsequence bound for the recursive-fallback D order.

    The theorem applies to odd widths >=11. The even-width case is not
    needed to exclude a uniform exp(o(n)) explicit interval representation.
    """
    if type(width) is not int or width < 11 or width % 2 != 1:
        raise ValueError('odd integer width at least eleven required')
    if table is None:
        table = ReflectionTable(width - 10)
    forced = table.forest_count(width - 11, 1, 1)
    return dict(width=width, fallback='recursive', forced_bad_edges=forced,
                companion_piece_lower_bound=forced + 1,
                sweep_piece_lower_bound=forced,
                companion_partial_pairing_lower_bound=(forced + 3) // 4,
                canonical_period_computed=False)


def recursive_witness(width, index, order):
    """Construct a distinct bad edge from a supplied head-two fixed rank.

    This uses two four-cell seeds and polynomial recursive constructors;
    it neither lists the exponentially many witnesses nor traverses a cycle.
    """
    if not order.recursive_fallback:
        raise ValueError('the nested witness requires recursive fallback')
    bound = recursive_piece_bound(width, order.fixed)
    ReflectionTable._check_rank(index, bound['forced_bad_edges'])
    mass = width - 8
    u = order.fixed.unrank(mass, 0, index)
    assert u[0] == 2
    sources, images, seed_ranks = [], [], []
    for j in (0, 1):
        w = order.fixed.unrank(4, mass, j)
        v = order.inject(u + (0,) + w)
        x = (2, 1, 0) + order.power(v, 1)
        sources.append(x)
        images.append(order.reflect(x, -1))
        seed_ranks.append(order.rank(order.power(w, -1)))
    inputs = tuple(map(order.rank, sources))
    outputs = tuple(map(order.rank, images))
    assert inputs[1] == inputs[0] + 1
    assert outputs[1] - outputs[0] == seed_ranks[0] - seed_ranks[1]
    assert abs(outputs[1] - outputs[0]) > 1
    return dict(width=width, fixed_prefix_rank=index, fixed_prefix=u,
                seed_phase=mass, source_pair=tuple(sources), image_pair=tuple(images),
                input_ranks=inputs, output_ranks=outputs,
                seed_ranks=tuple(seed_ranks), rank_gap=abs(outputs[1] - outputs[0]))
