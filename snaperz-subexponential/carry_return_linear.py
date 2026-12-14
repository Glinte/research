"""First nonzero sum of separately compressed words. See carry-return-linear.md."""

from functools import lru_cache
from math import gcd


def _minor(rows, columns, binary):
    """Expand a shifted monomial minor over Q(X) or F2(X)."""
    @lru_cache(None)
    def determinant(indices):
        if not indices:
            return {0: 1}
        row = rows[len(indices) - 1]
        answer = {}
        for j, i in enumerate(indices):
            shift = row[i]
            sign = 1 if binary or (len(indices) - j) % 2 else -1
            rest = indices[:j] + indices[j + 1:]
            for d, c in determinant(rest).items():
                e = d + shift
                v = answer.get(e, 0) + sign * c
                if binary:
                    v %= 2
                if v:
                    answer[e] = v
                else:
                    answer.pop(e, None)
        return answer

    answer = determinant(columns)
    determinant.cache_clear()
    return answer


def _nonsingular(rows, columns, binary):
    return bool(_minor(rows, columns, binary))


def _repeats(rows, offsets):
    """Equal relative shifts give proportional rows."""
    return any(row is not None and
               all(a-b == offsets[0]-row[0] for a, b in zip(offsets, row))
               for row in rows)


def _field_update(bases, key, offsets, binary):
    rows, pivots = bases.get(key, ((), ()))
    if _repeats(rows, offsets):
        return False
    extended = rows + (offsets,)
    for j in range(len(offsets)):
        if j not in pivots and _nonsingular(extended, pivots + (j,), binary):
            bases[key] = extended, pivots + (j,)
            return True
    return False


def _content(rows, modulus):
    """GCD of determinant coefficients. A missing row i stands for M e_i."""
    columns = tuple(i for i, row in enumerate(rows) if row is not None)
    real = tuple(rows[i] for i in columns)
    coefficients = _minor(real, columns, False).values()
    return gcd(*coefficients) * modulus**(len(rows)-len(real))


def _modular_update(parts, offsets, modulus):
    """Decrease a determinant valuation if possible, without factoring M."""
    for index, (part, rows) in enumerate(parts):
        if _repeats(rows, offsets):
            continue
        old = _content(rows, modulus)
        for i in range(len(rows)):
            trial = rows[:i] + (offsets,) + rows[i+1:]
            new = _content(trial, modulus)
            drop = old // gcd(old, new)
            if gcd(drop, part) == 1:
                continue
            # Take every prime power of part whose prime divides drop.
            lower = gcd(part, pow(drop, part.bit_length(), part))
            if lower != part:
                parts.append((part // lower, rows))
            parts[index] = (lower, trial)
            return True
    return False


def _template(words, word, u, k, width):
    """Center the window at [u,u+k), with k positions on both sides."""
    start = u - k
    while True:
        if not words.children[word]:
            # A compressed terminal with its own internal access method.
            return None, word
        left, right = words.children[word]
        size = words.size[left]
        if start + 3*k <= size:
            word = left
        elif size <= start:
            word, start = right, start - size
        else:
            block, offset = divmod(start, width)
            return (word, block), offset


def first_nonzero(words, streams, *, binary=False, modulus=None):
    """Least index with nonzero sum, or common length. Use integer letters.

    Pass a nonempty iterable of grammar roots in one local_history_words.Words
    table. Set modulus=M to sum modulo M, or binary=True for modulo two.
    """
    if modulus is not None and (type(modulus) is not int or modulus < 2):
        raise ValueError("use an integer modulus of at least two")
    if binary and modulus not in (None, 2):
        raise ValueError("binary=True requires modulus two")
    if binary:
        modulus = 2
    binary = modulus == 2
    margin = 1 if modulus is None else modulus.bit_length()-1
    streams = tuple(streams)
    if not streams:
        raise ValueError("use at least one stream")
    length = words.size[streams[0]]
    if any(words.size[word] != length for word in streams):
        raise ValueError("stream lengths differ")
    if hasattr(words, 'lane_sum'):
        return words.lane_sum(streams, modulus)
    r = len(streams)
    bases = {}
    pending = [(0, 1 << length.bit_length())]
    while pending:
        u, k = pending.pop()
        if u >= length:
            continue
        if k == 1:
            total = sum(words.at(word, u) for word in streams)
            if (total % modulus if modulus else total):
                return u
            continue
        if u >= k and u + 2*k <= length:
            width = (k - 1) // (r*margin) + 1
            templates, offsets = zip(*(_template(words, word, u, k, width)
                                       for word in streams))
            if None in templates:
                terminal = offsets[templates.index(None)]
                bad = words.terminal_sum(streams, u, k, terminal, modulus)
                if bad < k:
                    return u+bad
                continue
            key = k, (u // k) % 2, templates
            if modulus and not binary:
                parts = bases.setdefault(key, [(modulus, (None,)*r)])
                if not _modular_update(parts, offsets, modulus):
                    continue
            elif not _field_update(bases, key, offsets, binary):
                continue
        pending.append((u + k//2, k//2))
        pending.append((u, k//2))
    return length
