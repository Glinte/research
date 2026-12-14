"""First nonzero sum of separately compressed words. See carry-return-linear.md."""

from functools import lru_cache


def _nonsingular(rows, columns, binary):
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

    answer = bool(determinant(columns))
    determinant.cache_clear()
    return answer


def _template(words, word, u, k, width):
    """Center the window at [u,u+k), with k positions on both sides."""
    start = u - k
    while True:
        left, right = words.children[word]
        size = words.size[left]
        if start + 3*k <= size:
            word = left
        elif size <= start:
            word, start = right, start - size
        else:
            block, offset = divmod(start, width)
            return (word, block), offset


def first_nonzero(words, streams, *, binary=False):
    """Least index with nonzero sum, or common length. Use integer letters.

    Set binary=True to sum modulo two. Pass a nonempty iterable of
    grammar roots in one local_history_words.Words table.
    """
    streams = tuple(streams)
    if not streams:
        raise ValueError("use at least one stream")
    length = words.size[streams[0]]
    if any(words.size[word] != length for word in streams):
        raise ValueError("stream lengths differ")
    r = len(streams)
    bases = {}
    pending = [(0, 1 << length.bit_length())]
    while pending:
        u, k = pending.pop()
        if u >= length:
            continue
        if k == 1:
            total = sum(words.at(word, u) for word in streams)
            if (total % 2 if binary else total):
                return u
            continue
        if u >= k and u + 2*k <= length:
            width = (k - 1) // r + 1
            templates, offsets = zip(*(_template(words, word, u, k, width)
                                       for word in streams))
            key = k, (u // k) % 2, templates
            rows, pivots = bases.get(key, ((), ()))
            # Equal relative shifts give proportional rows.
            if any(all(a - b == offsets[0] - row[0] for a, b in zip(offsets, row))
                   for row in rows):
                continue
            extended = rows + (offsets,)
            for j in range(r):
                if j not in pivots and _nonsingular(extended, pivots + (j,), binary):
                    bases[key] = extended, pivots + (j,)
                    break
            else:
                continue
        pending.append((u + k//2, k//2))
        pending.append((u, k//2))
    return length
