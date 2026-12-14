"""Literal filters on section excesses. See rank-section-filters.md."""

from itertools import accumulate


def templates(excesses, horizons):
    """Input starts at the packed root. H[q] is the all-one erasure time."""
    starts = list(accumulate((466 + c for c in excesses[1:]), initial=0))
    result = {}
    for q in range(16, 16 + excesses[0]):
        d = starts.index(horizons[q] - 451)
        if d and d not in result:
            word = tuple(excesses[1 : d + 1])
            assert max(word) < q - 15
            result[d] = q - 15, word
    return result


def annotate(word, patterns):
    """Largest matching centered pattern at each position."""
    out = []
    for j, c in enumerate(word):
        radius = 0
        for d, (threshold, pattern) in patterns.items():
            if d <= radius or c < threshold or j < d or j + d >= len(word):
                continue
            if word[j - d : j][::-1] == pattern == word[j + 1 : j + d + 1]:
                radius = d
        out.append((c, radius))
    return out


def maxima(letters):
    """Increasing positions of the inclusion-maximal intervals."""
    out = []
    for j, (_, d) in enumerate(letters):
        while out and j - d <= out[-1] - letters[out[-1]][1]:
            out.pop()
        if not out or j + d > out[-1] + letters[out[-1]][1]:
            out.append(j)
    return out


def join_maxima(letters, split):
    """Independent check of the suffix and prefix cuts at one grammar seam."""
    left = maxima(letters[:split])
    right = [split + j for j in maxima(letters[split:])]
    start = min(j - letters[j][1] for j in right)
    end = max(j + letters[j][1] for j in left)
    return [j for j in left if j - letters[j][1] < start] + [
        j for j in right if j + letters[j][1] > end
    ]


def encode(word, patterns):
    letters = annotate(word, patterns)
    out = []
    end = -1
    for j in maxima(letters):
        c, radius = letters[j]
        out.append((c, radius, j + radius - end))
        end = j + radius
    return out


def decode(entries, words):
    out = []
    for c, radius, size in entries:
        template = words[radius]
        assert 1 <= size <= 2 * radius + 1
        out.extend((template[::-1] + (c,) + template)[-size:])
    return tuple(out)


def pack(excesses, horizons):
    patterns = templates(excesses, horizons)
    d = max(patterns, default=0)
    gap = tuple(excesses[1 + d : len(excesses) - d])
    levels = {r: threshold + 15 for r, (threshold, _) in patterns.items()}
    return len(excesses), excesses[0], levels, encode(gap, patterns)


def unpack(length, first, levels, gap, *, earlier):
    """Reconstruct using the actual section words of smaller packed widths."""
    words = {0: ()}
    for r, q in levels.items():
        assert q < first + 16
        words[r] = earlier[q][1 : r + 1]
        assert len(words[r]) == r
    template = words[max(words)]
    tail = min(len(template), length - 1 - len(template))
    return (first,) + template + decode(gap, words) + template[:tail][::-1]
