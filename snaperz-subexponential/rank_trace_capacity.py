"""Two current words replay the sites outside an omitted interval."""

from typing import NamedTuple

from local_history import inverse


def _unary(number):
    return "1" * number + "0"


def _read(bits):
    value = 0
    while next(bits) == "1":
        value += 1
    return value


def current(row, cut):
    """Rightward flux between sites cut-1 and cut, with zero exterior."""
    if cut == 0 or cut == len(row):
        return 0
    return row[cut - 1] * (row[cut] == 0) - (row[cut - 1] > 0)


def components(rows):
    """Yield start, end and padded initial state of each active component."""
    active = tuple(map(any, zip(*rows))) + (False,)
    start = 0
    for end, used in enumerate(active):
        if not used:
            if start < end:
                data = rows[0][start:end]
                yield start, end, data + (0,) * (sum(data) - len(data))
            start = end + 1


def encode_chunk(rows, threshold):
    """Separate self-delimiting descriptions for every cut of a chunk."""
    codes = ["0"] * (len(rows[0]) + 1)
    large = 0
    for start, end, data in components(rows):
        if len(data) >= threshold:
            large += len(data)
            for cut in range(start + 1, end):
                codes[cut] = "11" + "".join(
                    _unary(current(row, cut) + 1) for row in rows[:-1]
                )
        else:
            header = "10" + _unary(len(data)) + "".join(map(_unary, data))
            for cut in range(start + 1, end):
                codes[cut] = header + _unary(cut - start)
    return codes, large


def decode_chunks(word, ticks, chunk):
    """Yield only the requested currents, dropping any final padding."""
    bits = iter(word)
    for start in range(0, ticks, chunk):
        count = min(chunk, ticks - start)
        if next(bits) == "0":
            yield from (0 for _ in range(count))
        elif next(bits) == "1":
            for _ in range(count):
                yield _read(bits) - 1
        else:
            data = tuple(_read(bits) for _ in range(_read(bits)))
            cut = _read(bits)
            for _ in range(count):
                yield current(data, cut)
                data = inverse(data)


class Movie(NamedTuple):
    prefix: tuple
    suffix: tuple
    outgoing: str
    incoming: str


def encode(row, hidden, ticks, chunk, threshold):
    """Hide [a,b) and choose cuts in its outer quarters (ends allowed)."""
    a, b = hidden
    if not 0 <= a < b <= len(row) or ticks < 0 or min(chunk, threshold) < 1:
        raise ValueError("invalid hidden interval, duration or chunk parameters")
    parts = [[] for _ in range(len(row) + 1)]
    data = row
    for _ in range(0, ticks, chunk):
        rows = [data]
        for _ in range(chunk):
            data = inverse(data)
            rows.append(data)
        codes, _ = encode_chunk(rows, threshold)
        for column, code in zip(parts, codes):
            column.append(code)
    words = ["".join(column) for column in parts]
    margin = (b - a) // 4
    left = min(range(a, a + margin + 1), key=lambda cut: len(words[cut]))
    right = min(range(b - margin, b + 1), key=lambda cut: len(words[cut]))
    return Movie(row[:left], row[right:], words[left], words[right])


def _advance(data, incoming, outgoing):
    fluxes = [incoming, *(current(data, i) for i in range(1, len(data))), outgoing]
    return tuple(x + fluxes[i] - fluxes[i + 1] for i, x in enumerate(data))


def replay(movie, ticks, chunk):
    """Recover both outside intervals throughout the window."""
    left, right, outgoing, incoming = movie
    yield left, right
    for a, b in zip(
        decode_chunks(outgoing, ticks, chunk), decode_chunks(incoming, ticks, chunk)
    ):
        left = _advance(left, 0, a)
        right = _advance(right, b, 0)
        yield left, right
