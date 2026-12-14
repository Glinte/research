"""Reversed erasure schedules and control of a single pile by a Catalan prefix."""

from functools import cache

from arithmetic_return_family import inverse_sweep
from queue_cycles import step
from reverse_erasure import dual
from snaperz import sweep


WINDOW = 16


def undo(row, word):
    """Reverse a deletion record in reading order. An empty eroder emits zero."""
    for bit in word:
        if bit:
            row = inverse_sweep(row+(1,))
        elif row and row[-1]:
            return None
        else:
            row = inverse_sweep(row)
    return row


def _sources(word, allowed, paired):
    """Reversed input streams keeping every swept tail terminal zero."""
    stack = [(0, (), ())]
    while stack:
        i, tail, source = stack.pop()
        if i == len(word):
            yield source
        elif word[i]:
            stack.append((i+1, tail+((1, 1) if paired else (1,)), source))
        else:
            if paired:
                # The hidden prefix starts in S_0, so its outputs begin
                # with zero, then repeat in pairs across these steps.
                out, tail = step(tail, source[0] if source else 0)
                if out:
                    continue
            for bit in (1, 0):
                longer = (bit,)+source
                if not allowed(longer, paired):
                    continue
                out, following = step(tail, bit)
                if not out:
                    stack.append((i+1, following, longer))


@cache
def language(length, paired=False):
    """Reversed deletion records, optionally compressed on staggered words."""
    if type(length) is not int or length < 0:
        raise ValueError("nonnegative length required")
    if not length:
        return frozenset({()})
    shorter = language(length-1, paired)
    possible = set()
    for prefix in shorter:
        for bit in (0, 1):
            word = prefix+(bit,)
            if word[1:] not in shorter:
                continue
            if not any(word) or next(_sources(word, _known, paired), None) is not None:
                possible.add(word)
    return frozenset(possible)


def _known(word, paired):
    return word in language(len(word), paired)


def _allowed(word, paired):
    return _known(word[:WINDOW], paired)


def witness(word, paired=False):
    """An erodible residual for undo, doubling each digit in paired mode."""
    word = tuple(word)
    if any(bit not in (0, 1) for bit in word):
        raise ValueError("bits required")
    if any(not _allowed(word[i:i+WINDOW], paired) for i in range(len(word))):
        return None
    memo = {}

    def problem(bits):
        options = _sources(bits, _allowed, paired) if any(bits) else iter(((),))
        return bits, options, next(options, None)

    pending = [problem(word)]
    while pending:
        bits, candidates, source = pending[-1]
        if source is None or not source:
            memo[bits] = None if source is None else ()
            pending.pop()
        elif source not in memo:
            pending.append(problem(source))
        elif memo[source] is not None:
            if paired:
                doubled = tuple(b for b in source for _ in range(2))
                v = inverse_sweep(undo(memo[source], doubled))
            else:
                v = undo(memo[source], source)
            memo[bits] = dual(v)
            pending.pop()
        else:
            pending[-1] = bits, candidates, next(candidates, None)
    return memo[word]


def transfer(zero, one, steps=128, width=WINDOW, paired=False):
    """Maximum weighted extension count in the width-bit factor restriction."""
    edges = language(width, paired)
    index = {x: i for i, x in enumerate(edges)}
    graph = [(index.get(x[1:]+(0,), -1), index.get(x[1:]+(1,), -1)) for x in edges]
    weights = [1]*len(edges)+[0]
    for _ in range(steps):
        weights = [zero*weights[i]+one*weights[j] for i, j in graph]+[0]
    return max(weights)


def shallow_stage(word, m):
    """Necessary final stage for a paired drive from a shallow first prime to P_m.

    Return (prefix length, packed half-width), or None if the test rules it out.
    The prefix includes the last reset. A zero prefix length means no reset.
    """
    word = tuple(word)
    if type(m) is not int or m < 1 or not word or any(b not in (0, 1) for b in word):
        raise ValueError("positive final prime index and nonempty binary drive required")
    k = len(word)-m+1
    if k < 0 or any(word[k:]):
        return None
    while k and word[k-1]:
        k -= 1
    arrivals = len(word)-k-(m-1)
    b = m-arrivals
    if b < 1 or (not k and b != 1):
        return None
    # The last reset starts at head two. For b>1 the preceding
    # prefix digit (if present) also reset, to P_1.
    for stop in ((k-1, k-2) if b > 1 else (k-1,)):
        if stop <= 0:
            continue
        excess = 0
        for digit in reversed(word[:stop]):
            excess += 1-2*digit
            if excess < 0:
                return None
    return k, b


def schedule(tail):
    """Zero for a stall, one for an advance, at the incoming pile."""
    room = 0
    for cell in reversed(tail):
        if type(cell) is not int or not 0 <= cell <= room+1:
            raise ValueError("tail must be a suffix of a Catalan row")
        room += 1-cell
    moves = []
    while tail:
        if tail[0]:
            moves.append(0)
            row = inverse_sweep(tail)
            tail = (row[0]-1,)+row[1:]
        else:
            moves.append(1)
            tail = inverse_sweep(tail[1:])
    return tuple(moves)


def suffix(word):
    """Decode a schedule whose every suffix has at least as many ones as zeros."""
    room = 0
    tail = ()
    for bit in reversed(word):
        if bit == 1:
            room += 1
            tail = (0,)+sweep(tail)
        elif bit == 0 and room:
            room -= 1
            tail = sweep((tail[0]+1,)+tail[1:])
        else:
            raise ValueError("invalid pile schedule")
    return tail


def complete(tail):
    """An erodible row with this suffix, or None if the single pass fails."""
    u = witness(schedule(tail))
    if u is not None:
        return u+(1+len(tail)-sum(tail),)+tuple(tail)
    return None
