"""Delay queues for left-moving waves and the first exponential directions."""

from collections import Counter
from itertools import product

from critical_shift import shift
from orbit_lift_returns import components, restrict
from orbit_lift_waves import reflect
from queue_cycles import step
from ring_dynamics import ring_inverse
from snaperz import states


def _seeds(m, h):
    # A quiet cycle uses a width-m queue and the all-zero register.
    for q in states(m):
        yield q, 0
    # Positive drives visit a singleton head. At that time every trailing
    # part of the register has at most half its bits set.
    for mask in range(1, 1 << h):
        if any(2*(mask % (1 << j)).bit_count() > j for j in range(1, h+1)):
            continue
        for z in states(m+mask.bit_count()-1):
            yield (1,)+z, mask


def _edges(vertex, h):
    q, mask = vertex
    expected, suffix = divmod(mask, 1 << (h-1))
    for bit in (0, 1):
        output, y = step(q, bit)
        if expected == output:
            yield (y, 2*suffix+bit), bit


def delay_graph(m, h):
    """All cycle edges enforcing a delay h in a queue of base width m."""
    if any(type(n) is not int or n < 1 for n in (m, h)):
        raise ValueError("positive displacement magnitude and delay required")
    graph = {}
    pending = list(_seeds(m, h))
    while pending:
        state = pending.pop()
        if state not in graph:
            graph[state] = list(_edges(state, h))
            pending.extend(v for v, _ in graph[state])
    return {v: edges for s in components(graph)
            for v, edges in restrict(graph, s).items()}


START = (((3, 0, 0, 2, 0), 0b11000000), ((3, 0, 0, 1), 0b10000000))
DRIVES = tuple(tuple(map(int, w)) for w in ("01011000000", "10110000000"))
BLOCKS = (
    ("300202200", "300140100"),
    ("310110", "312000"),
    ("201210210", "201114000"),
    ("130110", "500100"),
    ("212010", "212100"),
    ("120113010", "120203100"),
    ("400200", "410100"),
    ("112200", "112110"),
)


def encode(bits):
    """Eight independent bits per 57 cells, with F^8 shifting left by three."""
    b = tuple(bits)
    if not b or len(b) % 8 or any(a not in (0, 1) for a in b):
        raise ValueError("a positive multiple of eight bits required")
    return tuple(int(c) for i, a in enumerate(b) for c in BLOCKS[i % 8][a])


def _walk(start, bits):
    for bit in bits:
        end = next(v for v, b in _edges(start, 8) if b == bit)
        yield start, end, bit
        start = end


def _component_certificate(graph):
    expected = set()
    for start in START:
        for i, w in enumerate(DRIVES):
            path = list(_walk(start, w))
            assert path[-1][1] == START[i]
            expected.update(path)
    assert len({v for v, _, _ in expected}) == 24
    assert len(expected) == 26
    other = ((2, 0, 2, 1, 0), 0b10001000)
    path = list(_walk(other, (1, 0, 0, 0)))
    assert path[-1][1] == other
    expected.update(path)
    assert expected == {(v, w, d) for v in graph for w, d in graph[v]}
    left = {shift(q, j) for (q, _), _, _ in path for j in range(5)}
    right = {reflect(x, 8, -3)[0] for x in left}
    assert len(left) == len(right) == 10
    assert {len(x) for x in right} == {10}
    y = other[0]
    for _ in range(10):
        left.remove(y)
        y = ring_inverse(y)
    assert not left and y == other[0]


def _block_certificate():
    for a, b in BLOCKS:
        assert len(a) == len(b) and a != b
    allowed = [set(ab) for pair in BLOCKS for ab in zip(*pair)]
    assert len(allowed) == 57
    for j in range(1, 57):
        assert any(not (a & b) for a, b in zip(allowed, shift(allowed, j)))

    # No two different bit indices used in one local equality alias mod 8.
    indices = [i for i, (a, b) in enumerate(BLOCKS) for _ in a]

    def index(j):
        return 8*(j//57)+indices[j % 57]

    for j in range(57):
        selected = {index(j-1), index(j), index(j+1), index(j-21)+3}
        assert len(selected) == len({i % 8 for i in selected})
    for bits in product(range(2), repeat=8):
        x = encode(bits)
        assert ring_inverse(x) == shift(encode(shift(bits, 3)), -21)
        w = tuple(d for b in reversed(bits) for d in DRIVES[b])
        for start in START:
            path = list(_walk(start, w))
            assert path[-1][1] == START[bits[0]]
            assert tuple(a for _, (q, _), _ in path[::-8] for a in q) == x


def certificate():
    """Check all open-cone right times <=11 and left times <=7."""
    records = {}
    for h in range(2, 11):
        for m in range(1, h):
            if h > 7 and m+h > 11:
                continue
            graph = delay_graph(m, h)
            records[m, h] = len(graph), sum(len(row) > 1 for row in graph.values())
            if (m, h) == (3, 8):
                _component_certificate(graph)
            else:
                assert records[m, h][1] == 0
    _block_certificate()
    return records


def first_count(n, *, right=False, modulus=None):
    """Nonconstant labelled waves at (p,r)=(8,-3) or (11,3)."""
    if type(n) is not int or n < 1:
        raise ValueError("positive ring width required")
    if modulus is not None and (type(modulus) is not int or modulus < 1):
        raise ValueError("positive modulus required")
    total = 10 if n % (10 if right else 5) == 0 else 0
    if n % 57 == 0:
        total += 57*pow(2, (11 if right else 8)*(n//57), modulus)
    return total if modulus is None else total % modulus


def period_counts(n, *, right=False):
    """Exact counts by primitive temporal period in the same two families."""
    if type(n) is not int or n < 1:
        raise ValueError("positive ring width required")
    counts = Counter()
    if n % (10 if right else 5) == 0:
        counts[10] = 10
    if n % 57 == 0:
        size = (11 if right else 8)*(n//57)
        words = {}
        for d in range(1, size+1):
            if size % d == 0:
                words[d] = 2**d-sum(w for i, w in words.items() if d % i == 0)
                counts[19*d] = 57*words[d]
    return dict(counts)


if __name__ == "__main__":
    for parameters, data in certificate().items():
        print(*parameters, *data)
