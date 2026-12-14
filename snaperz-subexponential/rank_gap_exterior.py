"""Finite witness of a repeated prefix pair with a changing exterior."""

from carry_return_activation import piles
from defect_front import front
from rank_cover import contacts, step
from rank_gap_finite import finite
from rank_gap_products import Copy, copies
from rank_release_dual import back


LEFT = ((0,)*18+(18,)*6+(20,)*8+(22,)*4+(28,)*4+(30,)*2+(34,)*2)
RIGHT = (0, 0, 1, 2, 4, 4, 4, 4, 4, 4, 9, 9, 9, 10, 10, 10,
         16, 16, 17, 17, 17, 17, 17, 18, 18, 18, 21, 22, 22, 22,
         24, 24, 28, 28, 32, 32, 33, 34, 34, 34, 36, 36, 37, 38,
         40, 40, 40, 40)
CLOSE = 200755
LAST = 200657
FROM = 199079
START = 108500


def check(condition):
    if not condition:
        raise AssertionError("exterior witness failed")


def pair(rows):
    """Use a short connected projection encompassing the ordinary events."""
    seen = 0
    for row in rows:
        seen |= contacts(row)
    check(next(i for i in range(1, 44) if not seen >> i & 1) == 38)
    graph, parts, _ = finite(rows[0][:38], len(rows))
    for (x, z), paths in copies(graph, parts):
        if (x.cut, z.cut, graph.start[z]+START-1) != (6, 16, 109014):
            continue
        check(x.kind == z.kind == "ordinary")
        check((len(x.row), len(z.row)) == (8, 22))
        check((graph.span[x], graph.span[z]) == (7, 428))
        check(paths == (Copy(167, 4), Copy(271, 4)))
        check(z.row == rows[109449-START][:22])
        for t in (109188, 109292):
            check(x.row == rows[t-START][:8])
        return
    raise AssertionError("missing pair")


def certificate():
    initial = LEFT+tuple(44+j for j in RIGHT)
    check(front(piles(initial)) is None)
    check(piles(initial)[:17] == (18,)+(0,)*16)
    x = LEFT
    seen = 0
    for _ in range(205):
        x = back(x)
        check(x[-1] < 43)
        seen |= contacts(x)
    check(seen == (1 << 44)-2)
    x = LEFT
    sample = []
    mark = 0
    seen = 0
    used = set()
    for t in range(CLOSE):
        check(x[-1] < 43)
        if t <= 21:
            j = 21-t
            mark |= 1 << (x[2*j]+j)
        if START <= t < START+1500:
            sample.append(x)
        if t >= LAST:
            seen |= contacts(x)
        used.update(x)
        x = step(x)
    check(x[-1] == 43 and used == set(range(43)))
    check(seen == (1 << 44)-2)
    check(mark == 0x8340cb78155243)
    pair(sample)

    y = RIGHT
    used = set()
    for t in range(CLOSE):
        check(not t or y != RIGHT)
        if FROM <= t <= LAST:
            used.update(y)
        y = step(y)
    check(used == set(range(48)))
    check(LAST+1 >= 428**2)
    return 1+FROM//2


if __name__ == "__main__":
    print(certificate(), "even-phase starts")
