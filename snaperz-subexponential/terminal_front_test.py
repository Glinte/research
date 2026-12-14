from itertools import product

from frontier_circuit import Circuit
from frontier_six import compile_six, increment
from frontier_six_register import RIGHT
from local_history_seams import PRICE, size
from rank_gap_depth import chain, flagged
from terminal_front import SPAN, clock, counter_gap, observe, spacing_certificate, tape


def test_sizes_and_probe():
    assert spacing_certificate()
    for b in (2, 5, 12):
        c = clock(flagged(b))
        old = chain(b)
        assert (c.k, c.q, c.turn) == (old.width, old.offset+11, old.turn)
        assert c.gap(1 << b) == old.lap-SPAN
        assert c.first+SPAN < c.turn


def test_watch():
    for b in range(1, 6):
        base = increment(b)
        initial = (0,)*base.wires
        marked, state = observe(base, initial)
        x = initial
        for _ in range(1 << b):
            x = base.apply(x)
            state = marked.apply(state)
            assert state[0] == (x == initial)
            assert state[1::2] == x
            assert not any(state[2::2])


def test_projected_targets():
    toggle = Circuit(3, ((0,), (1,), (2,)))
    for x in product(range(2), repeat=3):
        targets = {(x[2], x[0]), (1, 1)}
        marked, state = observe(toggle, x, (2, 0), targets)
        y = toggle.apply(x)
        assert marked.apply(state)[0] == ((y[2], y[0]) in targets)


def test_one_application():
    # Simulate the interleaved streams, using the certified logical port table.
    base = Circuit(1, ((0,),))
    marked, state = observe(base, (0,))
    c = clock(marked)
    words = tuple(tape(marked, state))
    letters, mass = map(sum, zip(*map(size, words)))
    assert c.turn == PRICE*letters+mass
    assert c.q == 542*(letters-1)+13
    assert c.k == 543*(letters-1)+mass+10

    program = compile_six(marked)
    first = program.ports.index(RIGHT)
    order = [first]+[i for i in range(len(program.ports)) if i != first]
    a, b, values = program.configuration(state)
    active = []
    for r in range(2*c.passes):
        out = list(values)
        for i in order:
            a, b, out[i] = program.ports[i].step(a, b, values[i])
            if i == first and a == b == 1:
                active.append(r)
        values = tuple(out)
    assert active == [0]
    assert (a, b, values) == program.configuration(state)


def test_large_counter():
    size = 100
    c, gap = counter_gap(size, 1 << size)
    assert gap == (c.application << size)-1601
    d, short = counter_gap(size, 313)
    assert (d.k, d.q) == (c.k, c.q)
    assert short == 313*d.application-1601


def test_modulus_gaps():
    from period_spectrum import counter, data

    for b in range(1, 5):
        for modulus in range(1, (1 << b)+1):
            marked, state = observe(counter(b), data(b, modulus), range(0, 3*b, 3))
            start = state
            for j in range(1, modulus+1):
                state = marked.apply(state)
                assert state[0] == (j == modulus)
            assert state == start


def test_known_endpoint_time():
    from frontier_space import Schedule

    for bit in (0, 1):
        schedule = Schedule(2, 1)
        circuit = schedule.compile(lambda logic, x: x)
        start = schedule.start(circuit, bit)
        first = schedule.m*(schedule.m+2)
        width = schedule.clock_bits
        hold = tuple(schedule.hold >> i & 1 for i in range(width))
        marked, state = observe(circuit, start, range(first, first+width),
                                ((0,)*width, hold))
        for j in range(1, schedule.hold+1):
            state = marked.apply(state)
            assert state[0] == (j == schedule.hold)
        assert state[1+2*schedule.m] == bit


def test_stretched_clock():
    for b in (2, 5, 12):
        c = clock(flagged(b))
        d = clock(flagged(b), c.k**2)
        assert d.k-d.q == c.k-c.q
        assert d.k > (d.k-d.q)**2
        assert d.first+d.span < d.turn
        assert d.span == SPAN+3*d.extra
        assert (d.span-SPAN) % 111 == 0
        assert d.first+d.span+d.gap(1 << b) == d.first+(d.application << b)


def test_color_zero_prefix():
    from snaperz import sweep

    first = (1, 1, 1, 2, 1, 0)
    block = first
    tail = (2, 1, 0)
    for digits in ("203010", "140010", "500010", "410010", "311010", "211200", "111210"):
        block, tail = sweep(block), sweep(tail)
        assert block == tuple(map(int, digits))
        assert sweep(block+tail) == sweep(block)+sweep(tail)
    assert block == first
