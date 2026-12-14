"""Compare the unit tape to direct gap-by-gap simulation."""

from itertools import product

import pytest

from rank_section_endpoints import step
from rank_section_tape import EndpointTape
from test_rank_section_linear import sections


def test_small_tapes():
    for h, jump, s in product((3, 4), (1, 2), range(2, 8)):
        moves = {}
        for q in product((0, 1), repeat=s):
            expected = {}
            for word, t in sections(h, jump, q).values():
                rule = 2 * (word[0] > h) + (word[-1] > h)
                assert rule not in expected
                expected[rule] = tuple(word), t
            moves[q] = expected
        for q, expected in moves.items():
            for i in range(4):
                if i not in expected:
                    with pytest.raises(ValueError):
                        EndpointTape(h, jump, q, [i])
                    continue
                tape = EndpointTape(h, jump, q, [i])
                assert (tape.section(0), tape.final) == expected[i]
                t = q
                seen = set()
                while t not in seen and i in moves[t]:
                    seen.add(t)
                    t = moves[t][i][1]
                if t == q:
                    assert tape.period() == len(seen)
                else:
                    assert t not in seen
                    with pytest.raises(ValueError):
                        tape.period()
                for j in range(4):
                    if j in moves[tape.final]:
                        two = EndpointTape(h, jump, q, [i, j, (0, 1)])
                        assert (two.section(1), two.final) == moves[tape.final][j]
                    else:
                        with pytest.raises(ValueError):
                            EndpointTape(h, jump, q, [i, j, (0, 1)])


@pytest.mark.parametrize(
    ("h", "jump", "seed", "loop"),
    [(3, 1, "1001001001", "0111"), (4, 2, "1" * 13, "10000")],
)
def test_block(h, jump, seed, loop):
    initial = q = tuple(map(int, seed))
    rules = []
    words = []
    for short in map(int, loop):
        word, q = step(q, h, jump, short)
        words.append(tuple(word))
        rule = 2 * (word[0] > h) + (word[-1] > h)
        if rule not in rules:
            rules.append(rule)
        leaf = rules.index(rule)
        if len(words) == 1:
            root = leaf
        else:
            rules.append((root, leaf))
            root = len(rules) - 1
    assert q == initial
    for _ in range(140):
        rules.append((root, root))
        root += 1
    tape = EndpointTape(h, jump, initial, rules)
    assert tape.final == initial
    assert tape.period() == 1
    assert tape.size == len(loop) << 140
    for k in (0, 1, 2**135 + 561, tape.size - 1):
        assert tape.section(k) == words[k % len(words)]
    with pytest.raises(IndexError):
        tape.section(tape.size)
    with pytest.raises(ValueError):
        EndpointTape(
            h, jump, initial, [*rules, rules[0] ^ 1, (root, root + 1), (root + 2, root)]
        )


def test_linear_lift():
    # A ring of 73-gap and 74-gap words, each starting and ending long.
    a = (1,) * 73
    b = (1,) * 70 + (0,) * 3 + (1,)
    for k in (1, 2, 8, 24):
        initial = a * (k - 1) + b
        tape = EndpointTape(4, 2, initial, [3])
        assert tape.period() == k
        assert (
            tape.final
            == initial[len(tape.section(0)) :] + initial[: len(tape.section(0))]
        )
