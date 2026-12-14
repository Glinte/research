"""Audit the open-prefix obstruction for triples and all erasure depths."""

from collections import deque
from itertools import accumulate, islice, pairwise
from random import Random

from rank_section_root import PERIOD, connector, continuation
from rank_section_root_tests import block
from test_rank_triple_xor import triple


def counts(step):
    h = step + 2
    table = [1]
    for k in range(1, 439 - h):
        table.append(sum(table[k - j] for j in (h, 2 * h + step) if k >= j))
    return table


def gaps(step, table, rank):
    """Unrank a sequence starting and ending short, with no adjacent longs."""
    h = step + 2
    word = [h]
    k = 438 - h
    assert 0 <= rank < table[k]
    while k:
        subtotal = table[k - h] if k >= h else 0
        if rank < subtotal:
            word.append(h)
            k -= h
        else:
            rank -= subtotal
            word.extend((h + step, h))
            k -= 2 * h + step
    assert k == rank == 0
    return word


def test_compositions():
    for step, size, base in (
        (1, 1435673806377205827401066451, 11429),
        (2, 33418772393420385783, 11008),
    ):
        assert counts(step)[-1] == size
        assert size * 10000**PERIOD > base**PERIOD


def test_adaptive_obstruction():
    start, _ = deque(connector(), maxlen=1)[-1]
    random = Random(19)
    for step in (1, 2):
        table = counts(step)
        indices = [0, 1, table[-1] - 1] + [
            random.randrange(table[-1]) for _ in range(4)
        ]
        words = [gaps(step, table, index) for index in indices]
        blocks = [block(set(accumulate(word[:-1], initial=-2))) for word in words]
        rows = [
            x
            for x, _ in islice(
                continuation(start, [2] * (len(words) + 1), blocks, step),
                PERIOD * (len(words) + 1),
            )
        ]
        for j, word in enumerate(words):
            block_rows = rows[(j + 1) * PERIOD : (j + 2) * PERIOD]
            z = -2
            for old, new in pairwise(word):
                z += old
                t = 16 + z
                assert not block_rows[t][17]
                assert block_rows[t + 1][17] == old - 1
                assert all(x[16] and x[17] for x in block_rows[t + 1 : t + new])
                assert not block_rows[t + new][17]
                if new > old:
                    witness = t + new - 1
                    assert 20 <= witness <= 448
                    assert all(not block_rows[witness + d][15] for d in (-1, 0, 1))
                    for residue in (16, 17):
                        assert 1 <= witness - residue <= witness - residue + 3 <= 436
                    assert new - old == step
                    assert step == 1 or new - 1 == old + 1
        for t in range(PERIOD, len(rows) - 43):
            for i in range(19, 62):
                assert triple(rows[t], i) == triple(rows[t + i - 19], 19)
