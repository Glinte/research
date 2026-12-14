"""Finite tape checks for the component and contact arguments in paired-critical.md."""

from functools import cache

from controlled_peak import positions
from defect_front import front
from paired_layers import lift, masks, step
from resume_layers import retime
from snaperz import states, sweep


def sites(word):
    return tuple(i for i in range(word.bit_length()) if word >> i & 1)


def movie(word, phase, q):
    schedule = masks(max(1, word.bit_length() + q))
    rows = [sites(word)]
    joins = {}
    for t in range(q):
        parity = (phase + t) % 2
        bonds = [(s - parity) // 2 for s in rows[-1]]
        for j, (a, b) in enumerate(zip(bonds, bonds[1:])):
            if b - a <= 1:
                joins.setdefault(j, t)
        word = step(word, schedule[parity])
        rows.append(sites(word))
    return rows, joins


def test_isolated_components():
    q = 6
    for word in range(1, 1 << 10):
        for phase in range(2):
            rows, joins = movie(word, phase, q)
            start = 0
            for j in range(len(rows[0])):
                if j in joins:
                    continue
                left = rows[0][start]
                part = sum(1 << (x - left) for x in rows[0][start:j+1])
                isolated, links = movie(part, (phase - left) % 2, q)
                assert len(links) == j - start
                for full, local in zip(rows, isolated):
                    assert tuple(x - left for x in full[start:j+1]) == local
                    assert all(s <= 3*i for i, s in enumerate(local))
                start = j + 1


@cache
def native_rows(k):
    return {retime(x): x for x in states(2*k) if front(x) is None}


def test_join_gives_ordinary_contact():
    q = 6
    for word in range(1, 1 << 10, 2):
        k = word.bit_count()
        if k > 5 or any(s > 3*i for i, s in enumerate(sites(word))):
            continue
        for phase in range(2):
            rows, joins = movie(word, phase, q)
            x = native_rows(k)[lift(word, phase)]
            ordinary = []
            for _ in range(q + k + 1):
                p = positions(x)
                assert all(p[i+1] - p[i] <= 1 for i in range(0, 2*k, 2))
                ordinary.append(p)
                x = sweep(x)
            for j, t in joins.items():
                p = ordinary[t + k - j]
                gap = p[2*j+2] - p[2*j+1]
                a, b = rows[t+1][j:j+2]
                h = a + int(a % 2 == (phase+t) % 2)
                assert gap == b - 1 - h + int(b <= h)
                assert gap <= 1
