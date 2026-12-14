"""Reproduce the masked product reduction in rank-product-barrier.md."""

from itertools import product
from pathlib import Path
from runpy import run_path

from local_history_words import Words

code = run_path(str(Path(__file__).with_name('rank-column-left-check.py')))
Column, strip, join = (code[name] for name in ('Column', 'strip', 'join'))
LENGTH = code['LENGTH']


def splice(x, y):
    a, b = strip(9-4*x, 0), strip(9, y)
    data = {r: a[r] if r < 0 else b[r] for r in a}
    d, h = a[0].prefix, b[1].prefix
    pile = [1+v-u for u, v in zip(d, h)]
    data[0] = Column(d, pile, a[0].left, b[0].right)
    assert data[0].support() == a[0].support() == b[0].support()
    if x and y:
        assert pile[13:26] == [8, 9, 10, 11, 12]+[5]*8
    else:
        assert data == strip(9-4*x, y)
    return data


def check_joins():
    pieces = {key: splice(*key) for key in product(range(2), repeat=2)}
    for pair in product(pieces, repeat=2):
        a, b = (pieces[key] for key in pair)
        cols = {r: join(a[r], b[r]) for r in a}
        bad = {LENGTH*j+17 for j, (x, y) in enumerate(pair) if x*y}
        faults = set()
        for r, col in cols.items():
            if r:
                code['check'](r, col)
            assert 0 == min(col.prefix) and max(col.prefix) <= 45
            for t, x in enumerate(col.pile):
                j = (t+1) % (2*LENGTH)
                l, u = col.left[t], col.right[t]
                y, d = col.pile[j], col.prefix[t]
                assert x >= 0 and col.prefix[j]-d == (l if x else -y)
                if (r+t) % 2:
                    assert x % 2 == l and (d-r-l) % 2 == 0
                else:
                    assert (d-r) % 2 == 0 and (not x or (x % 2 and u))
                if x:
                    assert not l or col.left[j]
                    expected = 1-l+x*u
                elif r > -6:
                    expected = max(0, cols[r-1].pile[t]-1)
                else:
                    continue
                if y != expected:
                    faults.add((r, t, y, expected))
            if r < 4:
                assert col.right == cols[r+1].support()
                assert col.outgoing() == cols[r+1].prefix
                assert col.support() == cols[r+1].left
        assert faults == ({(0, t, 5, 1) for t in bad} |
                          {(1, t, 7, 11) for t in bad})
        for j, (x, y) in enumerate(pair):
            g = j*LENGTH+13
            t = g+12
            b = sum(cols[0].left[g:t+1])
            q = cols[1].pile[t+1]
            gamma = t-g
            while not all(cols[0].right[t-gamma:t]):
                gamma -= 1
            assert (b-1+q-gamma)*y == 4*x*y


def encode(v, clauses):
    """Signed literals are numbered from one. Return both compressed controls."""
    w = Words()
    one, zero = w.letter(1), w.letter(0)

    def power(base, n):
        result = 0
        while n:
            if n & 1:
                result = w.join(result, base)
            n //= 2
            if n:
                base = w.join(base, base)
        return result

    weights = [[0, 0] for _ in range(v)]
    target = 0
    for j, clause in enumerate(clauses):
        assert 1 <= len(clause) <= 3
        target += 4*8**j
        for literal in clause:
            assert 1 <= abs(literal) <= v
            weights[abs(literal)-1][literal > 0] += 8**j
        weights.extend(((0, 8**j), (0, 2*8**j)))

    p = 2*target+1
    left = right = 0
    z = one
    for j, (a, c) in enumerate(weights):
        b = p*(1 << j)+c
        gap = b+left-a-right-1
        assert gap >= 0
        z = w.join(z, w.join(power(zero, gap), z))
        left, right = a+left, b+right
    count = 1 << len(weights)
    z = w.join(power(zero, left), w.join(z, power(zero, p*count-right-1)))
    reverse = [0]
    for i in range(1, len(w.size)):
        if w.children[i]:
            a, b = w.children[i]
            reverse.append(w.join(reverse[b], reverse[a]))
        else:
            reverse.append(i)
    x = w.join(z, reverse[z])
    pad = power(zero, target)
    y = power(w.join(pad, w.join(one, pad)), 2*count)
    assert w.size[x] == w.size[y] == 2*p*count
    return w, x, y, p


def check_formulas():
    clauses = [(1,), (-1,), (2,), (-2,), (1, -2, 1), (-1, 2), (1, 2, -2)]
    for formula in product(clauses, repeat=3):
        w, x, y, p = encode(2, formula)
        hits = []
        for i in range(w.size[x]//(2*p)):
            j = i*p+p//2
            mirror = w.size[x]-j-1
            assert w.at(y, j) == w.at(y, mirror) == 1
            assert w.at(x, j) == w.at(x, mirror)
            if w.at(x, j):
                hits.append(i % 4)
        truth = [i for i in range(4) if all(
            any(((i >> (abs(lit)-1)) & 1) == (lit > 0) for lit in clause)
            for clause in formula)]
        assert sorted(hits) == truth


if __name__ == '__main__':
    check_joins()
    check_formulas()
    w, x, y, p = encode(12, [(i,) for i in range(1, 13)])
    assert w.at(x, w.size[x]//2-p//2-1) == 1
    print('16 joins and 343 formulas passed')
    print('Example control length', w.size[x], 'with', len(w.size)-1, 'rules')
