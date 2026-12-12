"""Find modular clocks with position-dependent deterministic transitions.

No sweep through a full orbit is used. A missing certificate is a result
about the requested live width only. See residue-program.md.
"""

from collections import defaultdict
from dataclasses import dataclass
from math import gcd

from snaperz import catalan_number


# N, U, R, S. R and S have lag one, terminal outputs 0 and 1.
_RULE = ((('0', 0), ('1', 1)), (('', 2), ('', 3)),
         (('00', 0), ('1', 2)), (('01', 1), ('1', 3)))
_FREE, _ROOT, _ONES, _ZEROS = 0, 1, 2, 3


def _simple(kind):
    # The direction of a first mismatch determines the packed-word guard.
    return ((0, 0), kind, (_ZEROS, _ONES), (_ZEROS, _FREE))


_BEFORE = _simple((_ZEROS, _ROOT))
_FIRST = _simple((_ROOT, _ONES))
_AFTER = _simple((_ROOT, _FREE))


def guards(n, guard):
    """Compile the words on which the clock may jump.

    The root always gets its own state 1, and 0 means no suffix is
    exceptional. Every layer is indexed by the preceding layer's states.
    """
    if type(n) is not int or n < 2:
        raise ValueError('width at least two required')
    if guard == 'root':
        return (_simple((_FREE, _ROOT)),)*n + (_AFTER,)*(n-1)
    if guard == 'packed':
        return (_BEFORE,)*n + (_FIRST,) + (_AFTER,)*(n-2)
    length = 2*n-1
    root = '1'*n+'0'*(n-1)
    if guard == 'walls':
        # The extra input patterns are 1*0*, 1(01)*00 0*, and 11 1*(01)*.
        # After the first two bits the only dependence on n is in the
        # row reading the exact root prefix, and in finalization.
        # Rows 2..8 are zeros, leading ones (>=2), alternating after
        # one leading one (last 0,1), first zero after >=2 leading ones,
        # alternating after >=2 leading ones (last 1,0).
        fixed = ((2, 0), (6, 3), (2, 5), (4, 0), (2, 7), (8, 0), (0, 7))
        root_rows = [(2, 1), (4, 1)] + [(6, 1)]*(n-2) + [(1, 3), (1, 7)]
        root_rows = (root_rows[:length] + [(1, 0)]*length)[:length]
        steps = [((0, 0), r) + fixed for r in root_rows]
        steps[-1] = tuple(tuple(0 if s in (4, 5, 8) else s for s in row)
                          for row in steps[-1])
        return tuple(steps)
    if not isinstance(guard, tuple):
        raise ValueError('expected root, packed, walls or a tuple of foreign words')
    words = guard
    nodes = {root: _ROOT}
    for w in words:
        if len(w) != length or set(w)-set('01') or w.count('1') == n:
            raise ValueError('extra exceptions must have the right length and foreign mass')
        nodes[w] = 2
    # Merge identical remaining suffix tests. The zero state is implicit.
    layers = []
    for i in range(length-1, -1, -1):
        def pair(u):
            return nodes.get(u+'0', 0), nodes.get(u+'1', 0)
        types = {(0, 0): 0, pair(root[:i]): _ROOT}
        prev = {}
        for u in nodes:
            key = pair(u[:-1])
            prev[u[:-1]] = types.setdefault(key, len(types))
        nodes = prev
        layers.append(tuple(types))
    return tuple(reversed(layers))


def _step(table, s, bit):
    return table[2*s-2+bit] if s else (0, 0)


def _extend(row, bit, guard, m, prev, table, final):
    mark, q, a, b, d = row
    mark = guard[mark][bit]
    output, r = _RULE[q][bit]
    a, f = _step(table, a, bit)
    if final and r >= 2:
        output += str(r & 1)
    d += f
    for j, letter in enumerate(output):
        layer = prev if q >= 2 and not j else table
        b, f = _step(layer, b, int(letter))
        d -= f
    return mark, r, a, b, d % m


@dataclass(frozen=True)
class Program:
    """Each layer is a tuple of (destination, weight) pairs in source,bit order."""

    n: int
    modulus: int
    terminal: bool
    guard: object
    layers: tuple

    def value(self, word):
        if len(word) != 2*self.n-1 or set(word)-set('01'):
            raise ValueError('bad input word')
        s, total = 1, 0
        for table, x in zip(self.layers, word):
            s, w = _step(table, s, int(x))
            if not s:
                return None
            total += w
        return total % self.modulus

    def verify(self):
        """Unreduced local check over all words. Return the proved residue."""
        n, m = self.n, self.modulus
        if n < 2 or m < 2 or len(self.layers) != 2*n-1:
            raise ValueError('invalid program parameters')
        rows, prev, width = {_INITIAL}, (), 1
        answer = None
        steps = guards(n, self.guard)
        for i, t in enumerate(self.layers):
            if len(t) != 2*width or any(v < 0 or not 0 <= f < m for v, f in t):
                raise ValueError('invalid table')
            width = max(v for v, _ in t)
            final = i == 2*n-2
            nxt = set()
            for row in rows:
                for x in range(2):
                    z = _extend(row, x, steps[i], m, prev, t, final)
                    if not final:
                        nxt.add(z)
                        continue
                    mark, _, a, b, d = z
                    if bool(a) != bool(b):
                        raise ValueError('domain not invariant')
                    if mark == _ROOT:
                        if not a:
                            raise ValueError('root rejected')
                        answer = (d + (x if self.terminal else 1)) % m
                    elif a and mark == _FREE and (d+(x if self.terminal else 1)) % m:
                        raise ValueError('clock identity failed')
            rows, prev = nxt, t
        return answer


_INITIAL = (_ROOT, 0, 1, 1, 0)


def _tables(size, cap, m):
    """First incoming weight zero. Distinct suffix functions up to translation."""
    # A repeated row of children with the same relative weights can be merged.
    def visit(t, used, pairs):
        if len(t) == 2*size:
            yield used, t
            return
        if not len(t) % 2:
            for new_size, entry in choices(used):
                yield from visit(t+(entry,), new_size, pairs)
        else:
            a, f = t[-1]
            for new_size, (b, g) in choices(used):
                if not a and not b:
                    continue
                code = (a, b, (f-g) % m if a and b else 0)
                if code not in pairs:
                    yield from visit(t+((b, g),), new_size, pairs | {code})

    def choices(used):
        yield used, (0, 0)
        for r in range(1, used+1):
            for f in range(m):
                yield used, (r, f)
        if used < cap:
            yield used+1, (used+1, 0)

    yield from visit((), 0, set())


def _forest(edges, m):
    """Canonical spanning stars, plus one conflicting constraint if needed."""
    # Vertices a>=0 on the input side, ~b<0 on the output side.
    graph = defaultdict(list)
    for a, b, f in edges:
        graph[a].append((~b, f))
        graph[~b].append((a, -f))
    weights = {}
    for start in sorted(a for a in graph if a >= 0):
        if start in weights:
            continue
        queue = [start]
        weights[start] = 0
        conflict = False
        for a in queue:
            for b, f in graph[a]:
                w = (weights[a]+f) % m
                if b not in weights:
                    weights[b] = w
                    queue.append(b)
                elif weights[b] != w:
                    conflict = True
        b0 = max(b for b in queue if b < 0)
        for v in queue:
            if v < 0:
                yield start, ~v, 0 if conflict else weights[v]
            elif v != start:
                yield v, ~b0, 0 if conflict else (weights[b0]-weights[v]) % m
        if conflict:
            yield start, ~b0, 1


def _advance(rows, prev, table, guard, m, terminal, final):
    forward, backward, partial = {}, set(), defaultdict(set)
    out = []
    for row in rows:
        for x in range(2):
            z = _extend(row, x, guard, m, prev, table, final)
            mark, q, a, b, d = z
            if mark == _ROOT:
                if not a or not b:
                    return None
                out.append(z)
            elif not b:
                if a:
                    return None
            elif final:
                if not a or (mark == _FREE and (d+(x if terminal else 1)) % m):
                    return None
            elif not a and q < 2:
                return None
            elif mark == _FREE:
                if not a:
                    d = 0
                if (q, b) in forward:
                    if forward[q, b] != (a, d):
                        return None
                    continue
                if q < 2 and (q, a) in backward:
                    return None
                forward[q, b] = a, d
                backward.add((q, a))
                out.append((mark, q, a, b, d))
            else:
                partial[mark, q].add((a, b, d if a else 0))
    if final:
        ((_, _, _, _, d),) = out
        return (d+(0 if terminal else 1)) % m
    for (mark, q), edges in partial.items():
        if len(edges) > 1:
            edges = _forest(edges, m)
        out.extend((mark, q, a, b, d) for a, b, d in edges)
    return tuple(sorted(out))


def search(n, modulus, width, *, terminal=False, guard='walls', ledger=None):
    """Return a certified (residue, program), or None if no such program exists."""
    if any(type(x) is not int or x < 1 for x in (n, modulus, width)) or min(n, modulus) < 2:
        raise ValueError('n and modulus at least two, width positive')
    if ledger is None:
        ledger = {}
    ledger.update(attempts=0, sizes=[1])
    tables = {}
    states = {(1, (), (_INITIAL,)): ()}
    for i, layer in enumerate(guards(n, guard)):
        nxt = {}
        final = i == 2*n-2
        for (d, prev, rows), program in states.items():
            cap = 1 if final else min(width, 2*d)
            if (d, cap) not in tables:
                tables[d, cap] = tuple(_tables(d, cap, modulus))
            for e, t in tables[d, cap]:
                ledger['attempts'] += 1
                r = _advance(rows, prev, t, layer, modulus, terminal, final)
                if r is None:
                    continue
                if final:
                    witness = Program(n, modulus, terminal, guard, program+(t,))
                    assert witness.verify() == r
                    return r, witness
                needed = t if any(q >= 2 for _, q, *_ in r) else ()
                nxt.setdefault((e, needed, r), program+(t,))
        states = nxt
        ledger['sizes'].append(len(states))
        if not states:
            break
    return None


def count(n, width, *, guard='walls'):
    """Combine successful clock residues and a terminal parity certificate."""
    if type(n) is not int or n < 1 or type(width) is not int or width < 1:
        raise ValueError('positive n and width required')
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    bound = catalan_number(n)
    v = search(n, 2, width, terminal=True, guard=guard)
    if v is None:
        return None
    residue, common = 0, 1
    for m in range(2, 2*n+2):
        factor = m // gcd(common, m)
        if factor == 1:
            continue
        ans = search(n, m, width, guard=guard)
        if ans is None:
            continue
        multiple = ((ans[0]-residue) // (m//factor)) * pow(common // (m//factor), -1, factor)
        residue += common*(multiple % factor)
        common *= factor
        if common > bound:
            assert 0 < residue <= bound
            return dict(period=residue, epsilon=v[0], pulses=(1+v[0])*residue-n+1)
    return None


def two_state_check():
    """Finite subset calculation for both parity clocks at all n>=4."""
    from functools import lru_cache

    a, b, c, _, _, d, e, f, last = guards(5, 'walls')
    options = {k: tuple(_tables(k, 2, 2)) for k in (1, 2)}
    endings = {k: tuple(_tables(k, 1, 2)) for k in (1, 2)}

    @lru_cache(None)
    def step(state, layer):
        k, prev, rows = state
        out = set()
        for size, t in options[k]:
            z = _advance(rows, prev, t, layer, 2, False, False)
            if z is not None:
                keep = t if any(q >= 2 for _, q, *_ in z) else ()
                out.add((size, keep, z))
        return out

    def go(states, layer):
        return frozenset().union(*(step(s, layer) for s in states))

    def orbit(states, layer):
        seen, order = {}, []
        while states not in seen:
            seen[states] = len(order)
            order.append(states)
            states = go(states, layer)
        return order, seen[states]

    first = frozenset({(1, (), (_INITIAL,))})
    cuts, start = orbit(go(go(go(go(first, a), b), c), c), c)
    tails = []
    for cut in cuts:
        ends, k = orbit(go(go(cut, d), e), f)
        tails.append((k, len(ends)-k, tuple(map(len, ends))))
        for end in ends:
            for size, prev, rows in end:
                for _, t in endings[size]:
                    for terminal in (False, True):
                        assert _advance(rows, prev, t, last, 2, terminal, True) is None
    return (start, len(cuts)-start, tuple(map(len, cuts))), tuple(tails)


if __name__ == '__main__':
    print(two_state_check())
