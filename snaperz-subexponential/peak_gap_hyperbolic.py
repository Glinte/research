"""Finite certificate and binary jumps around the hyperbolic width-nine family."""

from peak_gap_shear import Odd

BASE = 4000
CORE_STEPS = 868


def code(L, a=0, b=0):
    """Shifted K=4 residual word."""
    return (2*L+113+40*a, L+11+40*b, 45, 6, 2*L+39-40*(a+b))


def ordinary(L, a=0, b=0):
    return (2*L+106+40*a, 0, 0, 0, 0, 2*L+35-40*(a+b), 6, 45, L+5+40*b)


def near(L, a, b):
    return L >= BASE and L % 40 == 0 and 1000*max(abs(a), abs(b)) <= L


def weights(L, a=0, b=0, count=1):
    """a,b are perturbation sums over count successive passages."""
    period = 17*L**2+13551*L//10+26820
    clock = count*period-(185*L+8033)*a-(200*L+8730)*b
    updates = count*(68*L//5+494)-148*a-160*b
    ones = count*(37*L//2+675)-215*a-230*b
    return (clock, updates, 0, ones, 0)


def _fib(n):
    if n == 0:
        return 0, 1
    a, b = _fib(n//2)
    u, v = a*(2*b-a), a*a+b*b
    return (v, u+v) if n % 2 else (u, v)


def perturb(a, b, count):
    if count < 0:
        raise ValueError("negative count")
    if a == b == 0:
        return 0, 0
    f, g = _fib(2*count)
    sign = (-1)**count
    return sign*((g-f)*a+f*b), sign*(f*a+g*b)


def jump(L, a, b, count):
    """Return the two new perturbations and weights, requiring all source guards."""
    if not near(L, a, b) or count < 0:
        raise ValueError("invalid input")
    if count and (a or b):
        if (count > 4*L.bit_length()+2
                or not near(L, *perturb(a, b, count-1))):
            raise ValueError("passage leaves certified source range")
    c, d = perturb(a, b, count)
    h = (3*(a-c)-(b-d))//5
    k = (2*(b-d)-(a-c))//5
    return (c, d), weights(L, h, k, count)


def _above(values, level):
    """Prove an affine row is >= level on the entire parameter region."""
    v, w, u, t = values[:4]
    cost = abs(u-v)+abs(t-v)
    if 1000*(v-level) < BASE*cost or 1000*(w-v) < 40*cost:
        raise AssertionError(("insufficient guard", values, level))


def certify():
    """Prove the affine return, quadratic duration and terminal counts."""
    f = Odd(5, 7, 5)
    params = [(BASE, 0, 0), (BASE+40, 0, 0), (BASE, 1, 0), (BASE, 0, 1),
              (BASE+80, 0, 0), (BASE+40, 1, 0), (BASE+40, 0, 1)]
    rows = [code(*p) for p in params]
    totals = [(0,)*5]*len(rows)
    for i in range(CORE_STEPS+1):
        small = f.small(rows[0])
        if len(small) != 2:
            raise AssertionError("left core")
        for j, values in enumerate(zip(*rows)):
            if j in small:
                if len(set(values)) != 1:
                    raise AssertionError("small symbol changed")
            else:
                _above(values, f.high)
                if len({v % 40 for v in values}) != 1:
                    raise AssertionError("residue changed")
        if i == CORE_STEPS:
            break
        if f.simultaneous(rows[0]):
            if i not in (0, 298) or rows[0][2:4] != ((45, 6) if i == 0 else (48, 6)):
                raise AssertionError("unexpected simultaneous transfer")
            _above([x[4]-x[1] for x in rows], 40)
            if i == 298:
                for param, x in zip(params, rows):
                    u, v, _, _, w = code(*param)
                    if x != (v+75, w-v-20, 48, 6, u+v-58):
                        raise AssertionError("intermediate map mismatch")
        elif i in (0, 298):
            raise AssertionError("missing simultaneous transfer")
        for j, x in enumerate(rows):
            r = f.first(x)
            rows[j] = r.target
            totals[j] = tuple(u+v for u, v in zip(totals[j], r.weights))
    for (L, a, b), y, z in zip(params, rows, totals):
        if y != code(L, -a-b, -a-2*b):
            raise AssertionError("affine output mismatch")
        if z != weights(L, a, b):
            raise AssertionError("weights mismatch")
    return len(params)*CORE_STEPS


def certify_small():
    """Direct C2 returns for axis points below the affine guard."""
    f = Odd(5, 7, 5)
    queries = 0
    for L in range(40, BASE, 40):
        x = start = code(L)
        total = (0,)*5
        while total[0] < weights(L)[0]:
            r = f.first(x)
            x = r.target
            total = tuple(a+b for a, b in zip(total, r.weights))
            queries += 1
            if x == start:
                break
        if x != start or total != weights(L):
            raise AssertionError(("small axis point", L))
    return queries


if __name__ == "__main__":
    print("verified core returns", certify())
    print("verified small axis returns", certify_small())
