"""One increasing-position sweep for both ordinary and paired counting."""


def words(m, k):
    """Weakly increasing w of length m with 0 <= w[j] <= k*j."""
    if m == 1:
        yield (0,)
        return
    for w in words(m-1, k):
        for r in range(w[-1], k*(m-1)+1):
            yield w+(r,)


def sweep(w, k):
    y = [0]
    for j in range(1, len(w)):
        d = w[j]-w[j-1]
        if d > k:
            y.append(w[j])
        elif d == k or (j+1 < len(w) and w[j+1] == w[j]):
            y.append(y[-1])
        else:
            y.append(w[j]+1)
    return tuple(y)


def inverse(y, k):
    """Recover the input run by run."""
    w = [0]
    a, m = 0, len(y)
    for c in range(1, m+1):
        if c < m and y[c] == y[c-1]:
            continue
        z = k*m if c == m else y[c]-(y[c] <= w[a]+k*(c-a))
        w.extend(min(w[a]+k*(j-a), z) for j in range(a+1, c))
        if c < m:
            w.append(z)
        a = c
    return tuple(w)


def pulses(w, k):
    """Take particle j at time -j, and add j."""
    x = []
    for j in range(len(w)):
        x.append(w[j]+j)
        w = inverse(w, k)
    return tuple(x)


def count(n, paired=True):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    k = 2 if paired and n % 2 == 0 else 1
    m = n//k
    w = root = (0,)*m
    ticks = e = 0
    while True:
        ticks += 1
        e ^= w[-1] == k*(m-1)
        w = sweep(w, k)
        if w == root:
            break
    p = k*ticks
    return dict(period=p, epsilon=e, pulses=p*(1+e)-n+1)
