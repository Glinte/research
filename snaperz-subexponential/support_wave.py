"""Sharp observability from supports and a period-(3n-8) ambiguity wave."""


def horizon(n):
    """Minimum frame count separating all Catalan rows of width n."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    return (0, 1, 1, 2, 3, 5)[n] if n < 6 else 2*n-6


def background(n, t, j):
    """A fixed three-phase word of mass n-1 (for n >= 6)."""
    if j < 2:
        return ((1, 2), (2, 2), (3, 0))[t % 3][j]
    if j < n-3:
        return (j+t) % 3
    return int(j == n-3 and (j+t) % 3 != 0)


def site(n, t, j):
    """Site j of I^t x, in bit work polynomial in log n and log(2+abs(t))."""
    if not all(type(v) is int for v in (n, t, j)) or n < 6 or not 0 <= j < n:
        raise ValueError("need width >= 6, integer time and a valid site")
    p = 3*n-8
    t %= p
    if t <= 2*n-8:
        return background(n, t, j)+(j == t//2+1)
    if t == 2*n-7:
        return background(n, t, j)+(j == n-2)
    if t < p-3:
        return background(n, t-(j >= p-1-t), j)
    return background(n, t-1, j)+(j == 0)


def row(n, t):
    return tuple(site(n, t, j) for j in range(n))


def pair(n):
    """States with exactly horizon(n)-1 common inverse support frames."""
    if horizon(n) == 1:
        raise ValueError("one frame already suffices")
    if n == 3:
        return (1, 2, 0), (2, 1, 0)
    if n == 4:
        return (1, 2, 1, 0), (2, 1, 1, 0)
    if n == 5:
        return (1, 3, 0, 1, 0), (2, 2, 0, 1, 0)
    return row(n, 0), row(n, -3)
