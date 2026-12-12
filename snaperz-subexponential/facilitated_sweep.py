"""The binary Fredkin sweep, particle orders, and the idle-layer clock."""

from controlled_peak import positions


def dyck(x):
    positions(x)
    return "".join("1"*a + "0" for a in x)


def fredkin_sweep(word):
    """Use every successive position as a control, from left to right."""
    w = list(word)
    for i in range(len(w)-2):
        if w[i] == "1":
            w[i+1], w[i+2] = w[i+2], w[i+1]
    return "".join(w)


def turn(word):
    """Swap bits two and three if bit one is set, then rotate left."""
    if len(word) < 3:
        raise ValueError("the tape needs at least three bits")
    a, b, c = word[:3]
    return (c+b if a == "1" else b+c) + word[3:] + a


def gaps(x):
    p = positions(x) + (len(x),)
    return tuple(b-a for a, b in zip(p, p[1:]))


def toggle(z, i):
    """Update an adjacent gap pair in place. Return whether it changed."""
    a = z[i]
    if a == 1:
        z[i] = 0
        z[i+1] += 1
    elif a == 0 and z[i+1]:
        z[i] = 1
        z[i+1] -= 1
    else:
        return False
    return True


def scheduled(z, order):
    z = list(z)
    for i in order:
        toggle(z, i)
    return tuple(z)


def offsets(n, order):
    """Particle j in this order reads ordinary time t+offsets[j]."""
    order = tuple(order)
    if n < 1 or sorted(order) != list(range(n-1)):
        raise ValueError("expected an order of all n-1 gates")
    index = [0]*(n-1)
    for i, gate in enumerate(order):
        index[gate] = i
    result = [0]*n
    for j in range(n-2, 0, -1):
        result[j] = result[j+1] + (index[j-1] > index[j])
    return tuple(result)


def layers(n):
    """Disjoint pairs in each layer. The first includes the last gap."""
    return range(n % 2, n-1, 2), range(1-n % 2, n-1, 2)


def idle_count(n):
    """Use the first unchanged layer for both the period and midpoint."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive width")
    z = [0]*(n-1) + [n]
    schedule = layers(n)
    t = 0
    while True:
        changed = False
        for i in schedule[t % 2]:
            changed |= toggle(z, i)
        t += 1
        if not changed:
            epsilon = int(t % 2 == 0 and z[-1] == 1)
            return dict(period=t, epsilon=epsilon, pulses=(1+epsilon)*t-n+1)
