"""Driven ordinary sweeps in register coordinates.

A command block Q(k) consists of k increments before sweeping, then
a plain sweep, then extracting the head before sweeping. At each block
boundary the head is zero. Routines take x with that zero omitted.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def _check(k):
    if type(k) is not int or k <= 0:
        raise ValueError('positive block label required')


def _drop(x):
    return sweep(x[1:])


def literal(x, k):
    """Reference command block. Return new x and pull."""
    _check(k)
    y = (0,)+tuple(x)
    for _ in range(k):
        y = sweep((1+y[0],)+y[1:])
    y = sweep(y)
    return _drop(y), y[0]


def pushes(x, k):
    """k pushes on (0,x) with cost bounded independently of k."""
    if type(k) is not int or k < 0:
        raise ValueError('nonnegative number of pushes required')
    prefix = []
    x = tuple(x)
    while k and x:
        prefix.append(1+x[0])
        x = _drop(x)
        k -= 1
    return tuple(prefix)+(k,)+x


@dataclass(frozen=True)
class Register:
    positive: tuple
    residual: tuple

    @classmethod
    def encode(cls, x):
        """Stop the triangular change of coordinates at the first zero."""
        row = tuple(x)
        values = []
        while row and row[0]:
            values.append(row[0])
            row = _drop(row)
        return cls(tuple(values), row)

    def decode(self):
        x = self.residual
        for a in reversed(self.positive):
            x = (a,)+inverse_sweep(x)
        return x

    def step(self, k):
        """One Q(k) in register coordinates, returning new register and pull."""
        _check(k)
        u = self.residual
        if not u:
            c = k
        else:
            v = pushes(_drop(u), k-1)
            c = 1+v[0]
            u = (0,)+sweep(_drop(v))
        stream = self.positive+(c,)
        return Register(stream[1:], u), stream[0]


def _power(x, t, costs):
    """Ordinary power by actual cycle discovery. Charge all swept rows."""
    y = x
    work = 0
    if len(x) >= 2:
        for i in range(1, t+1):
            y = sweep(y)
            work += 1
            if y == x:
                for _ in range(t % i):
                    y = sweep(y)
                    work += 1
                break
    costs.append((len(x), sum(x), t, work))
    return y


def batch(x, word, repeats=1):
    """Power of a nonempty explicit word over 1 and 2, starting at (0,x).

    Return the final x, total pulls, and ordinary power calls as
    (width, mass, exponent, sweeps actually performed). Separate from
    those calls, setup and decoding cost O(len(x)**2 + len(word)).
    """
    word = tuple(word)
    x = tuple(x)
    if type(repeats) is not int or repeats < 0:
        raise ValueError('a nonnegative repeat count is required')
    if not word or any(k not in (1, 2) for k in word):
        raise ValueError('use a nonempty word with labels 1 and 2')
    if not repeats:
        return x, 0, []
    reg = Register.encode(x)
    u = reg.residual
    h = len(reg.positive)
    count = len(word)*repeats
    mass = sum(word)*repeats
    first = word.index(2) if 2 in word else count
    bonus = 0
    costs = []
    if len(u) >= 2:
        z = _power(u[1:], 3*first, costs)
        if first == count:
            u = (0,)+z
        else:
            a = sweep(z)
            bonus = a[0]
            after = mass+2*count-3*first-4
            u = (0, 0)+_power(a[1:], 3+after, costs)
    tail = reg.positive[count:]+tuple(
        word[i % len(word)]+bonus*(i == first)
        for i in range(max(0, count-h), count)
    )
    y = Register(tail, u).decode()
    return y, mass+sum(x)-sum(y), costs


def decode_zero_end(positive):
    """Linear-time decoding of a positive register with residual (0,)."""
    values = tuple(positive)
    if any(type(k) is not int or k <= 0 for k in values):
        raise ValueError('positive register required')
    i = 0
    j = len(values)
    out = []
    while i < j:
        c = values[j-1]
        r = j-i
        out.append(values[i])
        if r == 1:
            break
        if r <= c+1:
            out.extend(1+a for a in values[i+1:j-1])
            return tuple(out)+(1, c-r+1)
        out.extend(1+a for a in values[i+1:i+c+1])
        out.append(0)
        i += c+1
        j -= 1
    return tuple(out)+(0,)
