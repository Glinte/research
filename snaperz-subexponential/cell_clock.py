"""One-cell waiting-time and parity witnesses for the inverse sweep."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep


@dataclass(frozen=True)
class Query:
    x: tuple
    site: int
    stride: int
    value: int
    limit: int

    def hits(self):
        """Read the actual orbit at the specified sample times."""
        x = self.x
        for t in range(1, self.limit+1):
            for _ in range(self.stride):
                x = inverse_sweep(x)
            if x[self.site] == self.value:
                yield t


def witness(a, b, native=False, delay=2, padding=0):
    """The two sides of the physical cut depend on a and b separately."""
    a, b = tuple(a), tuple(b)
    if not a or len(a) != len(b) or any(
            type(x) is not int or x not in (0, 1) for x in a+b):
        raise ValueError("two nonempty binary words of equal length required")
    if type(delay) is not int or delay not in (2, 3):
        raise ValueError("the final delay is two or three samples")
    scale = 2 if native else 1
    if type(padding) is not int or padding < 0 or padding % scale:
        raise ValueError("invalid width increment")
    r = len(a)
    stride = 2*scale
    horizon = stride*(2*r+3)
    # Dense interval, with only the designated holes.
    center = horizon+scale-1
    c = 1+scale
    row = [c]*(center+horizon+1)
    for j, bit in enumerate(a, 1):
        row[center-j] += scale*(1-bit)
    row[0] += scale*sum(a)
    times = [2*j*stride+scale*(1-bit) for j, bit in enumerate(b, 1)]
    times.append((2*r+delay)*stride)
    for t in times:
        row[center+t-1] = 0
        row[center+t] -= 1
    head = (16+scale+padding,)+(0,)*16
    x = head+tuple(row)
    x += (0,)*(sum(x)-len(x))
    return Query(x, len(head)+center, stride, scale, 2*r+delay)
