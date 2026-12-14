"""Exact diagonal cover counts from shorter terminal return distributions."""

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number, states


def tails(width, horizon):
    """Count terminal phases whose first return is later than h, all 0<=h<=H."""
    exact = [0]*(horizon+1)
    for x in states(width-1):
        row = x+(1,)
        h = 0
        while h < horizon:
            row = inverse_sweep(row)
            if row[-1]:
                break
            h += 1
        exact[h] += 1
    for h in range(horizon-1, -1, -1):
        exact[h] += exact[h+1]
    return exact


def differences(degree, horizon):
    """Rows k and columns h of [t^k](D_(h-1)-D_h)."""
    table = [[0]*(horizon+1)]
    for k in range(1, degree+1):
        row = tails(k, horizon)
        for j in range(1, k):
            count = catalan_number(k-j)
            for h in range(horizon+1):
                row[h] -= count*table[j][h]
        table.append(row)
    return table


def denominators(degree, horizon):
    """Truncated D_h by ascending degree, indexed first by h."""
    data = differences(min(degree, horizon+1), horizon)
    previous = [1]+[0]*degree
    result = []
    for h in range(horizon+1):
        row = previous.copy()
        for k in range(1, min(degree, h+1)+1):
            row[k] -= data[k][h]
        result.append(row)
        previous = row
    return result


def diagonal(limit, allowance=1):
    """K_{m,u} for m=0,...,limit, u=allowance."""
    if type(limit) is not int or limit < 0 or type(allowance) is not int or allowance < 1:
        raise ValueError("nonnegative limit and positive allowance required")
    degree = min(limit, (limit+allowance)//2)
    d = denominators(degree, limit+allowance-1)
    result = [1]
    for m in range(1, limit+1):
        result.append(-sum(result[j]*d[j+allowance-1][m-j]
                           for j in range(max(0, m-degree), m)))
    return result
