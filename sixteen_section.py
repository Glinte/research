"""Exact first return to an all-ones 16-cell prefix.

The finite prefix certificate proves a formula for every nonempty Catalan
tail, not just the observed length-69 orbit. Evaluation still performs
435 + 31 + c tail sweeps; this is not a fast-forwarding algorithm.
"""

from snaperz import sweep


def is_catalan(x):
    total = 0
    for i, a in enumerate(x, 1):
        if type(a) is not int or a < 0:
            return False
        total += a
        if total < i:
            return False
    return bool(x) and total == len(x)


def advance(x, steps):
    for _ in range(steps):
        x = sweep(x)
    return x


def _could_be_ones(a):
    """Whether an affine vector (k*c+b) equals E_16 for some integer c>=1."""
    required = None
    for k, b in a:
        if k == 0:
            if b != 1:
                return False
        else:
            if (1 - b) % k:
                return False
            c = (1 - b) // k
            if c < 1 or (required is not None and required != c):
                return False
            required = c
    return True


def certify_prefix_identity():
    """Check the finite integer/affine proof of the universal prefix response.

    No tail, target length, or canonical long orbit is used here. Every
    branch in the affine part is justified for the entire half-line c>=1.
    """
    unit = (1,) * 16
    prefix = unit
    checkpoints = 0
    for t in range(1, 436):
        prefix = sweep(prefix)
        if prefix[-1] != 0 or prefix == unit:
            raise AssertionError(("autonomous-prefix", t, prefix))
        checkpoints += prefix[0] == 1
    export = sweep(prefix)
    if export[-1] != 1:
        raise AssertionError("the first active boundary is not a reset")

    # The reset absorbs c from the first tail coordinate.
    a = [(0, value) for value in export]
    a[-1] = (1, 1)
    trace = [a[:]]
    boundary = []
    if _could_be_ones(a):
        raise AssertionError("premature return after the initial reset")
    for t in range(1, 31):
        for i in range(15):
            k, b = a[i]
            if (k, b) == (0, 0):
                continue
            if (k, b) == (0, 1):
                right_k, right_b = a[i + 1]
                a[i], a[i + 1] = (right_k, right_b + 1), (0, 0)
            elif k >= 0 and k + b >= 2:
                a[i] = (k, b - 1)
                right_k, right_b = a[i + 1]
                a[i + 1] = (right_k, right_b + 1)
            else:
                raise AssertionError(("parameter-dependent branch", t, i, a[i]))
        # The tail's first coordinate stays zero. A zero gate or reset
        # against zero leaves both sides of this boundary unchanged.
        if a[-1] not in ((0, 0), (0, 1)):
            raise AssertionError(("unexpected boundary", t, a[-1]))
        boundary.append(a[-1][1])
        if _could_be_ones(a):
            raise AssertionError(("premature affine return", t))
        trace.append(a[:])
    expected = [(1, 1)] + [(0, 1)] * 15
    if a != expected:
        raise AssertionError("incorrect affine endpoint")
    for row in trace:
        k, b = row[0]
        if k:
            if k < 0 or k + b < 2:
                raise AssertionError("parameter-dependent checkpoint count")
        else:
            checkpoints += b == 1
    checkpoints += 1  # Only the last of the c drain sweeps is a checkpoint.
    if checkpoints != 112:
        raise AssertionError("incorrect outer checkpoint count")
    return {"isolated_sweeps": 435, "response_sweeps": 31,
            "checkpoints": checkpoints,
            "first_export": export, "response_boundary": boundary,
            "affine_trace": trace}


def return16(tail):
    """Return (new tail, first-return weight) from E_16 || tail."""
    tail = tuple(tail)
    if not is_catalan(tail):
        raise ValueError("a nonempty Catalan tail is required")
    after = advance(tail, 435)
    c, rest = after[0], after[1:]
    out = (0,) + advance(rest, 31)
    for _ in range(c):
        out = sweep((out[0] + 1,) + out[1:])
    return out, 466 + c
