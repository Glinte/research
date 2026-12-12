"""The Snaperz sweep on 231-avoiding permutations and on Coxeter words."""

from depth_layers import depths, state
from snaperz import sweep


def permutation(x):
    """Output the zero-based permutation with inversion sequence depths(x)."""
    stack = []
    p = []
    for value, count in enumerate(x):
        for _ in range(count):
            stack.append(len(p))
            p.append(None)
        p[stack.pop()] = value
    return tuple(p)


def inverse(p):
    """Return a Catalan tuple. Reject if a stack fails to sort it."""
    if not p or sorted(p) != list(range(len(p))):
        raise ValueError("expected a permutation of 0 through n-1")
    stack = []
    d = []
    for i, a in enumerate(p):
        d.append(len(stack))
        stack.append(a)
        while stack and stack[-1] == i+1-len(stack):
            stack.pop()
    if stack:
        raise ValueError("the permutation contains a 231 pattern")
    return state(tuple(d))


def avoids(p):
    """Direct pattern check, for test inputs of small width."""
    return not any(b < x < a for j, (a, b) in enumerate(zip(p, p[1:]))
                   for x in p[:j])


def swap(p, i):
    """Try adjacent positions i and i+1, on a promised avoider."""
    a, b = p[i:i+2]
    allowed = (not any(a < x < b for x in p[:i]) if a < b else
               not any(x < b for x in p[i+2:]))
    return p[:i]+(b, a)+p[i+2:] if allowed else p


def scan(p, start=0):
    """Scan all adjacent pairs from the specified zero-based position."""
    for i in range(start, len(p)-1):
        p = swap(p, i)
    return p


def first(x):
    """Split at the first prime and return its interior and the rest."""
    if not x:
        raise ValueError("expected a nonempty Catalan word")
    total = 0
    for i, a in enumerate(x, 1):
        total += a
        if total == i:
            inner = (x[0]-1,)+x[1:i-1] if i > 1 else ()
            return inner, x[i:]
    raise ValueError("unbalanced word")


def separated(x):
    """Omit rank gate H_1. Every remaining operation has smaller width."""
    from prime_slices import prime

    a, b = first(x)
    return prime(sweep(a))+sweep(b)


def heap_word(d):
    """Use one-based simple generator indices, in execution order."""
    return tuple(i for a in range(1, max(d)+1)
                 for i in range(len(d)-1, 0, -1) if d[i] >= a)


def heap_signature(word, n):
    """Generator counts and all adjacent projections, up to commutation."""
    return (tuple(word.count(i) for i in range(1, n)),
            tuple(tuple(j for j in word if j in (i, i+1))
                  for i in range(1, n-1)))
