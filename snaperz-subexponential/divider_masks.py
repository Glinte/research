"""Arithmetic cycles of a triangular divider. Physical convention at base four."""

from frontier_divider import MARKS, SHIFT, SLOT, Lap, state


def _check(r, q):
    if type(r) is not int or r < 0 or type(q) is not int or q < 2:
        raise ValueError("nonnegative length and radix >= 2 required")


def _match(j, t, q):
    while j:
        if j & 1 and t % q != q-1:
            return False
        j //= 2
        t //= q
    return True


def _digit(j, t, q):
    """Cumulative trigger count from rank j-1, modulo q."""
    a = (j & -j).bit_length()-1
    u, low = divmod(t // q**a, q)
    return low if _match(j >> (a+1), u, q) else 0


def cycles(r, q=4):
    """Number of mask cycles and length of each one."""
    _check(r, q)
    h = r.bit_length()
    return (q-1)**(r-h), q**h


def unrank(r, index=0, phase=0, q=4):
    """Read a cycle with an arbitrary signed clock in the ordinary forward direction."""
    number, period = cycles(r, q)
    if type(index) is not int or not 0 <= index < number or type(phase) is not int:
        raise ValueError("invalid index or phase")
    t = phase % period
    z = []
    for j in range(1, r+1):
        a = j & -j
        if j == a:
            d = 0
        else:
            index, d = divmod(index, q-1)
        z.append((q-2-d-_digit(j, t, q)) % q)
        t += d*q**(a.bit_length()-1)
    return tuple(z)


def rank(z, q=4):
    """Recover cycle index, phase and final input shift. Return None outside the family."""
    _check(len(z), q)
    index, place = 0, 1
    shift = phase = 0
    for j, b in enumerate(z, 1):
        if type(b) is not int or not 0 <= b < q:
            raise ValueError("illegal digit")
        d = (q-2-b-_digit(j, shift, q)) % q
        a = j & -j
        weight = q**(a.bit_length()-1)
        if j == a:
            phase += d*weight
        elif d == q-1:
            return None
        else:
            index += d*place
            place *= q-1
        shift += d*weight
    return index, phase, shift


def _weight_sum(r, q):
    """Sum of q^v2(i) from i=1 to r."""
    total, weight = 0, 1
    while r:
        total += ((r+1)//2)*weight
        r //= 2
        weight *= q
    return total


def constant_digit(j, b, t, q=4):
    """Random access at pass t from an all-b starting vector, rank j >= 1."""
    _check(j, q)
    if not j or type(b) is not int or not 0 <= b < q:
        raise ValueError("positive rank and legal digit required")
    if b == q-1:
        return (q-2-_digit(j, t-1, q)) % q
    shift = (q-2-b)*_weight_sum(j-1, q)
    return (b-_digit(j, shift+t, q)) % q


def lap(r):
    """Ordinary sweeps and terminal counts for any base-four mask cycle of r digits."""
    if type(r) is not int or r < 0:
        raise ValueError("negative or nonintegral length")
    return Lap(4**r.bit_length(), 4**(r.bit_length()-r.bit_count()))


def mask_count(r, t, q=4):
    """Signed number of matches of the base-q digit mask r in [0,t)."""
    _check(r, q)
    h = r.bit_length()
    block, rest = divmod(t, q**h)
    mass = q**(h-r.bit_count())
    count = block*mass
    for i in reversed(range(h)):
        digit, rest = divmod(rest, q**i)
        if r >> i & 1:
            if digit != q-1:
                return count
        else:
            mass //= q
            count += digit*mass
    return count


def visits(r, shift, start, stop):
    """Ordinary site visits on [start,stop), given the shift from rank or constant_shift."""
    def at(t, mark):
        return shift+(t+SHIFT*r+mark-1)//SLOT
    return sum(mask_count(r, at(stop, mark))-mask_count(r, at(start, mark))
               for mark in MARKS)


def constant_shift(r, b):
    _check(r, 4)
    if type(b) is not int or not 0 <= b < 4:
        raise ValueError("illegal digit")
    return -1 if b == 3 else (2-b)*_weight_sum(r, 4)


def physical(r, index, phase, t):
    """Full Catalan state after t ordinary sweeps from the indicated slot."""
    carry, offset = divmod(-t, SLOT)
    return state(unrank(r, index, phase-carry), offset)


def _wait(j, t):
    """Distance to the first match >=t, using maximal base-four digits on the mask."""
    wait = 0
    failed = False
    for i in reversed(range(j.bit_length())):
        d = (t >> (2*i)) & 3
        must = (j >> i) & 1
        failed |= must and d != 3
        target = 3 if must else 0 if failed else d
        wait = wait*4+target-d
    return wait


def _locate(r, i):
    if type(r) is not int or r < 0 or type(i) is not int or not 0 <= i < 12*(r+1):
        raise ValueError("invalid length or site")
    if i < 10 or not r:
        return 0, i
    j = min((i+2)//12, r)
    return j, i+2-12*j


def constant_site(r, b, i, t):
    """Single physical site at signed ordinary time t in polynomial bit work in input bits."""
    from frontier_divider import SEED, _block, _row

    j, l = _locate(r, i)
    start = constant_shift(max(0, j-1), b)
    if not j:
        return _block(SEED, False)[0][-t % SLOT][l]
    slot, offset = divmod(-t-SHIFT*(j-1), SLOT)
    w = start-slot
    a = constant_digit(j, b, -slot)
    age = _wait(j-1, w) % 3
    return _block(_row(a, age), _match(j-1, w-1, 4))[0][offset][l]


def _slot_patterns(j, bound):
    """Signed counts of (L_j(w), age, active) on [0,bound)."""
    from collections import Counter

    k = (j & -j).bit_length()-1
    h = j.bit_length()
    laps, r = divmod(bound, 4**h)
    # Compare w to r from low to high. In parallel subtract one from w.
    q = {(0, 0, 0, True, True, False): 1}
    for l in range(h):
        p = Counter()
        digit = (r >> (2*l)) & 3
        must = ((j-1) >> l) & 1
        for (lam, rem, age, borrow, active, less), count in q.items():
            for d in range(4):
                z = d if k == l else 0 if l > k and must and d != 3 else lam
                m = (rem+d) % 3
                a = -m % 3 if must and d != 3 else age
                trigger = active and (not must or (d-borrow) % 4 == 3)
                p[z, m, a, borrow and not d, trigger, d < digit if d != digit else less] += count
        q = p
    result = Counter()
    for (lam, rem, age, borrow, active, less), count in q.items():
        result[lam, age, active] += count*(laps+less)
    return result


def site_counts(r, b, i, start, stop):
    """Histogram of occupancies 0..6 of any site on [start,stop), for a constant input."""
    from frontier_divider import SEED, _block, _row

    if stop < start:
        raise ValueError("reversed interval")
    j, l = _locate(r, i)
    shift = constant_shift(max(0, j-1), b)
    delay = SHIFT*max(0, j-1)
    first, a = divmod(start+delay+SLOT-1, SLOT)
    last, c = divmod(stop+delay+SLOT-1, SLOT)
    out = [0]*7

    def change(n, end, sign):
        # At ordinary times SLOT*n-delay-offset the forward digit slot is n.
        if not j:
            for offset in range(SLOT):
                out[_block(SEED, False)[0][offset][l]] += sign*(n+(offset >= SLOT-end))
            return
        d = 2 if b == 3 else b
        for (lam, age, active), cnt in _slot_patterns(j, n+shift).items():
            if cnt:
                block = _block(_row((d-lam) % 4, age), active)[0]
                for x in block:
                    out[x[l]] += sign*cnt
        z = constant_digit(j, b, n)
        w = n+shift
        block = _block(_row(z, _wait(j-1, w) % 3), _match(j-1, w-1, 4))[0]
        for x in block[SLOT-end:]:
            out[x[l]] += sign

    change(last, c, 1)
    change(first, a, -1)
    return tuple(out)
