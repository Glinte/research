"""Necessary rank certificates for periodic free-group word encodings.

The periodic-conjugacy theorem is external, not proved by this program.
Supplied periods are factored with a finite arithmetic-work budget. The
subset optimization computes a matrix-order obstruction over F_3; it
does not construct a free-group automorphism or discover a Snaperz period.
"""

from math import isqrt, lcm

from sweep_tail_group import prime_support_certificate


class WorkLimit(Exception):
    """An arithmetic computation exceeded its explicit budget."""


class ArithmeticWork:
    def __init__(self, cap=1_000_000):
        if type(cap) is not int or cap < 1:
            raise ValueError('positive integer arithmetic budget required')
        self.cap = cap
        self.counts = dict(trial_divisions=0, modular_powers=0,
                           subset_lcms=0, partition_candidates=0)

    def charge(self, operation):
        if sum(self.counts.values()) == self.cap:
            raise WorkLimit('arithmetic budget exhausted')
        self.counts[operation] += 1


def factor_integer(value, work):
    if type(value) is not int or value < 1:
        raise ValueError('positive integer required')
    factors = []
    prime = 2
    while prime*prime <= value:
        exponent = 0
        while True:
            work.charge('trial_divisions')
            if value % prime:
                break
            value //= prime
            exponent += 1
        if exponent:
            factors.append((prime, exponent))
        prime = 3 if prime == 2 else prime+2
    if value > 1:
        factors.append((value, 1))
    return tuple(factors)


def prime_power_order(prime, exponent, work):
    """Internal helper: prime/exponent come from exact factor_integer."""
    modulus = prime**exponent
    order = (prime-1)*prime**(exponent-1)
    for divisor, _ in factor_integer(order, work):
        while order % divisor == 0:
            work.charge('modular_powers')
            if pow(3, order//divisor, modulus) != 1:
                break
            order //= divisor
    order_factors = factor_integer(order, work)
    work.charge('modular_powers')
    full_residue = pow(3, order, modulus)
    witnesses = []
    for divisor, _ in order_factors:
        work.charge('modular_powers')
        residue = pow(3, order//divisor, modulus)
        assert residue != 1
        witnesses.append(dict(prime_divisor=divisor, residue=residue))
    assert full_residue == 1
    return dict(prime=prime, exponent=exponent, modulus=modulus,
                order=order, order_factorization=order_factors,
                full_power_residue=full_residue, proper_power_witnesses=witnesses)


def minimum_matrix_rank(orders, three_exponent, work):
    """Least dimension of a matrix over F_3 with the required order divisors.

Each entry is ord_(q^e)(3) for one non-3 prime-power requirement.
Assign requirements to irreducible blocks by a subset partition. At
most one chosen block needs the largest required unipotent factor.
Dimension zero is allowed for the identity-only requirement.
"""
    if len(orders) > 12:
        raise WorkLimit('at most twelve distinct non-3 prime factors supported')
    size = 1 << len(orders)
    degrees = [1]*size
    for mask in range(1, size):
        bit = mask & -mask
        work.charge('subset_lcms')
        degrees[mask] = lcm(degrees[mask ^ bit], orders[bit.bit_length()-1])

    best, partitions = [0]*size, [()]*size
    for mask in range(1, size):
        bit = mask & -mask
        subset, optimum, winner = mask, None, None
        while subset:
            if subset & bit:
                work.charge('partition_candidates')
                cost = degrees[subset]+best[mask ^ subset]
                if optimum is None or cost < optimum:
                    optimum, winner = cost, subset
            subset = (subset-1) & mask
        best[mask] = optimum
        partitions[mask] = (winner,)+partitions[mask ^ winner]

    full = size-1
    if three_exponent == 0:
        return best[full], tuple((s, degrees[s], 1) for s in partitions[full])

    jordan_size = 3**(three_exponent-1)+1
    # A separate eigenvalue-one block is a valid candidate, including
    # the case where the only requested prime is three.
    optimum = jordan_size+best[full]
    witness = ((0, 1, jordan_size),)+tuple(
        (s, degrees[s], 1) for s in partitions[full])
    for subset in range(1, size):
        work.charge('partition_candidates')
        cost = jordan_size*degrees[subset]+best[full ^ subset]
        if cost < optimum:
            optimum = cost
            witness = ((subset, degrees[subset], jordan_size),)+tuple(
                (s, degrees[s], 1) for s in partitions[full ^ subset])
    return optimum, witness


def period_rank_certificate(period, cap=1_000_000):
    """Certify a necessary rank for a supplied exact word/conjugacy period."""
    work = ArithmeticWork(cap)
    factors = factor_integer(period, work)
    certificates = tuple(prime_power_order(p, e, work)
                         for p, e in factors if p != 3)
    three_exponent = next((e for p, e in factors if p == 3), 0)
    rank, witness = minimum_matrix_rank(
        tuple(c['order'] for c in certificates), three_exponent, work)
    return dict(period=period, period_is_supplied=True,
                prime_factorization=factors, prime_power_orders=certificates,
                three_exponent=three_exponent,
                least_mod_three_matrix_dimension=rank,
                conjugacy_encoding_rank_at_least=rank,
                actual_word_encoding_rank_at_least=max(0, rank-1),
                minimizing_blocks=tuple(dict(requirement_mask=s, degree=d,
                                            jordan_size=h) for s, d, h in witness),
                arithmetic_work=work.counts, arithmetic_budget=cap,
                work_units_are_bit_operations=False,
                canonical_orbit_sweeps=0,
                free_group_realization_constructed=False)


def shared_rank_certificate(width):
    """Use the previously proved full/tail group, not canonical periods."""
    group = prime_support_certificate(width)
    degree = group['catalan_states']
    certified = group['alternating_containment_certified']
    # N!/2 > 3^(N-2) for N>=5, while |GL_d(F_3)| < 3^(d*d).
    rank = isqrt(degree-2)+1 if certified else None
    return dict(width=width, catalan_states=degree,
                alternating_containment_certified=certified,
                conjugacy_encoding_rank_at_least=rank,
                actual_word_encoding_rank_at_least=rank-1 if certified else None,
                factorial_materialized=False, canonical_orbit_sweeps=0,
                scope='shared nonconstant full-domain A/P encoding by fixed free-group automorphisms')
