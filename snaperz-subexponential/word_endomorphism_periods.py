"""Necessary rank certificates for finite actual-word substitution orbits.

The free-group fixed-subgroup theorems are external mathematical inputs.
Periods are supplied. No word embedding, fixed subgroup, or Snaperz
period is constructed by this module.
"""

from math import isqrt, lcm

from algebraic_matrix_core import shared_matrix_core_bound
from free_word_period import ArithmeticWork, factor_integer


def period_envelope(rank):
    """An integer E with p <= 2**E for every admitted rank-rank period.

    Return E symbolically: neither the period bound nor an array of
    length rank is materialized. E = O(sqrt(rank log(rank+1))).
    """
    if type(rank) is not int or rank < 0:
        raise ValueError('nonnegative integer rank required')
    if rank == 0:
        return dict(rank=0, split_threshold=0, logarithm_ceiling=0,
                    large_prime_powers_at_most=0, log2_period_at_most=0,
                    period_bound_materialized=False)
    dimension = rank+1
    logarithm = (2*dimension-1).bit_length()
    radicand = dimension*logarithm
    split = isqrt(radicand)
    split += split*split < radicand
    split = max(2, split)
    large_count = 2*dimension//(split+1)
    return dict(rank=rank, split_threshold=split,
                logarithm_ceiling=logarithm,
                large_prime_powers_at_most=large_count,
                log2_period_at_most=3*split+logarithm*large_count,
                period_bound_materialized=False)


def actual_word_rank_certificate(period, cap=1_000_000):
    """Exact cyclotomic minimum, as a necessary free-group rank bound.

    Factoring has the existing explicit trial-division budget. The
    additional work is linear in the number of distinct prime factors,
    with integer roots and arithmetic on binary inputs. Counts are
    arithmetic operations, not bit operations.
    """
    work = ArithmeticWork(cap)
    factors = factor_integer(period, work)
    requirements = tuple(dict(prime=q, exponent=e, prime_power=q**e,
                              totient=(q-1)*q**(e-1)) for q, e in factors)
    blocks = [dict(order=r['prime_power'], degree=r['totient'])
              for r in requirements if r['prime_power'] != 2 or period == 2]
    if period > 2 and any(r['prime_power'] == 2 for r in requirements):
        # Phi_(2m) and Phi_m have the same degree when m is odd.
        blocks[0]['order'] *= 2
    rank = sum(block['degree'] for block in blocks)
    assert lcm(*(block['order'] for block in blocks)) == period
    return dict(period=period, period_is_supplied=True,
                prime_factorization=factors, prime_power_requirements=requirements,
                least_rational_matrix_dimension=rank,
                actual_word_rank_at_least=rank,
                minimizing_cyclotomic_blocks=blocks,
                factorization_work=work.counts,
                factorization_budget=cap, assembled_blocks=len(blocks),
                work_units_are_bit_operations=False,
                envelope_at_minimum_rank=period_envelope(rank),
                canonical_orbit_sweeps=0, free_group_realization_constructed=False,
                applies_to_conjugacy_classes=False)


def shared_word_rank_certificate(width):
    """Reuse the full/tail group and finite complex Jordan certificates."""
    old = shared_matrix_core_bound(width)
    return dict(width=width, catalan_states=old['catalan_states'],
                alternating_containment_certified=old['alternating_containment_certified'],
                actual_word_rank_at_least=old['matrix_degree_at_least'],
                status=old['status'], canonical_orbit_sweeps=0,
                scope='nonconstant full-domain A/P action on actual words by fixed endomorphisms',
                applies_to_conjugacy_classes=False)
