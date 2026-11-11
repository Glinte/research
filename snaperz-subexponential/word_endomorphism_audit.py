"""Finite controls for the actual-word endomorphism theorem.

These controls check arithmetic, erasing substitutions, transients, and
scope; they do not prove the external fixed-subgroup theorems. Existing
large canonical counts are reused with their recorded hashes and costs,
not traversed a second time.
"""

import hashlib
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path

from free_word_period_audit import inverse, reduced_words, substitute
from linear_orbit_obstruction import faithful_cyclotomic_degree
from snaperz import states, sweep
from sweep_tail_group import tail_sweep
from word_endomorphism_periods import (
    actual_word_rank_certificate, period_envelope, shared_word_rank_certificate,
)


def cyclotomic_controls(max_period=256):
    """Independent divisor-DP minimum, using totients counted by gcd."""
    candidates = 0
    for period in range(1, max_period+1):
        divisors = [d for d in range(1, period+1) if period % d == 0]
        degrees = {d: sum(gcd(a, d) == 1 for a in range(1, d+1))
                   for d in divisors if d > 1}
        best = {1: 0}
        for current in divisors:
            if current not in best:
                continue
            for order, degree in degrees.items():
                candidates += 1
                target = lcm(current, order)
                cost = best[current]+degree
                if target not in best or cost < best[target]:
                    best[target] = cost
        cert = actual_word_rank_certificate(period)
        assert cert['actual_word_rank_at_least'] == best[period]
        assert faithful_cyclotomic_degree(period) == best[period]
        exponent = cert['envelope_at_minimum_rank']['log2_period_at_most']
        assert period <= 1 << exponent
    return dict(supplied_periods=max_period, divisor_dp_candidates=candidates,
                independent_rank_comparisons=max_period,
                previous_linear_formula_comparisons=max_period,
                envelope_checks=max_period, canonical_orbit_sweeps=0)


def word_controls():
    # Every map sends each generator to a letter or the empty word.
    # This includes noninjective substitutions and transient word orbits.
    words = reduced_words(2, 4)
    images = ((), (1,), (-1,), (2,), (-2,))
    histogram, transient, steps, maps = {}, 0, 0, 0
    for mapping in product(images, repeat=2):
        maps += 1
        for word in words:
            seen, current = {}, word
            for time in range(9):
                if current in seen:
                    entry, period = seen[current], time-seen[current]
                    if entry:
                        transient += 1
                    else:
                        histogram[period] = histogram.get(period, 0)+1
                    assert actual_word_rank_certificate(period)['actual_word_rank_at_least'] <= 2
                    break
                seen[current] = time
                current = substitute(current, mapping)
                steps += 1
            else:
                raise AssertionError('small signed-letter map exceeded its audit cap')

    # Order-q automorphism on q-1 generators, extended by erasing a
    # fresh generator. The resulting substitution is not injective.
    cyclic, cyclic_steps = [], 0
    for period in range(2, 16):
        rank = period-1
        mapping = tuple((i+1,) for i in range(1, rank)) + (
            inverse(tuple(range(1, period))), ())
        assert substitute((period,), mapping) == ()
        current, orbit = (1,), set()
        for _ in range(period):
            assert current not in orbit
            orbit.add(current)
            current = substitute(current, mapping)
            cyclic_steps += 1
        assert current == (1,)
        bound = actual_word_rank_certificate(period)['actual_word_rank_at_least']
        assert bound <= rank
        cyclic.append(dict(period=period, ambient_rank=period,
                           periodic_free_factor_rank=rank, necessary_rank=bound,
                           erased_generator=period))

    # Shared noninvertible encodings use one basis letter for each
    # supplied Catalan state and an extra erased letter. Their full
    # transition tables are explicitly constructed and charged.
    shared, supplied_gates, generator_checks = [], 0, 0
    for width in (3, 4, 5):
        domain = tuple(states(width))
        labels = {state: i+1 for i, state in enumerate(domain)}
        for action, gates in ((sweep, width-1), (tail_sweep, width-2)):
            mapping = tuple((labels[action(x)],) for x in domain)+((),)
            supplied_gates += gates*len(domain)
            assert substitute((len(domain)+1,), mapping) == ()
            for state, label in labels.items():
                assert substitute((label,), mapping) == (labels[action(state)],)
                supplied_gates += gates
                generator_checks += 1
        shared.append(dict(width=width, states=len(domain), ambient_rank=len(domain)+1,
                           tables_materialized=True, substitutions_are_noninjective=True))
    return dict(letter_maps=maps, initial_words=len(words),
                word_map_pairs=maps*len(words), literal_substitutions=steps,
                initially_periodic_histogram=histogram, transient_pairs=transient,
                erasing_cyclic_models=cyclic, cyclic_model_substitutions=cyclic_steps,
                shared_models=shared, shared_generator_checks=generator_checks,
                shared_construction_and_verification_gates=supplied_gates)


def scope_controls():
    # A periodic decoder of a growing word does not satisfy the
    # finite-latent-orbit hypothesis. The previous control used a
    # nonerasing automorphism; add a genuinely erased generator here.
    mapping = ((1, 2), (2,), ())
    current = (1,)
    for time in range(33):
        assert current == (1,)+(2,)*time
        current = substitute(current, mapping)
    assert substitute((3,), mapping) == ()
    supplied_decoder_period = 10**60+7
    for time in (0, 1, supplied_decoder_period-1, supplied_decoder_period, 10**90):
        assert (time+supplied_decoder_period) % supplied_decoder_period == time % supplied_decoder_period

    # A period need not force rank p-1: a permutation of disjoint
    # 3- and 5-letter blocks has a word of primitive period 15 in rank 8.
    mapping = ((2,), (3,), (1,), (5,), (6,), (7,), (8,), (4,))
    current, seen = (1, 4), set()
    for _ in range(15):
        assert current not in seen
        seen.add(current)
        current = substitute(current, mapping)
    assert current == (1, 4)
    assert actual_word_rank_certificate(15)['actual_word_rank_at_least'] == 6

    # Binary-size arithmetic: do not materialize 2**E or rank-many
    # coordinates when the symbolic bound exponent is enormous.
    huge = actual_word_rank_certificate(2**1024, cap=2048)
    assert huge['actual_word_rank_at_least'] == 2**1023
    assert huge['envelope_at_minimum_rank']['log2_period_at_most'] > 1024
    return dict(nonperiodic_erasing_model_steps=33,
                supplied_decoder_period=supplied_decoder_period,
                decoder_finds_snaperz_period=False,
                composite_word_period=15, composite_word_rank=8,
                composite_required_matrix_rank=6,
                giant_input_period_bits=1025,
                giant_bound_materialized=False,
                giant_certificate_trial_divisions=huge['factorization_work']['trial_divisions'])


def known_period_controls(here):
    path = here/'results/free-word-period-obstruction.json'
    prior = json.loads(path.read_text())
    for name, digest in prior['source_sha256'].items():
        assert hashlib.sha256((here/name).read_bytes()).hexdigest() == digest, name
    records = []
    for record in prior['canonical_controls']:
        cert = actual_word_rank_certificate(record['literal_period'])
        records.append(dict(width=record['width'],
                            supplied_period=record['literal_period'],
                            previously_charged_literal_sweeps=record['literal_sweeps'],
                            previously_charged_literal_gates=record['literal_gates'],
                            new_literal_sweeps=0, rank_certificate=cert))
    return dict(previous_audit=path.name,
                previous_audit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                previous_source_hashes_verified=len(prior['source_sha256']),
                canonical_records=records, new_canonical_orbit_sweeps=0)


def audit():
    here = Path(__file__).resolve().parent
    sources = ('word_endomorphism_periods.py', 'word_endomorphism_audit.py',
               'test_word_endomorphism_periods.py', 'word-endomorphism-periods.md',
               'free_word_period.py', 'free_word_period_audit.py',
               'linear_orbit_obstruction.py', 'linear-orbit-obstruction.md',
               'algebraic_matrix_core.py', 'sweep_tail_group.py', 'gate_group.py',
               'common_reversal.py', 'snaperz.py')
    return dict(cyclotomic_controls=cyclotomic_controls(), word_controls=word_controls(),
                scope_controls=scope_controls(), known_period_controls=known_period_controls(here),
                shared_certificates=[shared_word_rank_certificate(n) for n in (5, 6, 7, 11, 16, 50, 69)],
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
                limitations=[
                    'Finite controls do not prove the external fixed-subgroup theorems.',
                    'Matrix-order feasibility is not a free-group or Snaperz embedding.',
                    'Previously validated canonical periods are supplied, not newly computed.',
                    'No efficient retract or fixed-subgroup construction is claimed.',
                    'Actual words and conjugacy classes have different hypotheses.',
                    'No return acceleration or canonical period growth rate is established.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
