"""Finite checks of the ancestry theorem and three-cell normal form."""

import argparse
from collections import Counter
import json

from boundary_ancestry import ancestry, high_carry_sector
from contact_obstruction import zero_delay
from cut_reflection import inverse_opposite
from snaperz import states
from transposed_caps import Lasso, canonical_lassos, extend, is_catalan, scan


def rooted_cycles(max_size):
    """All primitive rooted mean-one words, including non-power-of-two sizes."""
    for n in range(1, max_size + 1):
        for cycle in sorted({x[i:] + x[:i] for x in states(n) for i in range(n)}):
            if Lasso((), cycle).normalized().cycle == cycle:
                yield cycle


def three_cell_lassos(cycle):
    """Enumerate the full admissible normalized three-cell fibre of a bulk."""
    mass = 3 + Lasso((), cycle).cycle_depth
    for first in range(1, mass + 1):
        for second in range(max(0, 2 - first), mass - first + 1):
            prefix = first, second, mass - first - second
            candidate = Lasso(prefix, cycle)
            if candidate.normalized() == candidate:
                assert is_catalan(candidate.cap)
                yield candidate


def independent_seed_prefix(seed, steps, output_length):
    """A finite dependency cone, using a separate finite-gate implementation."""
    size = steps + output_length
    if len(seed) > size:
        raise ValueError('initial cone does not include the seed')
    word = seed + (1,) * (size - len(seed))
    for _ in range(steps):
        # Each left-to-right sweep uses one new input on the right. Drop
        # its retained final carry, which is not an infinite-stream output.
        word = inverse_opposite(word)[:-1]
    return word


def audit(max_cycle=8, max_width=5000):
    counts = Counter()
    for cycle in rooted_cycles(max_cycle):
        counts['primitive_rooted_cycles'] += 1
        if not high_carry_sector(cycle):
            continue
        counts['sector_cycles'] += 1
        for parent in three_cell_lassos(cycle):
            counts['three_cell_sector_states'] += 1
            decreases = extend(parent).child.mu == 2
            assert decreases == zero_delay(parent)
            assert decreases == (parent.prefix == (parent.h + 3, 0, 0))
            counts['decreasing_sector_states'] += decreases

    boundaries, certificates, sector_failures = [], [], []
    for width, current in enumerate(canonical_lassos(max_width)):
        if width < 436:
            continue
        if current.mu == 3:
            h = current.h
            in_sector = high_carry_sector(current.cycle)
            boundaries.append(dict(width=width, prefix=current.prefix,
                                   cycle=current.cycle, h=h, sector=in_sector,
                                   decreases=zero_delay(current)))
            if width not in (436, 437):
                continue
            assert in_sector and current.prefix != (h + 3, 0, 0)
            candidates = tuple(three_cell_lassos(current.cycle))
            decreasing = [p for p in candidates if zero_delay(p)]
            assert len(decreasing) == 1
            witness = decreasing[0]
            root = ancestry(witness, width)
            assert root['status'] == 'other seed' and root['steps'] == width
            seed = root['seed']
            replay = Lasso(seed, (1,))
            for _ in range(width):
                replay = extend(replay).child
            assert replay == witness
            output_length = witness.mu + 2 * witness.rho
            cone = independent_seed_prefix(seed, width, output_length)
            assert cone == tuple(witness.at(i) for i in range(output_length))
            certificates.append(dict(width=width, transient=witness.prefix,
                                     cycle=witness.cycle, seed=seed,
                                     seed_size=len(seed),
                                     child_mu=extend(witness).child.mu,
                                     admissible_three_cell_candidates=len(candidates),
                                     independent_output_symbols=output_length,
                                     exact_seed_depth=root['steps']))
        if 0 < current.mu <= 4 and not high_carry_sector(current.cycle):
            sector_failures.append(dict(width=width, prefix=current.prefix,
                                        cycle=current.cycle, mu=current.mu, h=current.h))

    current = list(canonical_lassos(436))[-1]
    envelope_example = Lasso((1, 4, 0), current.cycle)
    a = scan(envelope_example.prefix[0], envelope_example.prefix[1:])[1]
    b = scan(a, envelope_example.cycle)[1]
    assert (a, b) == (2, 3) and not zero_delay(envelope_example)
    return dict(max_cycle=max_cycle, max_width=max_width,
                exhaustive_counts=dict(counts), canonical_three_cell_states=boundaries,
                same_bulk_seed_certificates=certificates,
                small_canonical_states_outside_sector=sector_failures,
                envelope_is_not_sufficient=dict(prefix=envelope_example.prefix,
                                                entry_carry=a, one_lap=b,
                                                child_mu=extend(envelope_example).child.mu),
                scope='Finite checks of proved normal forms; canonical barrier remains open')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-cycle', type=int, default=8)
    parser.add_argument('--max-width', type=int, default=5000)
    args = parser.parse_args()
    if args.max_cycle < 1 or args.max_width < 437:
        parser.error('positive cycle bound and width at least 437 required')
    print(json.dumps(audit(args.max_cycle, args.max_width), indent=2))
