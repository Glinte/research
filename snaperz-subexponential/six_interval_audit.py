"""Audit the compiled six-cell counter, charging construction and references."""

import argparse
from collections import Counter
import hashlib
import json
from math import comb, gcd
from pathlib import Path

from five_cell_audit import compositions, reference_sweep, require
from six_cell_returns import first_return
from six_interval_counter import SectionModel, count_orbit


def audit(max_mass=12, big_bits=1000):
    construction, references, counting, return_checks = (Counter() for _ in range(4))
    models = {}

    def model(mass):
        if mass not in models:
            local = Counter()
            models[mass] = SectionModel(mass, local)
            for name, count in local.items():
                if name.startswith('maximum_'):
                    construction[name] = max(construction[name], count)
                else:
                    construction[name] += count
        return models[mass]

    rows, totals = [], Counter()
    for mass in range(max_mass + 1):
        compiled = model(mass) if mass else None
        unseen = set(compositions(6, mass))
        cycles, longest = 0, 0
        for source in compositions(6, mass):
            if source not in unseen:
                continue
            current, period, visits = source, 0, 0
            while period == 0 or current != source:
                require(current in unseen, 'ordinary cycle partition')
                unseen.remove(current)
                visits += current[-1] == 1
                period += 1
                current = reference_sweep(current, references)
            answer = count_orbit(source, counting, model=compiled)
            require((answer['period'], answer['terminal_visits']) == (period, visits),
                    'complete ordinary cycle count')
            totals['states'] += period
            totals['cycles'] += 1
            cycles += 1
            longest = max(longest, period)
        require(not unseen, 'full mass shell')
        rows.append(dict(mass=mass, states=comb(mass + 5, 5), cycles=cycles,
                         maximum_period=longest))
    require(totals['states'] == comb(max_mass + 6, 6), 'full-shell cardinality')

    # Compare the compiled map with the separately implemented arithmetic
    # return program. The preceding six-return audit compares that program
    # with literal ordinary gates on much larger complete mass shells.
    sections = []
    for mass in sorted(set(range(1, max_mass + 1)) | {24, 31}):
        compiled = model(mass)
        for rank in range(1, compiled.size + 1):
            tail = compiled.unrank(rank)
            require(compiled.rank(tail) == rank, 'rank/unrank')
            expected, actual = first_return(tail, return_checks), compiled.return_at(rank)
            require(actual == {key: expected[key] for key in actual}, 'compiled return')
        sections.append(dict(mass=mass, points=compiled.size,
                             charts=len(compiled.charts), pieces=len(compiled.pieces)))

    mass, binary_construction = 2**big_bits + 25, Counter()
    compiled = SectionModel(mass, binary_construction)
    binary_reference, checked = Counter(), 0
    for piece in compiled.pieces:
        for rank in sorted({piece.lo, (piece.lo + piece.hi) // 2, piece.hi}):
            tail = compiled.unrank(rank)
            require(compiled.rank(tail) == rank, 'binary rank/unrank')
            expected, actual = first_return(tail, binary_reference), compiled.return_at(rank)
            require(actual == {key: expected[key] for key in actual}, 'binary compiled return')
            checked += 1

    product_work = Counter()
    product = count_orbit((1, 1, 1, 0, 1, mass - 4), product_work, model=compiled)
    pair_mass, divisor = mass - 3, gcd(5, mass - 3)
    require((product['period'], product['terminal_visits'], product['section_returns']) ==
            (5 * pair_mass // divisor, 5 // divisor, 2 * pair_mass // divisor),
            'independent product formula')
    coupled_work, shifted_work = Counter(), Counter()
    source = (1, 2, 1, 2, 1, mass - 7)
    coupled = count_orbit(source, coupled_work, model=compiled)
    shifted_source = reference_sweep(source, binary_reference)
    shifted = count_orbit(shifted_source, shifted_work, model=compiled)
    require(coupled == shifted, 'coupled one-sweep phase consistency')

    paths = ('affine_interval_orbits.py', 'six_interval_counter.py', 'six_cell_returns.py',
             'six_return_certificate.py', 'five_cell_dynamics.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'five_cell_audit.py', 'six_interval_audit.py')
    directory = Path(__file__).resolve().parent
    return dict(
        source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
                       for name in paths},
        complete_shells=dict(maximum_mass=max_mass, totals=dict(totals), rows=rows,
                             reference_work=dict(references), counter_work=dict(counting)),
        compiled_sections=dict(rows=sections, construction_work=dict(construction),
                               arithmetic_reference_work=dict(return_checks)),
        binary_controls=dict(
            mass=mass, mass_bits=mass.bit_length(), section_points=compiled.size,
            charts=len(compiled.charts), pieces=len(compiled.pieces),
            pairings=len(compiled.pairings), checked_piece_points=checked,
            construction_work=dict(binary_construction), reference_work=dict(binary_reference),
            independent_product=dict(answer=product, work=dict(product_work)),
            coupled_phase_consistency=dict(answer=coupled, work=dict(coupled_work),
                                           shifted_work=dict(shifted_work)),
            limitation='The huge coupled control checks phase consistency, not literal replay.'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-mass', type=int, default=12)
    parser.add_argument('--big-bits', type=int, default=1000)
    parser.add_argument('--output', type=Path, default=Path('results/six-cell-interval-counter.json'))
    args = parser.parse_args()
    if args.max_mass < 0 or args.big_bits < 4:
        parser.error('nonnegative mass limit and at least four binary control bits required')
    report = audit(args.max_mass, args.big_bits)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(totals=report['complete_shells']['totals'],
                          binary_piece_checks=report['binary_controls']['checked_piece_points'],
                          output=str(args.output)), indent=2))
