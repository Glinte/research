"""Audit polynomial weights on complete native six-cell orbits and seven-cell paths."""

from collections import Counter
import hashlib
import json
from math import gcd
from pathlib import Path

from five_cell_audit import reference_sweep, require
from polynomial_interval_orbits import Weight, marked_orbit_sum, multiply, orbit_sums
from seven_cell_channel import first_return_channel
from seven_channel_paths import ChannelPaths
from seven_followup_certificate import verify_certificate
from six_cell_returns import in_section, smaller_piece
from six_interval_counter import SectionModel


def moment_weights(model):
    weights = []
    for w in model.weights:
        clock = (w.offset[0], w.slope[0])
        square = multiply(clock, clock)
        cube = multiply(square, clock)
        weights.append(Weight(w.lo, w.hi, (clock, square, cube,
                                         (w.offset[1], w.slope[1]), (1,))))
    return weights


def audit():
    reference, construction, counting = Counter(), Counter(), Counter()
    source = (1, 2, 1, 2, 1, 33)
    state, period, visits, times = source, 0, 0, []
    while period == 0 or state != source:
        if state[0] == 1 and in_section(state[1:]) and smaller_piece(state[1:]) is None:
            times.append(period)
        visits += state[-1] == 1
        state = reference_sweep(state, reference)
        period += 1
        require(period <= 10000, 'independent coupled replay cap')
    require(times[0] == 0, 'coupled source section')
    gaps = [b - a for a, b in zip(times, times[1:] + [period])]
    expected = tuple(sum(gap**power for gap in gaps) for power in (1, 2, 3)) + (visits, len(gaps))
    model = SectionModel(sum(source), construction)
    answer = marked_orbit_sum(model.size, model.pairings, moment_weights(model),
                              model.rank(source[1:]), counting)
    require(answer == expected, 'native coupled return-gap moments')

    big_construction, big_counting = Counter(), Counter()
    mass = 2**1000 + 25
    big_model = SectionModel(mass, big_construction)
    m, g = mass - 3, gcd(5, mass - 3)
    product = marked_orbit_sum(big_model.size, big_model.pairings, moment_weights(big_model),
                               big_model.rank((1, 1, 0, 1, mass - 4)), big_counting)
    require(product == (5 * m // g, 13 * m // g, 35 * m // g, 5 // g, 2 * m // g),
            'independent five-cycle product moment formulas')

    path_mass = 2**1000 + 73
    paths = ChannelPaths(path_mass)
    path_work, census_work, checked = Counter(), Counter(), 0
    for chart in paths.base.charts:
        for offset in (0, chart.count // 2, chart.count - 1):
            q = chart.q0 + 5 * offset
            first = first_return_channel(q, path_mass - 4 * q - 9)
            e = first['endpoint'][-1]
            expected_path = (first['elapsed'] + (q - 1) * (path_mass + 12),
                             first['terminal_visits'] + 5 * (q - 1),
                             first['head_one_returns'] + 8 * (q - 1), 3 if e <= 4 else 2)
            local = Counter()
            result = marked_orbit_sum(paths.size, paths.pairings, paths.weights,
                                      paths.rank_source(q), local)
            require(result == expected_path, 'native binary path sum')
            for key, value in local.items():
                path_work[key] = max(path_work[key], value) if key.startswith('maximum_') else path_work[key] + value
            checked += 1
    census = orbit_sums(paths.size, paths.pairings, paths.weights, census_work)
    require(census['orbits'] == paths.components and len(census['weights']) <= 5,
            'compressed whole path census')

    files = ('polynomial_interval_orbits.py', 'affine_interval_orbits.py',
             'seven_channel_intervals.py', 'seven_channel_paths.py',
             'seven_cell_channel.py', 'seven_channel_followup.py',
             'seven_channel_certificate.py', 'seven_followup_certificate.py',
             'six_interval_counter.py', 'six_cell_returns.py', 'six_return_certificate.py',
             'five_cell_certificate.py', 'four_cell_dynamics.py', 'binary_mass_retiming.py',
             'five_cell_audit.py', 'polynomial_orbit_audit.py')
    directory = Path(__file__).resolve().parent
    return dict(
        source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in files},
        coupled_six=dict(source=source, answer=answer, reference_work=dict(reference),
                         construction_work=dict(construction), polynomial_counting_work=dict(counting)),
        binary_six_product=dict(mass_bits=mass.bit_length(), answer=product,
                                construction_work=dict(big_construction), counting_work=dict(big_counting),
                                independent_formula='Each lap has m/g gaps of 2 and m/g gaps of 3.'),
        seven_followup_certificate=verify_certificate(),
        binary_native_paths=dict(mass_bits=path_mass.bit_length(), vertices=paths.size,
                                  native_edges=paths.native_edges, components=paths.components,
                                  pairings=len(paths.pairings), input_weight_pieces=len(paths.weights),
                                  output_weight_pieces=len(census['weights']), checked_markers=checked,
                                  marker_work=dict(path_work), census_work=dict(census_work),
                                  limitation='Components are consecutive return paths, not full ordinary cycles.'))


if __name__ == '__main__':
    report = audit()
    path = Path('results/polynomial-interval-orbits.json')
    path.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(coupled_moments=report['coupled_six']['answer'],
                          binary_path_pairings=report['binary_native_paths']['pairings'],
                          binary_output_pieces=report['binary_native_paths']['output_weight_pieces'],
                          output=str(path)), indent=2))
