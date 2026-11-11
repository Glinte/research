"""Full small product checks and a long-clock construction with charged inputs."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from crossing_duality import retiming_word
from reflection_products import SnaperzReflectionProduct
from snaperz import sweep
from test_reflection_products import check_torus


def discover(seed, cap, work):
    cycle, x = [], seed
    for _ in range(cap):
        cycle.append(x)
        x = sweep(x)
        work['component_discovery_sweeps'] += 1
        work['component_discovery_gates'] += len(seed) - 1
        if x == seed:
            return tuple(cycle)
    raise RuntimeError('explicit component discovery cap reached')


def arithmetic_checks():
    checks = Counter()
    for length in range(1, 4):
        for periods in product((1, 2, 3, 4, 6), repeat=length):
            for shifts in product((0, 1), repeat=length):
                states, cycles = check_torus(periods, shifts)
                checks['products'] += 1
                checks['states'] += states
                checks['cycles'] += cycles
    for periods in ((3, 3, 3), (2, 4, 6), (4, 4), (3, 5)):
        for shifts in product(*(range(p) for p in periods)):
            states, cycles = check_torus(periods, shifts)
            checks['products'] += 1
            checks['states'] += states
            checks['cycles'] += cycles
    return dict(checks)


def actual_small_products():
    discovery, validation, independent, rows = Counter(), Counter(), Counter(), []
    a = discover((1, 2, 1, 0), 10, discovery)
    b = discover((1, 3, 1, 1, 0, 0), 10, discovery)
    c = discover((1, 2, 2, 0, 0), 10, discovery)
    d = discover((3, 0, 0), 10, discovery)
    samples = [((a,) * k, False) for k in range(1, 7)]
    samples += [((b,) * k, False) for k in range(1, 5)]
    samples += [((b, c, b), False), ((a, b, d), False), ((a, b, d), True)]
    for cycles, separators in samples:
        actual = SnaperzReflectionProduct(cycles, separators=separators, work=validation)
        model = actual.arithmetic
        phase_vectors = tuple(product(*(range(p) for p in model.periods)))
        words = {u: actual.join(u) for u in phase_vectors}
        labels, roots = {}, []
        for u in phase_vectors:
            x = words[u]
            assert sweep(x) == words[model.advance(u, 1)]
            independent['ordinary_gates'] += len(x) - 1
            assert retiming_word(x, independent) == words[model.reflect(u)]
            if u in labels:
                continue
            roots.append(u)
            v = u
            while v not in labels:
                labels[v] = len(roots) - 1
                v = model.advance(v, 1)
        preserved = sum(labels[model.reflect(u)] == i for i, u in enumerate(roots))
        assert len(roots) == model.census()['cycles'] and preserved == model.reversible_cycles
        endpoint_rows = []
        for rank in range(model.reversible_cycles):
            pair = actual.endpoint_pair(rank)
            x, visits = pair['source'], 0
            for _ in range(pair['elapsed']):
                visits += x[-1]
                x = sweep(x)
                independent['endpoint_replay_gates'] += len(x) - 1
            assert x == pair['target'] and visits == pair['terminal_visits']
            endpoint_rows.append(dict(rank=rank, elapsed=pair['elapsed'], terminal_visits=visits))
        rows.append(dict(block_widths=[len(cycle[0]) for cycle in cycles], separators=separators,
                         shifts=model.shifts, census=model.census(), endpoints=endpoint_rows))
    return dict(rows=rows, discovery_work=dict(discovery), validation_work=dict(validation),
                independent_work=dict(independent), states=sum(row['census']['states'] for row in rows))


def long_clock():
    discovery, validation, independent = Counter(), Counter(), Counter()
    cycles, component_rows, mass = [], [], 0
    for width in range(3, 21):
        root = (width,) + (0,) * (width - 1)
        cycle = discover(root, 200000, discovery)
        local_phase = cycle.index(retiming_word(root, discovery))
        adjusted = len(cycle) % 2 == 0 and (mass + local_phase) % 2 == 1
        if adjusted:
            cycles.append(((1,),))
            mass += 1
        cycles.append(cycle)
        component_rows.append(dict(width=width, period=len(cycle), local_D_phase=local_phase,
                                   inserted_singleton_before=adjusted))
        mass += width
    actual = SnaperzReflectionProduct(cycles, separators=True, work=validation)
    model, pairs = actual.arithmetic, []
    assert model.fixed_phase == 0 and model.reversible_cycles > 1
    for rank in (0, model.reversible_cycles // 2, model.reversible_cycles - 1):
        pair = actual.endpoint_pair(rank)
        assert retiming_word(pair['source'], independent) == pair['source']
        assert retiming_word(pair['target'], independent) == pair['target']
        assert model.rank_reversible_orbit(pair['source_phases']) == rank
        assert model.rank_reversible_orbit(pair['target_phases']) == rank
        last = cycles[-1]
        laps, remainder = divmod(pair['elapsed'], len(last))
        start = pair['source_phases'][-1]
        visits = laps * sum(x[-1] for x in last)
        visits += sum(last[(start + t) % len(last)][-1] for t in range(remainder))
        independent['terminal_coordinates_read'] += len(last) + remainder
        assert visits == pair['terminal_visits']
        pairs.append(pair)
    return dict(components=component_rows, census=model.census(),
                width=len(actual.join((0,) * len(cycles))), mass=mass,
                stored_component_states=sum(map(len, cycles)), endpoint_pairs=pairs,
                discovery_cap_per_component=200000, discovery_work=dict(discovery),
                validation_work=dict(validation), independent_work=dict(independent),
                product_orbit_replayed=False,
                scope='A deficient independent forest, not a canonical Catalan orbit.')


def main():
    here = Path(__file__).resolve().parent
    result = dict(arithmetic=arithmetic_checks(), actual=actual_small_products(), long_clock=long_clock())
    sources = ('reflection_products.py', 'reflection_products_audit.py',
               'test_reflection_products.py', 'crossing_duality.py',
               'arithmetic_return_family.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    target = here / 'results' / 'reflection-products.json'
    target.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(output=str(target), arithmetic=result['arithmetic'],
                          actual_states=result['actual']['states'],
                          long_period=result['long_clock']['census']['period'],
                          stored_component_states=result['long_clock']['stored_component_states'],
                          elapsed=result['long_clock']['endpoint_pairs'][0]['elapsed'],
                          visits=result['long_clock']['endpoint_pairs'][0]['terminal_visits'])))


if __name__ == '__main__':
    main()
