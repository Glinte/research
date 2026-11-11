"""Integer cylinder certificates and an uncapped stationary-block sampling audit."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import random

from arithmetic_return_family import inverse_sweep
from bulk_renewal import pointed_probability, sample_pointed, statistics, width_probability
from bulk_stationary import flux, forward_window, inverse_window
from inverse_defect_timer import catalan
from snaperz import states, sweep
from test_bulk_renewal import marked_ancestors
from test_bulk_stationary import compositions


def cylinders():
    work = Counter()
    for k in range(1, 7):
        for mass in range(13):
            counts = Counter()
            for x in compositions(mass, k + 2):
                image = inverse_sweep(x)[1:-1]
                assert inverse_window(x.__getitem__, 1, k, work) == image
                counts[image] += 1
                work['input_words'] += 1
                work['reference_gates'] += k + 1
            expected = {y: mass - total + 1 for total in range(mass + 1)
                        for y in compositions(total, k)}
            assert counts == expected
            work['cylinder_coefficients'] += len(expected)
    for mass in range(1001):
        values = [flux(a, mass - a) for a in range(mass + 1)]
        assert sum(values) == 0
        assert sum(f * f for f in values) == mass * (mass - 1)
        work['moment_shells'] += 1
        work['moment_pairs'] += len(values)
    return dict(work)


def pointed_certificates():
    work = Counter()
    for q in (Fraction(1, 4), Fraction(2, 5), Fraction(49, 100)):
        rho = q / (1 - q)
        for n in range(9):
            total = Fraction(0)
            for x in states(n):
                tree = x + (0,)
                for marked in range(n + 1):
                    ancestors = set(marked_ancestors(tree, marked))
                    probability = (1 - rho) * rho ** len(ancestors)
                    for i, degree in enumerate(tree):
                        p = (1 - q) * q ** degree
                        probability *= degree * p / rho / degree if i in ancestors else p
                        work['vertex_probability_factors'] += 1
                    assert probability == pointed_probability(q, x, marked)
                    total += probability
                    work['pointed_tree_certificates'] += 1
            assert total == width_probability(q, n)
    for n in range(1, 11):
        degree_counts = Counter(a for x in states(n) for a in x + (0,))
        assert degree_counts == {a: comb(2 * n - a - 1, n - 1)
                                 for a in range(n + 1)}
        work['degree_enumeration_vertices'] += sum(degree_counts.values())
    return dict(work)


def sample_audit():
    rng, records = random.Random(613417), []
    for q, count in ((Fraction(1, 4), 1000), (Fraction(2, 5), 1000),
                     (Fraction(49, 100), 200)):
        work, reference, digest = Counter(), Counter(), sha256()
        total_width = maximum = separators = 0
        for index in range(count):
            record = sample_pointed(q, rng, work)
            x, offset = record['state'], record['offset']
            assert catalan(x) == x
            assert 0 <= offset <= len(x)
            assert len(marked_ancestors(x + (0,), offset)) == record['marked_depth']
            digest.update(repr(record).encode())
            total_width += len(x)
            maximum = max(maximum, len(x))
            separators += offset == len(x)
            reference['shape_coordinates'] += len(x) + 1
            if index < 128:
                # A symmetric finite cone, advanced by independent inverse
                # pair gates, must agree with the isolated component query.
                horizon = 8
                read = lambda i: x[i] if 0 <= i < len(x) else 0
                cone = tuple(read(i) for i in range(offset - horizon, offset + horizon + 1))
                endpoint = x
                for _ in range(horizon):
                    reference['cone_gates'] += len(cone) - 1
                    cone = inverse_sweep(cone)[1:-1]
                    reference['block_gates'] += max(len(endpoint) - 1, 0)
                    endpoint = inverse_sweep(endpoint)
                observed = endpoint[offset] if offset < len(x) else 0
                assert cone == (observed,)
                assert forward_window(read, offset, offset, reference) == (
                    sweep(x)[offset] if offset < len(x) else 0,)
                reference['forward_reference_gates'] += max(len(x) - 1, 0)
                reference['local_history_queries'] += 1
        records.append(dict(q=str(q), samples=count, total_block_width=total_width,
                            maximum_block_width=maximum, sampled_separators=separators,
                            expected={key: str(value) for key, value in statistics(q).items()},
                            sample_sha256=digest.hexdigest(), generator_work=dict(work),
                            independent_reference_work=dict(reference),
                            scope='uncapped exact samples; no empirical period or canonical claim'))
    return records


def audit():
    paths = ('bulk_stationary.py', 'bulk_renewal.py', 'bulk_stationary_audit.py',
             'test_bulk_stationary.py', 'test_bulk_renewal.py',
             'section_return_sampling.py', 'inverse_defect_timer.py',
             'arithmetic_return_family.py', 'snaperz.py')
    return dict(cylinders=cylinders(), pointed_certificates=pointed_certificates(),
                samples=sample_audit(),
                source_sha256={p: sha256(Path(p).read_bytes()).hexdigest() for p in paths})


if __name__ == '__main__':
    result = audit()
    path = Path('results/bulk-stationary-law.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), cylinders=result['cylinders'],
                          pointed_certificates=result['pointed_certificates'],
                          samples=[{key: row[key] for key in
                                    ('q', 'samples', 'maximum_block_width')}
                                   for row in result['samples']]), sort_keys=True))
