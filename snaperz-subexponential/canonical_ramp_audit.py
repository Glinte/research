"""Charged finite verification of canonical ramp convex-hull certificates."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from canonical_ramp_simplex import RampSimplex, foreign_chord_state
from local_score_obstruction import sector
from snaperz import states, sweep
from template_synthesis import prefix_color
from test_canonical_ramp_simplex import is_catalan, reconstruct


def verify_vertices(model, work):
    n = model.width
    for j, x in enumerate(model.vertices):
        assert is_catalan(x) and x[j] == n - j
        assert sum(x[:j]) == j and not any(x[j + 1:])
        work['checked_vertex_coordinates'] += n
        if j:
            assert sweep(x) == model.vertices[j - 1]
            work['independent_forward_sweeps'] += 1
            work['independent_forward_gates'] += n - 1


def verify_point(model, bits, work):
    result = model.point(bits)
    x, weights = result['state'], result['weights']
    n, d = model.width, model.dimension
    assert weights[0] > 0 and min(weights) >= 0 and sum(weights) == 1
    assert reconstruct(model.vertices, weights) == x
    assert is_catalan(x) and model.decode(x) == bits
    work['point_certificates'] += 1
    work['rounding_terms'] += d * (d - 1) // 2
    work['dense_reconstruction_terms'] += n * (d + 1)
    work['decode_back_substitution_terms'] += d * (d - 1)
    work['catalan_coordinates'] += n
    work['max_weight_bits'] = max(work['max_weight_bits'],
        max(max(abs(w.numerator).bit_length(), w.denominator.bit_length()) for w in weights))
    if model.native:
        assert sector(x) == 1
        work['native_sector_checks'] += 1
        if bits and bits[0]:
            assert prefix_color(x[:3]) == 1
            work['certified_native_foreign_points'] += 1
    return result


def exhaustive_families():
    rows, constructor, independent, digest = [], Counter(), Counter(), sha256()
    for native, widths in ((False, range(1, 37)), (True, range(2, 62, 2))):
        for n in widths:
            model, seen = RampSimplex(n, native=native), set()
            constructor.update(model.constructor_work)
            verify_vertices(model, independent)
            for bits in product((0, 1), repeat=model.dimension):
                result = verify_point(model, bits, independent)
                seen.add(result['state'])
                digest.update(repr((n, native, bits, result)).encode())
            assert len(seen) == model.count
            rows.append(dict(width=n, native=native, dimension=model.dimension,
                             distinct_points=len(seen)))
    return dict(rows=rows, constructor_work=dict(constructor),
                verification_work=dict(independent), certificate_sha256=digest.hexdigest())


def small_domains():
    rows, work = [], Counter()
    for n in range(1, 13):
        model, orbit = RampSimplex(n), set()
        x = root = model.vertices[0]
        while x not in orbit:
            orbit.add(x)
            x = sweep(x)
            work['literal_canonical_sweeps'] += 1
            work['literal_canonical_gates'] += n - 1
        assert x == root and set(model.vertices) <= orbit
        if n >= 4:
            witness = foreign_chord_state(n)
            assert witness['state'] not in orbit
            assert reconstruct(model.vertices[:2], witness['weights']) == witness['state']
        hull_count = 0
        for x in states(n):
            work['catalan_states'] += 1
            if n >= 3:
                assert prefix_color(x[:3]) == prefix_color(sweep(x)[:3])
                work['color_verification_sweeps'] += 1
                work['color_verification_gates'] += n - 1
            if any(x[model.dimension + 1:]):
                continue
            weights = model.affine_weights(x)
            assert reconstruct(model.vertices, weights) == x
            work['affine_hull_checks'] += 1
            hull_count += min(weights) >= 0
        assert hull_count >= model.count
        rows.append(dict(width=n, canonical_period=len(orbit), simplex_dimension=model.dimension,
                         actual_simplex_lattice_points=hull_count, constructed_lower_bound=model.count))
    return dict(rows=rows, verification_work=dict(work))


def large_certificates():
    rows, constructor, independent = [], Counter(), Counter()
    for n, native in ((1000, False), (1000, True)):
        model = RampSimplex(n, native=native)
        constructor.update(model.constructor_work)
        verify_vertices(model, independent)
        denominator_bound = 1
        for i in range(1, model.dimension + 1):
            denominator_bound *= n - i
        queries = [(0,) * model.dimension, (1,) * model.dimension,
                   tuple(int(i % 3 != 0) for i in range(model.dimension))]
        digest = sha256()
        for bits in queries:
            result = verify_point(model, bits, independent)
            assert all(denominator_bound % w.denominator == 0 for w in result['weights'])
            digest.update(repr(result).encode())
        rows.append(dict(width=n, native=native, dimension=model.dimension,
                         proved_family_size=model.count, evaluated_points=len(queries),
                         denominator_bound_bits=denominator_bound.bit_length(),
                         certificate_sha256=digest.hexdigest()))
    return dict(rows=rows, constructor_work=dict(constructor), verification_work=dict(independent),
                scope='Only three points per family evaluated; family size follows from the proof.')


def main():
    result = dict(exhaustive=exhaustive_families(), small_domains=small_domains(),
                  large=large_certificates(),
                  scope='Convex-filter survivor bound only; no canonical period algorithm.')
    names = ('canonical_ramp_simplex.py', 'canonical_ramp_audit.py',
             'test_canonical_ramp_simplex.py', 'snaperz.py',
             'arithmetic_return_family.py', 'local_score_obstruction.py', 'template_synthesis.py')
    directory = Path(__file__).parent
    result['source_sha256'] = {name: sha256((directory / name).read_bytes()).hexdigest() for name in names}
    destination = directory / 'results' / 'canonical-ramp-simplex.json'
    destination.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(output=str(destination),
                         exhaustive=result['exhaustive']['verification_work'],
                         small_domains=result['small_domains']['verification_work'],
                         large=result['large']['verification_work']), indent=2))


if __name__ == '__main__':
    main()
