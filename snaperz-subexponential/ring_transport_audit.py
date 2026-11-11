"""Independent sweep replay for the rigid-zero sector and exact queries."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from bulk_stationary import flux
from ring_transport import compile_transport, rigid_zero_certificate, sector_count
from test_bulk_stationary import compositions


def reference(x, work):
    n = len(x)
    work['padded_inverse_sweeps'] += 1
    work['padded_inverse_gates'] += 3 * n - 1
    return inverse_sweep(x * 3)[n:2 * n]


def exhaustive():
    independent, construction, queries, checks = Counter(), Counter(), Counter(), Counter()
    periods, failure_clocks, shells, digest = Counter(), Counter(), [], sha256()
    for n in range(1, 10):
        for mass in range(n + 5):
            counts, shell_size = Counter(), 0
            for x in compositions(mass, n):
                shell_size += 1
                checks['input_states'] += 1
                certificate = rigid_zero_certificate(x, construction)
                if certificate['status'] == 'outside':
                    y = x
                    for t in range(1, certificate['failure_clock'] + 1):
                        y = reference(y, independent)
                        correct = all((a == 0) == (x[(i + t) % n] == 0) for i, a in enumerate(y))
                        assert correct == (t < certificate['failure_clock'])
                    failure_clocks[t] += 1
                    checks['first_failure_certificates'] += 1
                    continue
                model = compile_transport(x, construction)
                assert model is not None
                model.work = queries
                counts[x.count(0)] += 1
                checks[certificate['status'] + '_states'] += 1
                periods[model.period] += 1
                history, sums, y, current = [x], [[0] * n], x, 0
                for t in range(1, model.period + 1):
                    current += sum(flux(y[i], y[(i + 1) % n]) for i in range(n))
                    independent['flux_observations'] += n
                    y = reference(y, independent)
                    assert (y == x) == (t == model.period)
                    assert all((a == 0) == (x[(i + t) % n] == 0) for i, a in enumerate(y))
                    history.append(y)
                    sums.append([v + (a == 1) for v, a in zip(sums[-1], y)])
                    independent['one_observations'] += n
                    assert model.time_to(y) == t % model.period
                    checks['positive_membership_queries'] += 1
                assert model.mean_flux() == Fraction(current, n * model.period)
                checks['primitive_period_and_flux_certificates'] += 1
                for j in set((0, n // 2, n - 1)):
                    first = next((t for t in range(1, model.period + 1) if history[t][j] == 1), None)
                    assert model.first_one(observed=j) == first
                    checks['first_visit_queries'] += 1
                    for time in set((0, 1, model.period // 2, model.period,
                                     model.period + 1, 10 ** 80 + mass + n)):
                        result = model.power(time, observed=j)
                        q, r = divmod(time, model.period)
                        expected = q * sums[-1][j] + sums[r][j]
                        assert result['endpoint'] == history[r]
                        assert result['observed_one_visits'] == expected
                        assert result['parity'] == expected % 2
                        checks['power_and_count_queries'] += 1
                digest.update(repr((x, model.period, sums[-1], current)).encode())
            expected = {k: sector_count(n, mass, k) for k in range(n + 1)}
            assert counts == Counter({k: v for k, v in expected.items() if v})
            checks['shell_count_certificates'] += n + 1
            shells.append(dict(width=n, mass=mass, inputs=shell_size,
                               fixed=counts[0] + counts[n], transport=sum(counts.values()) - counts[0] - counts[n]))
    return dict(checks=dict(checks), period_histogram=dict(sorted(periods.items())),
                failure_clock_histogram=dict(sorted(failure_clocks.items())),
                construction_work=dict(construction), query_work=dict(queries),
                independent_work=dict(independent), shells=shells,
                certificate_sha256=digest.hexdigest())


def binary_parameters():
    n, time, large = 100003, 10 ** 200 + 12345, 10 ** 120
    x = (0, 1) + (2,) * (n - 3) + (large,)
    construction, queries = Counter(), Counter()
    model = compile_transport(x, construction)
    assert model.period == n * (n - 1)
    model.work = queries
    result = model.power(time)
    # Independent one-zero count: opportunities are 2+qN; exactly the last
    # opportunity in each group of N-1 has the unique label other than 2.
    opportunities = (time - 2) // n + 1
    assert result['observed_one_visits'] == opportunities - opportunities // (n - 1)
    assert model.first_one() == 2
    assert model.time_to(result['endpoint']) == time % model.period
    assert sum(result['endpoint']) == sum(x)
    assert queries['observation_phase_checks'] == n
    assert queries['progression_queries'] == 1
    return dict(width=n, time=str(time), large_occupancy=str(large),
                period=model.period, observed_one_visits=str(result['observed_one_visits']),
                parity=result['parity'], first_one=2,
                endpoint_sha256=sha256(repr(result['endpoint']).encode()).hexdigest(),
                construction_work=dict(construction), query_work=dict(queries),
                reference='one-zero residue formula; no long trajectory constructed')


def relative_phase_control():
    x = (0, 1, 3, 0, 1, 2, 2, 2)
    y = (0, 1, 2, 0, 2, 2, 2, 2)
    model, work = compile_transport(x), Counter()
    assert compile_transport(y) is not None and model.time_to(y) is None
    z = x
    for _ in range(model.period):
        assert z != y
        z = reference(z, work)
    assert z == x
    return dict(source=x, target=y, period=model.period, same_orbit=False,
                reason='same two necklaces, incompatible cargo-shift parity', independent_work=dict(work))


if __name__ == '__main__':
    result = dict(exhaustive=exhaustive(), binary_parameters=binary_parameters(),
                  relative_phase_control=relative_phase_control())
    sources = ('ring_transport.py', 'ring_transport_audit.py', 'test_ring_transport.py',
               'ring_spatial_basin.py', 'ring_dynamics.py', 'arithmetic_return_family.py',
               'bulk_stationary.py', 'test_bulk_stationary.py')
    result['source_sha256'] = {p: sha256(Path(p).read_bytes()).hexdigest() for p in sources}
    path = Path('results/ring-transport.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), checks=result['exhaustive']['checks'],
                          binary_width=result['binary_parameters']['width'],
                          binary_period=result['binary_parameters']['period']), sort_keys=True))
