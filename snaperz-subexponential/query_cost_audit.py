"""Cold hard-query attribution and independent color-one barrier checks."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from color_one_barrier import barrier_cut, color_one
from erasure_profile_audit import CAPS, Reference
from erasure_profiles import Code, Profile
from query_costs import METRICS, QueryCostEngine
from snaperz import states


def audit():
    here = Path(__file__).resolve().parent
    jobs = json.loads((here / 'results/deletion-job-scope.json').read_text())['jobs']
    old = json.loads((here / 'results/erasure-profiles.json').read_text())
    for name, digest in old['source_sha256'].items():
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    scalar = Reference()
    small = Counter()
    for n in range(1, 10):
        for source in states(n):
            small['inputs'] += 1
            cut = barrier_cut(source)
            if cut is None:
                continue
            small['color_one_inputs'] += 1
            prefix, full = list(source[:cut]), list(source)
            scalar.advance(prefix)
            scalar.advance(full)
            assert full[:cut] == prefix and prefix[-1] == 0
            assert barrier_cut(tuple(full)) == cut
            mass = 0
            for k, value in enumerate(prefix, 1):
                mass += value
                assert mass != k or k in (1, cut)
    code16, rest = scalar.code((1,) * 16, 451)
    assert not rest and code16 == tuple(range(436, 452))

    rows = []
    for job, previous in zip(jobs, old['hard_code_controls']):
        source = tuple(job['state'])
        assert source == tuple(previous['source'])
        engine = QueryCostEngine(**CAPS)
        answer = engine.code(source)
        assert isinstance(answer, Code)
        assert list(answer.events[len(source)]) == job['erasure']['deletion_times']
        assert dict(engine.work) == previous['work']
        reference, rest = scalar.code(source, answer.clock)
        assert not rest and reference == answer.events[len(source)]
        row = engine.report(top=20)
        row.update(width=len(source), source=source, erasure_clock=answer.clock)
        categories = {}
        for (kind, x, h), costs in engine.queries.items():
            if not color_one(x):
                continue
            cut = barrier_cut(x)
            category = kind + ('/whole_barrier' if cut == len(x) else '/proper_barrier')
            group = categories.setdefault(category, Counter())
            group['queries'] += 1
            for metric, value in zip(METRICS, costs['exclusive']):
                group[metric] += value
        row['color_one_query_costs'] = categories
        # Verify a dominating full-barrier power independently. This costs
        # exactly its finite horizon, with no assumed period or silence oracle.
        selected = next(q for q in row['top_queries']
                        if q['kind'] == 'power' and q['horizon'] == 435
                        and q['exclusive'][0] == 435
                        and barrier_cut(q['source']) == q['width'])
        x = list(selected['source'])
        cuts = Counter()
        peak = max(x)
        for _ in range(435):
            mass = largest = 0
            for k, value in enumerate(x[:-1], 1):
                mass += value
                if mass == k:
                    largest = k
            cuts[largest] += 1
            scalar.advance(x)
            peak = max(peak, max(x))
            assert x[-1] == 0
        assert tuple(x) == tuple(selected['endpoint'])
        assert set(cuts) <= {0, 1}
        assert selected['visits'] == 0 and not selected['full_events']
        row['representative_barrier_power'] = dict(
            source=selected['source'], endpoint=x, horizon=435,
            largest_proper_cut_histogram=dict(cuts), observed_peak=peak)
        rows.append(row)
        print('checked hard code', len(source), 'long power gates',
              row['groups']['power/>100']['literal_gates'], flush=True)

    sources = ('query_costs.py', 'query_cost_audit.py', 'test_query_costs.py',
               'color_one_barrier.py', 'test_color_one_barrier.py',
               'erasure_profiles.py', 'erasure_profile_audit.py',
               'completion_from_code.py', 'erasure_marginal_clock.py',
               'scalar_counter.py', 'snaperz.py')
    fixtures = ('results/deletion-job-scope.json', 'results/erasure-profiles.json')
    return dict(result='verified diagnostic and permanent-cut theorem',
                engine_caps=CAPS,
                observer_caps=dict(records=1_000_000, selected_operations=100_000_000),
                small_domain=dict(small), all_one_16_code=code16,
                hard_jobs=rows, fresh_reference_work=dict(scalar.work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                               for name in sources},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                                for name in fixtures},
                limitations=[
                    'This observer constructs all baseline queries; it is not an acceleration.',
                    'Observer work is separate; ledgers are selected work, not bit or RAM bounds.',
                    'Final report sorting and serialization are outside the observer ledger.',
                    'Literal overlap includes only direct work in powers longer than 100.',
                    'Different-first-owner counts compare to the first observed owner only.',
                    'Color-one barriers give exact silence and marker profiles, not fast endpoints.',
                    'No subexponential canonical counter or general lower bound is established.'])


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).resolve().parent / 'results/query-costs.json'
    path.write_text(json.dumps(result, indent=2) + '\n')
