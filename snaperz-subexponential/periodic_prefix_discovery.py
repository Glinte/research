"""Bounded discovery diagnostic; separate from cold counter construction."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from color_floor_profiles import ColorFloorEngine
from erasure_profile_audit import CAPS
from erasure_profiles import Code
from query_costs import QueryCostEngine
from scalar_counter import _advance


class ObservedFloorEngine(QueryCostEngine, ColorFloorEngine):
    pass


def audit():
    here = Path(__file__).resolve().parent
    fixtures = json.loads((here / 'results/deletion-job-scope.json').read_text())
    previous = json.loads((here / 'results/color-floor-profiles.json').read_text())
    observed, probes, work = [], [], Counter()
    for job, old in zip(fixtures['jobs'], previous['hard_code_controls']):
        source = tuple(job['state'])
        engine = ObservedFloorEngine(**CAPS)
        code = engine.code(source)
        assert isinstance(code, Code) and list(code.events[len(source)]) == job['erasure']['deletion_times']
        assert dict(engine.work) == old['work']
        report = engine.report(top=12)
        report.update(source=source, width=len(source))
        observed.append(report)
        for query in report['top_queries']:
            if query['kind'] != 'power' or query['horizon'] < 100:
                continue
            word, rows = query['source'], []
            for k in range(2, len(word)):
                mass = sum(word[:k])
                if word[k - 1] != 0 or mass > 1 + (k - 1) * (k - 2) // 2:
                    continue
                root = word[:k]
                current, status, first = list(root), 'cap', None
                for t in range(1, 1001):
                    _advance(current)
                    work['sweeps'] += 1
                    work['gates'] += k - 1
                    if current[-1] != 0:
                        status, first = 'leak', t
                        break
                    if tuple(current) == root:
                        status, first = 'silent', t
                        break
                rows.append(dict(cut=k, mass=mass, surplus=mass - k, status=status, time=first))
            probes.append(dict(job_width=len(source), source=word,
                               horizon=query['horizon'], prefixes=rows))
    names = ('periodic_prefix_discovery.py', 'query_costs.py', 'color_floor_profiles.py',
             'erasure_profiles.py', 'scalar_counter.py', 'snaperz.py')
    fixture_names = ('results/deletion-job-scope.json', 'results/color-floor-profiles.json')
    return dict(scope='Exploratory input selection; no supplied table is used by the cold counter',
                top_queries_per_job=12, isolated_prefix_sweep_cap=1000,
                observed_joint_floor_jobs=observed, isolated_prefix_probes=probes,
                isolated_prefix_work=dict(work),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in names},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in fixture_names})


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/periodic-prefix-discovery.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print(result['isolated_prefix_work'])
