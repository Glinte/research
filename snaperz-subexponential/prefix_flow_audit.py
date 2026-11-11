"""Audit prefix-flow shortcuts without simulating large canonical laps."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from canonical_period_bounds import prefix_bounds
from prefix_flow_shortcut import (build_shortcut, shortcut_parameters,
                                 small_root_period, verify_shortcut)


def flow_statistics(certificate):
    k = certificate['prefix_width']
    edges = Counter((tuple(row['before'][:k]), tuple(row['after'][:k]))
                    for row in certificate['edges'])
    incoming, outgoing = Counter(), Counter()
    for (source, target), amount in edges.items():
        outgoing[source] += amount
        incoming[target] += amount
    assert incoming == outgoing
    root = (certificate['width'],)+(0,)*(k-1)
    assert outgoing[root] == 1
    return {'vertices_used': len(outgoing), 'distinct_edges_used': len(edges),
            'integer_flow_mass': sum(edges.values()), 'root_outflow': outgoing[root],
            'every_vertex_balanced': True}


def audit():
    started, rows, work = time.monotonic(), [], Counter()
    for k in range(1, 17):
        period = small_root_period(k+1)
        work['parameter_discovery_sweeps'] += period
        work['parameter_discovery_gates'] += period*k
        threshold = max(k+2, period-k+2)
        for n in [threshold, threshold+5]+([1000] if k == 16 else []):
            cert = build_shortcut(n, k)
            verified = verify_shortcut(cert)
            assert cert['certified_shorter_by_elementary_bound']
            flow = flow_statistics(cert)
            assert flow['integer_flow_mass'] == cert['abstract_walk_length']
            for name, value in cert['construction_work'].items():
                work['constructor_'+name] += value
            for name, value in verified.items():
                if name.endswith(('sweeps', 'gates', 'replays')):
                    work['verifier_'+name] += value
            digest = hashlib.sha256(json.dumps(cert['edges']).encode()).hexdigest()
            rows.append({key: value for key, value in cert.items() if key != 'edges'}
                        | {'verification': verified, 'flow': flow,
                           'edge_witness_sha256': digest,
                           'large_period_not_computed': True})
        print('Verified all-width shortcut instances for prefix', k, flush=True)

    finite = []
    for n in range(3, 14):
        actual = small_root_period(n)
        work['small_comparison_period_sweeps'] += actual
        work['small_comparison_period_gates'] += actual*(n-1)
        for k in range(1, min(n, 6)):
            period = small_root_period(k+1)
            work['graph_parameter_sweeps'] += period
            work['graph_parameter_gates'] += period*k
            params = shortcut_parameters(n, k, period)
            graph = prefix_bounds(n, k)
            assert graph['status'] == 'closed'
            assert graph['abstract_shortest_return'] <= params['abstract_walk_length']
            assert graph['abstract_shortest_return'] <= actual
            if k <= 2:
                assert graph['abstract_shortest_return'] == n+2*(k == 2)
            work['comparison_graph_nodes'] += graph['abstract_nodes']
            work['comparison_graph_edges'] += graph['abstract_edges']
            finite.append({'width': n, 'prefix_width': k, 'actual_period': actual,
                           'constructed_walk': params['abstract_walk_length'],
                           'exact_shortest_prefix_return': graph['abstract_shortest_return'],
                           'graph_nodes': graph['abstract_nodes'],
                           'graph_edges': graph['abstract_edges']})

    # A larger known instance illustrates the gap, with a fresh physical
    # lap charged separately. It is not used in the all-width proof.
    cert = build_shortcut(50, 16)
    verified = verify_shortcut(cert)
    actual = small_root_period(50)
    assert cert['abstract_walk_length'] == 500 and actual == 439822
    selected = {key: value for key, value in cert.items() if key != 'edges'}
    selected.update({'verification': verified, 'flow': flow_statistics(cert),
                     'actual_period': actual, 'independent_period_sweeps': actual,
                     'independent_period_gates': 49*actual,
                     'strictly_below_computed_period': cert['abstract_walk_length'] < actual})

    base = Path(__file__).parent
    sources = ['prefix_flow_shortcut.py', 'prefix_flow_audit.py',
               'canonical_period_bounds.py', 'arithmetic_return_family.py',
               'snaperz.py', 'sixteen_section.py']
    return {'status': 'verified', 'all_width_certificate_instances': rows,
            'finite_graph_comparisons': finite, 'selected_width_50': selected,
            'principal_work_except_selected_instance': dict(work),
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                              for name in sources},
            'elapsed_seconds': time.monotonic()-started,
            'limitations': [
                'The shortcut is a circulation of prefix observations, not a physical full-state trajectory.',
                'Every edge witness is erodible by its checked canonical/root-append construction; no large erasure trajectory is simulated.',
                'Fixed-prefix failure uses the proved 2n-2 lower bound and does not assume exponential period growth.',
                'Infinitely many failures with two hidden cells are proved, not asserted at every width.',
                'The obstruction concerns prefix-flow relaxations and explicit positive-clock shortest-return graphs, not general static counting.',
                'Principal operation counts omit hashing, tuple handling, and validation costs; they are not a bit-complexity bound.']}


if __name__ == '__main__':
    result = audit()
    target = Path(__file__).with_name('results')/'prefix-flow-obstruction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print('Wrote', target, flush=True)
