"""Charged exact audits of unordered summaries, including a saved long wait."""

from collections import Counter, deque
import hashlib
import json
from math import gcd
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from histogram_obstruction import (canonical_alias, completion_path, histogram,
                                   interior_pair, root, section_pair)
from scalar_fibre_audit import timer_collapse
from snaperz import states, sweep
from template_synthesis import prefix_color


def first_hit(state, limit, work):
    for elapsed in range(1, limit + 1):
        state = inverse_sweep(state)
        work['inverse_clock_sweeps'] += 1
        work['inverse_clock_gates'] += len(state) - 1
        if state[-1] == 1:
            return elapsed, state
    return None, state


def reachable(edges, initial):
    seen, queue = {initial}, [initial]
    while queue:
        for target in edges[queue.pop()]:
            if target not in seen:
                seen.add(target)
                queue.append(target)
    return seen


def deterministic_classes(edges, work):
    """Least identification making each node's successor class unique."""
    parent = list(range(len(edges)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    changed = True
    while changed:
        changed, following = False, {}
        work['factor_constraint_passes'] += 1
        for source, targets in enumerate(edges):
            for target in targets:
                work['factor_edge_constraints'] += 1
                source, target = find(source), find(target)
                if source not in following:
                    following[source] = target
                else:
                    a, b = find(following[source]), find(target)
                    if a != b:
                        parent[b] = a
                        changed = True
    classes = {find(i) for i in range(len(edges))}
    # Verify closure independently after the iterative identifications.
    successors = {}
    for source, targets in enumerate(edges):
        successors.setdefault(find(source), set()).update(find(t) for t in targets)
    assert all(len(targets) == 1 for targets in successors.values())
    return len(classes)


def quotient_audit(max_width=10):
    rows, work = [], Counter()
    for n in range(1, max_width + 1):
        catalogue = list(states(n))
        labels = sorted({histogram(x) for x in catalogue})
        index = {h: i for i, h in enumerate(labels)}
        edges, reverse = [set() for _ in labels], [set() for _ in labels]
        for x in catalogue:
            y = sweep(x)
            work['catalogue_forward_sweeps'] += 1
            work['catalogue_forward_gates'] += n - 1
            a, b = index[histogram(x)], index[histogram(y)]
            edges[a].add(b)
            reverse[b].add(a)
        r = index[(n,)]
        assert len(reachable(edges, r)) == len(reachable(reverse, r)) == len(labels)
        queue, seen, shortest = deque([(r, 0)]), {r}, None
        while queue and shortest is None:
            source, distance = queue.popleft()
            for target in edges[source]:
                if target == r:
                    shortest = distance + 1
                    break
                if target not in seen:
                    seen.add(target)
                    queue.append((target, distance + 1))
        classes = deterministic_classes(edges, work)
        assert classes == (2 if n == 2 else 1)
        assert shortest == (1 if n == 1 else 2)
        rows.append({'width': n, 'catalan_states': len(catalogue), 'histograms': len(labels),
                     'distinct_quotient_edges': sum(map(len, edges)),
                     'root_reachable_histograms': len(labels),
                     'lifted_upper_bound': len(catalogue), 'shortest_abstract_root_return': shortest,
                     'coarsest_autonomous_factor_classes': classes})
    return {'widths': rows, 'work': dict(work), 'domain': 'all Catalan states'}


def partitions(n, largest=None):
    if not n:
        yield ()
    else:
        for a in range(min(n, largest if largest is not None else n), 0, -1):
            for rest in partitions(n - a, a):
                yield (a,) + rest


def completion_audit(max_width=18):
    rows, work = [], Counter()
    for n in range(1, max_width + 1):
        count = 0
        for parts in partitions(n):
            path = completion_path(parts, work)
            assert path[0] == parts and path[-1] == (1,) * n
            assert len(path) - 1 == n - len(parts)
            count += 1
        rows.append({'width': n, 'partitions_checked': count})
    return {'widths': rows, 'work': dict(work),
            'scope': 'resampled histogram paths, not physical orbit acceleration'}


def canonical_audit():
    rows, work = [], Counter()
    for n in (*range(3, 65), 100, 256, 1000):
        a, b = canonical_alias(n)
        assert a == sweep(root(n)) and b == inverse_sweep(root(n))
        work['alias_edge_sweeps'] += 2
        work['alias_edge_gates'] += 2 * (n - 1)
        assert histogram(a) == histogram(b)
        qa, _ = first_hit(a, n, work)
        qb, _ = first_hit(b, n, work)
        assert (qa, qb) == (n, n - 2)
        rows.append({'width': n, 'equal_histogram': (n - 1, 1),
                     'inverse_waits': (qa, qb), 'latent_period_divides': 2})
    finite_factors = []
    for n in range(1, 25):
        x, r, seen, elapsed, divisor = root(n), root(n), {}, 0, 0
        while not elapsed or x != r:
            h = histogram(x)
            if h in seen:
                divisor = gcd(divisor, elapsed - seen[h])
            else:
                seen[h] = elapsed
            x = sweep(x)
            elapsed += 1
            work['finite_factor_forward_sweeps'] += 1
            work['finite_factor_forward_gates'] += n - 1
        divisor = gcd(divisor, elapsed)
        assert divisor <= 2
        finite_factors.append({'width': n, 'primitive_period': elapsed,
                               'visited_histograms': len(seen),
                               'largest_histogram_factor_period': divisor})
    return {'alias_and_clock_checks': rows, 'finite_exact_factors': finite_factors,
            'work': dict(work),
            'finite_factor_method': 'gcd of period and all equal-histogram phase differences'}


def clock_pair_audit():
    rows, work = [], Counter()
    for k in (0, 4, 17, 128):
        prefix = root(k) if k else ()
        for m in (*range(4, 41), 64, 100, 256, 1000):
            a, b = interior_pair(m, prefix)
            assert histogram(a) == histogram(b)
            assert a[:k] == b[:k] == prefix and a[-1] == b[-1] == 0
            assert prefix_color(a[:3]) == prefix_color(b[:3]) == 0
            assert second_color(a) == second_color(b) == 0
            qa, _ = first_hit(a, m, work)
            qb, _ = first_hit(b, m, work)
            assert (qa, qb) == (1, m - 1)
            row = {'prefix_width': k, 'm': m, 'interior_width': len(a),
                   'interior_waits': (qa, qb), 'approximation_factor_squared_at_least': m - 1}
            if m >= 6:
                a, b = section_pair(m, prefix)
                assert histogram(a) == histogram(b)
                assert a[:k] == b[:k] == prefix and a[-1] == b[-1] == 1
                assert prefix_color(a[:3]) == prefix_color(b[:3]) == 0
                assert second_color(a) == second_color(b) == 0
                qa, _ = first_hit(a, 9, work)
                qb, _ = first_hit(b, 9, work)
                assert (qa, qb) == (9, 4)
                row.update({'section_width': len(a), 'section_clocks': (qa, qb)})
            rows.append(row)
    return {'pairs': rows, 'work': dict(work),
            'membership_proof': 'all inputs are root concatenations; no membership traversal'}


def unique_orders(parts):
    counts = Counter(parts)

    def visit(prefix):
        if len(prefix) == len(parts):
            yield prefix
        for a in sorted(counts):
            if counts[a]:
                counts[a] -= 1
                yield from visit(prefix + (a,))
                counts[a] += 1

    yield from visit(())


def saved_wait_audit(column_path=None):
    """Bounded root-block rearrangements; preserve prefix, histogram, L, r."""
    path = Path(__file__).with_name('results') / 'scalar-fibre-audit.json'
    raw = path.read_bytes()
    records = json.loads(raw)['normalized_canonical_exceptions']['records']
    rows, work, selected = [], Counter(), None
    for record, cut in zip(records, (30, 34, 34)):
        target, trailing = tuple(record['target']), record['trailing_ones']
        assert sum(target[:cut]) == cut
        parts = tuple(a for a in target[cut:-trailing] if a)
        candidates = []
        for ordered in unique_orders(parts):
            work['distinct_part_orders_generated'] += 1
            if ordered[-1] == 1:
                continue
            candidate = target[:cut] + tuple(v for a in ordered for v in root(a)) + (1,) * trailing
            work['candidate_coordinates_written'] += len(candidate)
            assert histogram(candidate) == histogram(target)
            assert candidate[:cut] == target[:cut] and candidate[-trailing - 1] == 0
            assert prefix_color(candidate[:3]) == second_color(candidate) == 0
            deficit = timer_collapse(candidate, work)
            row = {'root_order': ordered, 'suffix_deficit': deficit,
                   'same_deficit': deficit == record['suffix_deficit']}
            if row['same_deficit']:
                clock, endpoint = first_hit(candidate, 10000, work)
                row.update({'clock': clock, 'status': 'complete' if clock is not None else 'clock_limit',
                            'limit': 10000})
                if cut == 30 and clock is not None and (selected is None or clock < selected['alternative_clock']):
                    selected = {'original_state': target, 'alternative_state': candidate,
                                'common_prefix_width': cut, 'trailing_ones': trailing,
                                'suffix_deficit': deficit, 'source_clock': record['reference_clock'],
                                'alternative_clock': clock, 'root_order': ordered,
                                'alternative_endpoint': endpoint}
            candidates.append(row)
        rows.append({'source_clock': record['reference_clock'], 'retained_prefix_width': cut,
                     'trailing_ones': trailing, 'reference_deficit': record['suffix_deficit'],
                     'candidates': candidates})
    assert selected is not None and selected['alternative_clock'] == 16
    # Independent forward endpoint replay of the selected short clock.
    endpoint = selected['alternative_endpoint']
    for _ in range(selected['alternative_clock']):
        endpoint = sweep(endpoint)
        work['selected_forward_replay_sweeps'] += 1
        work['selected_forward_replay_gates'] += len(endpoint) - 1
    assert endpoint == selected['alternative_state']
    assert timer_collapse(selected['original_state'], work) == selected['suffix_deficit']
    # Reuse a digest-checked complete canonical table if supplied. The default
    # reproduction builds that table afresh and records its full discovery cost.
    table_source = path.with_name('binary-time-obstruction.json')
    table_source_raw = table_source.read_bytes()
    table_record = next(row for row in json.loads(table_source_raw)['single_lap_column_experiment']['widths']
                        if row['width'] == len(selected['original_state']))
    if column_path is None:
        from binary_time_obstruction_audit import literal_columns
        columns, table_work = literal_columns(table_record['width'])
        table = b''.join(columns)
        table_status = 'fresh literal orbit discovery'
    else:
        table = Path(column_path).read_bytes()
        table_work = {'new_literal_inverse_sweeps': 0,
                      'reused_discovery_work': table_record['literal_generation_work']}
        table_status = 'digest-checked previously verified canonical columns reused'
    period = table_record['period']
    assert len(table) == table_record['width'] * period
    assert hashlib.sha256(table).hexdigest() == table_record['columns_sha256']
    phases = []
    for state in (selected['original_state'], selected['alternative_state']):
        candidates = list(range(period))
        for i, a in enumerate(state):
            work['canonical_table_cell_reads'] += len(candidates)
            candidates = [t for t in candidates if table[i * period + t] == a]
            if not candidates:
                break
        phases.append(candidates)
    assert len(phases[0]) == 1 and phases[1] == []
    source_phase = phases[0][0]
    last_offset = (table_record['width'] - 1) * period
    for clock in range(1, period + 1):
        work['canonical_table_clock_reads'] += 1
        if table[last_offset + (source_phase + clock) % period] == 1:
            break
    assert clock == selected['source_clock']
    selected['canonical_inverse_phases'] = {'original': phases[0], 'alternative': phases[1]}
    selected['source_clock_verified_from_canonical_table'] = clock
    return {'source': path.name, 'source_sha256': hashlib.sha256(raw).hexdigest(),
            'source_clocks': 'saved labels rechecked against the canonical table; generation/reuse charged below',
            'membership_proof': 'retain a balanced prefix of a canonical erodible state; append only roots',
            'canonical_status': 'selected source canonical; selected alternative verified not on that root cycle',
            'canonical_table': {'status': table_status, 'work': table_work,
                                'source': table_source.name,
                                'source_sha256': hashlib.sha256(table_source_raw).hexdigest(),
                                'columns_sha256': table_record['columns_sha256']},
            'bounded_search': rows, 'selected_collision': selected, 'work': dict(work),
            'scope': 'no claim that the selected root order is a general rule or optimal rearrangement'}


def audit(column_path=None):
    return {'scope': 'unordered-summary information bounds, not a general counting-time bound',
            'full_domain_quotient': quotient_audit(), 'completion_paths': completion_audit(),
            'canonical_controls': canonical_audit(), 'erodible_clock_pairs': clock_pair_audit(),
            'actual_long_wait_collision': saved_wait_audit(column_path),
            'limitations': ['ordered features, histories, and arithmetic transformations remain open',
                            'the full-domain collapse proof does not establish collapse on E_n',
                            'the root-block clock pairs are not asserted canonical',
                            'no subexponential counter or exponential canonical-period growth is proved']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--canonical-columns', help='optional digest-checked width-50 column table')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.canonical_columns), indent=2) + '\n')
