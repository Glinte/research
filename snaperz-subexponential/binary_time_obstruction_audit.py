"""Charged finite controls for binary-time bounds and single-lap diagrams.

The diagrams are built from complete literal orbits. This is an oracle
representation experiment, not a period-discovery algorithm.
"""

from collections import Counter
import hashlib
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_time_obstruction import (cross_query, is_prime_trial, parameters,
                                     power_two_return)


class TimeDiagram:
    """Reduced multi-terminal diagrams with sharing across physical columns.

    Negative ids are terminals: -1 is outside the supplied lap, and
    -(a+2) is occupancy a. Nonnegative ids index (input level, low, high).
    Only internal nodes are included in the reported node count.
    """

    def __init__(self, period, order):
        if period < 1 or order not in ('msb', 'lsb'):
            raise ValueError('positive period and msb/lsb order required')
        self.period = period
        self.dimensions = (period - 1).bit_length()
        self.order = order
        self.nodes, self.roots, self.intern = [], [], {}
        self.work = Counter()

    def append_column(self, column, cap=None):
        if len(column) != self.period:
            raise ValueError('one complete lap required')
        values = [-(a + 2) if cap is None else -(min(a, cap) + 2) for a in column]
        padding = (1 << self.dimensions) - len(values)
        values.extend([-1] * padding)
        self.work['observed_column_entries'] += len(column)
        self.work['padding_entries'] += padding
        for level in range(self.dimensions - 1, -1, -1):
            half, following = len(values) // 2, []
            for j in range(half):
                if self.order == 'msb':
                    low, high = values[2*j], values[2*j + 1]
                else:
                    low, high = values[j], values[j + half]
                self.work['node_attempts'] += 1
                if low == high:
                    following.append(low)
                    continue
                self.work['intern_lookups'] += 1
                key = (level, low, high)
                node = self.intern.get(key)
                if node is None:
                    node = len(self.nodes)
                    self.intern[key] = node
                    self.nodes.append(key)
                following.append(node)
            values = following
        self.roots.append(values[0])

    def evaluate(self, column, time):
        if not 0 <= time < 1 << self.dimensions:
            raise ValueError('time outside the padded table')
        node = self.roots[column]
        while node >= 0:
            level, low, high = self.nodes[node]
            bit = self.dimensions - level - 1 if self.order == 'msb' else level
            node = high if (time >> bit) & 1 else low
            self.work['validation_node_reads'] += 1
        return -node - 2

    def reachable_count(self):
        seen, stack = bytearray(len(self.nodes)), list(self.roots)
        while stack:
            node = stack.pop()
            if node < 0 or seen[node]:
                continue
            seen[node] = 1
            _, low, high = self.nodes[node]
            stack.extend((low, high))
            self.work['reachability_node_reads'] += 1
        return sum(seen)


def literal_columns(width, max_sweeps=1_000_000):
    """Discover the primitive root period by literal inverse simulation."""
    if not 1 <= width <= 255:
        raise ValueError('byte columns require 1 <= width <= 255')
    root = (width,) + (0,) * (width - 1)
    state, columns = root, [bytearray() for _ in root]
    for elapsed in range(1, max_sweeps + 1):
        for column, value in zip(columns, state):
            column.append(value)
        state = inverse_sweep(state)
        if state == root:
            return columns, {'literal_inverse_sweeps': elapsed,
                             'literal_inverse_gates': elapsed * (width - 1),
                             'stored_occupancy_bytes': elapsed * width}
    raise ValueError('literal orbit exceeded the declared sweep limit')


def diagram_record(columns, order, cap=None):
    period = len(columns[0])
    diagram = TimeDiagram(period, order)
    for column in columns:
        diagram.append_column(column, cap)
    reachable = diagram.reachable_count()
    assert reachable == len(diagram.nodes)
    # Construction is exact by induction; this is a separately charged sample
    # of its evaluator, not an exhaustive validation of a large orbit table.
    padded = 1 << diagram.dimensions
    times = {0, period - 1, padded - 1}
    times.update(i * (padded - 1) // 256 for i in range(257))
    for i, column in enumerate(columns):
        for time in sorted(times):
            expected = -1 if time >= period else column[time]
            if cap is not None and expected >= 0:
                expected = min(expected, cap)
            assert diagram.evaluate(i, time) == expected
    return {'digit_order': order, 'occupancy_cap': cap, 'input_bits': diagram.dimensions,
            'reachable_internal_nodes': reachable, 'nodes_per_period': reachable / period,
            'column_roots': len(columns), 'sampled_query_times_per_column': len(times),
            'work': dict(diagram.work)}


def canonical_bounds():
    path = Path(__file__).with_name('results') / 'inverse-silence-counting.json'
    raw = path.read_bytes()
    rows = []
    for record in json.loads(raw)['scalar_fibre_coverage']:
        if record['status'] != 'complete':
            continue
        period = record['period']
        p = parameters(period)
        q = p['coprime_part']
        indices = sorted({0, q // 2, q - 1})
        checks = []
        for i in indices:
            for j in indices:
                time = cross_query(period, i, j)
                assert (time % period == 0) == (i == j)
                checks.append({'row': i, 'column': j, 'time': time, 'returns': i == j})
        prime = is_prime_trial(q)
        rows.append({'width': record['width'], 'reference_period': period,
                     'odd_part': q, 'odd_part_is_prime': prime,
                     'return_width_lower_bound_every_field': q,
                     'head_width_lower_bound_characteristic_zero': q if prime else None,
                     'witness_input_bits': p['prefix_digits'] + p['suffix_digits'],
                     'maximum_cross_query_bound': p['maximum_cross_query'],
                     'sampled_identity_entries': checks})
    return {'source': path.name, 'source_sha256': hashlib.sha256(raw).hexdigest(),
            'label_status': 'verified periods reused; no period discovery in this component',
            'new_physical_sweeps': 0, 'primality_method': 'exact trial division through sqrt(q)',
            'bounds': rows}


def audit(progress=None):
    bounds = canonical_bounds()
    known = {row['width']: row['reference_period'] for row in bounds['bounds']}
    rows = []
    for width in (16, 28, 31, 35, 50):
        columns, work = literal_columns(width)
        period = len(columns[0])
        if width in known:
            assert period == known[width]
        digest = hashlib.sha256()
        for column in columns:
            digest.update(column)
        diagrams = []
        for cap in ((None, 1, 2) if width == 50 else (None,)):
            for order in ('lsb', 'msb'):
                record = diagram_record(columns, order, cap)
                diagrams.append(record)
                if progress:
                    progress(width, cap, order, record['reachable_internal_nodes'])
        rows.append({'width': width, 'period': period, 'direction': 'inverse',
                     'columns_sha256': digest.hexdigest(), 'literal_generation_work': work,
                     'diagrams': diagrams})
    controls = []
    for exponent in (10, 100, 1000):
        assert power_two_return((1,) + (0,) * exponent, exponent)
        assert not power_two_return((1,) + (0,) * (exponent - 1), exponent)
        controls.append({'period_bit_length': exponent + 1, 'odd_part': 1,
                         'explicit_dfa_states': exponent + 1,
                         'power_of_two_accepted_and_half_rejected': True})
    return {'scope': 'explicit digit model bounds and finite one-lap oracle diagrams',
            'canonical_bounds': bounds, 'power_of_two_positive_controls': controls,
            'single_lap_column_experiment': {
                'scope': 'one lap only; not subject to the multiple-lap residue theorem',
                'outside_lap_value': -1, 'sharing': 'global across cells within each cap/order build',
                'node_counts_exclude': 'terminals, roots, and stored occupancy tables',
                'widths': rows},
            'limitations': [
                'full orbit traversal is charged before any column diagram is built',
                'finite diagram sizes prove no all-width lower bound',
                'the odd part of the canonical period has no proved exponential growth',
                'implicit arithmetic and nonlinear models are not excluded',
                'no subexponential counting algorithm has been obtained']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(lambda n, cap, order, nodes:
                   print(f'width={n} cap={cap} order={order} nodes={nodes}', flush=True))
    Path(args.output).write_text(json.dumps(result, indent=2) + '\n')
