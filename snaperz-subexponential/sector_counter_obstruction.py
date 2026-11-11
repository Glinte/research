"""Integer certificates for additive counters on the sector automaton.

The all-width comparison grammar is checked against a lattice generated
by finitely many physical sweep differences. No canonical orbit is used.
"""

from balanced_block_filter_audit import deterministic_sector_model
from binary_sweep_transducer import encode_catalan
from local_score_obstruction import sector
from snaperz import states, sweep
from uniform_dfa_invariants import _grammar, _summaries


def _sum(*vectors):
    return [sum(entries) for entries in zip(*vectors)]


def _scale(a, vector):
    return [a*x for x in vector]


def edge_counts(automaton, physical, start=None):
    current = automaton.start if start is None else start
    counts = [0]*(2*automaton.size)
    for letter in encode_catalan(physical):
        bit = int(letter)
        counts[2*current+bit] += 1
        current = (automaton.one if bit else automaton.zero)[current]
    return current, counts


def sweep_difference(automaton, physical):
    return _sum(edge_counts(automaton, physical)[1], _scale(-1, edge_counts(automaton, sweep(physical))[1]))


def reduce_vector(vector, basis):
    """Integer remainder; every certified pivot is one."""
    remainder = list(vector)
    for row in sorted(basis, key=lambda row: row['pivot']):
        remainder = _sum(remainder, _scale(-remainder[row['pivot']], row['vector']))
    return remainder


def unit_basis(vectors):
    """Build a unit-pivot basis with explicit integer provenance.

    Nonunit remainders are deferred. If they cannot be resolved, return
    inconclusive instead of asserting saturation or dividing over Q.
    """
    basis, pending = [], list(range(len(vectors)))
    while pending:
        later, progress = [], False
        for index in pending:
            vector, combination = list(vectors[index]), [0]*len(vectors)
            combination[index] = 1
            for row in sorted(basis, key=lambda row: row['pivot']):
                multiple = -vector[row['pivot']]
                vector = _sum(vector, _scale(multiple, row['vector']))
                combination = _sum(combination, _scale(multiple, row['combination']))
            if not any(vector):
                continue
            pivot = next(i for i, value in enumerate(vector) if value)
            if abs(vector[pivot]) != 1:
                later.append(index)
                continue
            sign = vector[pivot]
            basis.append({'pivot': pivot, 'vector': _scale(sign, vector),
                          'combination': _scale(sign, combination)})
            progress = True
        if later and not progress:
            return {'status': 'inconclusive', 'basis': basis, 'unresolved_sources': later}
        pending = later
    return {'status': 'complete', 'basis': sorted(basis, key=lambda row: row['pivot'])}


def verify_basis(vectors, basis):
    dimension = len(vectors[0])
    pivots = []
    for row in basis:
        pivot, vector, combination = row['pivot'], row['vector'], row['combination']
        if (type(pivot) is not int or not 0 <= pivot < dimension or
                len(vector) != dimension or len(combination) != len(vectors) or
                any(type(x) is not int for x in vector+combination)):
            raise ValueError('invalid integer basis row')
        if vector[pivot] != 1 or any(vector[:pivot]):
            raise ValueError('basis row must have a unit leading pivot')
        expected = [sum(c*v[i] for c, v in zip(combination, vectors)) for i in range(dimension)]
        if vector != expected:
            raise ValueError('incorrect integer basis provenance')
        pivots.append(pivot)
    if pivots != sorted(set(pivots)):
        raise ValueError('basis pivots must be distinct and ordered')
    if any(any(reduce_vector(v, basis)) for v in vectors):
        raise ValueError('basis omits a source generator')


def reference_machine(automaton, mode):
    """Subtract O_n or (2,0)^(n/2) while reading a width-n Dyck word."""
    if mode not in ('aligned', 'staggered'):
        raise ValueError('aligned or staggered mode required')
    initial = (automaton.start, automaton.start, 0)
    points, ids = [initial], {initial: 0}
    tables, weights = [[], []], [[], []]
    for before, reference, residue in points:
        for bit in (0, 1):
            following = (automaton.one if bit else automaton.zero)[before]
            vector = [0]*(2*automaton.size)
            vector[2*before+bit] += 1
            after = reference
            emitted = ''
            if bit == 0:
                emitted = '10' if mode == 'aligned' else '1100' if residue else ''
            for letter in emitted:
                symbol = int(letter)
                vector[2*after+symbol] -= 1
                after = (automaton.one if symbol else automaton.zero)[after]
            point = (following, after, (residue+(bit == 0)) % 2)
            if point not in ids:
                ids[point] = len(points)
                points.append(point)
            tables[bit].append(ids[point])
            weights[bit].append(vector)
    return {'states': [list(p) for p in points], 'zero': tables[0], 'one': tables[1], 'weights': weights}


def _grammar_vectors(machine, summaries, productions, target):
    weights, one = machine['weights'], machine['one']
    bases = []

    def production_value(start, rule):
        if rule[0] == 0:
            return _sum(weights[1][start], weights[0][one[start]])
        if rule[0] == 1:
            child = rule[1]
            return _sum(weights[1][start], bases[child], weights[0][summaries[child][1]])
        return _sum(bases[rule[1]], bases[rule[2]])

    for start, end, *rule in summaries:
        bases.append(production_value(start, rule))
    roots = [i for i, (start, end, *_) in enumerate(summaries)
             if start == 0 and machine['states'][end][0] == target and machine['states'][end][2] == 0]
    active, pending = set(roots), list(roots)
    for parent in pending:
        for rule in productions[parent]:
            for child in rule[1:]:
                if child not in active:
                    active.add(child)
                    pending.append(child)
    generators = [bases[i] for i in roots]
    for parent in sorted(active):
        start = summaries[parent][0]
        for rule in productions[parent]:
            generators.append(_sum(production_value(start, rule), _scale(-1, bases[parent])))
    return generators, {'accepting_summaries': len(roots), 'active_summaries': len(active),
                         'generators': len(generators),
                         'distinct_nonzero_generators': len({tuple(v) for v in generators if any(v)})}


def compile_comparison(automaton, mode, basis):
    machine = reference_machine(automaton, mode)
    work = {'summary_attempts': 0}
    summaries = _summaries(machine['zero'], machine['one'], 100000, 5000000, work)
    productions, _, count = _grammar(machine['zero'], machine['one'], summaries, 2000000)
    target = automaton.read((1, 1) if mode == 'aligned' else (2, 0))
    generators, report = _grammar_vectors(machine, summaries, productions, target)
    outside = [i for i, v in enumerate(generators) if any(reduce_vector(v, basis))]
    return {'status': 'certified' if not outside else 'inconclusive', 'mode': mode,
            'target': target, 'machine': machine, 'summaries': summaries,
            'outside_generators': outside,
            'work': {**work, **report, 'machine_states': len(machine['states']),
                     'summaries': len(summaries), 'productions': count}}


def verify_comparison(automaton, record, basis):
    if record['status'] != 'certified':
        raise ValueError('a certified comparison is required')
    machine = reference_machine(automaton, record['mode'])
    if machine != record['machine']:
        raise ValueError('incorrect reference machine')
    target = automaton.read((1, 1) if record['mode'] == 'aligned' else (2, 0))
    if target != record['target']:
        raise ValueError('incorrect accepting sector')
    productions, _, count = _grammar(machine['zero'], machine['one'], record['summaries'], 2000000)
    generators, report = _grammar_vectors(machine, record['summaries'], productions, target)
    if any(any(reduce_vector(v, basis)) for v in generators):
        raise ValueError('comparison generator escapes the physical difference lattice')
    return {**report, 'productions': count}


def compile_obstruction(max_source_width=8):
    if type(max_source_width) is not int or max_source_width < 2 or max_source_width % 2:
        raise ValueError('positive even source cutoff of at least two required')
    automaton, _ = deterministic_sector_model()
    sources, enumerated = [], 0
    for width in range(2, max_source_width+1, 2):
        baseline = sweep_difference(automaton, (1,)*width)
        for x in states(width):
            enumerated += 1
            if sector(x) == 0:
                sources.append({'physical': list(x),
                                'vector': _sum(sweep_difference(automaton, x), _scale(-1, baseline))})
    lattice = unit_basis([row['vector'] for row in sources])
    if lattice['status'] != 'complete':
        return {'status': 'inconclusive', 'stage': 'integer basis', 'lattice': lattice}
    comparisons = [compile_comparison(automaton, mode, lattice['basis']) for mode in ('aligned', 'staggered')]
    status = 'certified' if all(row['status'] == 'certified' for row in comparisons) else 'inconclusive'
    return {'status': status, 'minimum_even_width': max_source_width,
            'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
            'sources': sources, 'basis': lattice['basis'], 'comparisons': comparisons,
            'work': {'source_Catalan_states_enumerated': enumerated, 'physical_source_rows': len(sources),
                     'source_sweeps': len(sources)+max_source_width//2,
                     'canonical_orbit_sweeps': 0}}


def verify_obstruction(record):
    if record['status'] != 'certified':
        raise ValueError('a complete obstruction certificate is required')
    automaton, _ = deterministic_sector_model()
    data = {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start}
    if data != record['automaton']:
        raise ValueError('the certified sector automaton is required')
    cutoff = record['minimum_even_width']
    if type(cutoff) is not int or cutoff < 2 or cutoff % 2:
        raise ValueError('invalid width cutoff')
    vectors = []
    for row in record['sources']:
        x = tuple(row['physical'])
        if not x or len(x) % 2 or len(x) > cutoff or sector(x) != 0 or sum(x) != len(x):
            raise ValueError('invalid aligned-sector source')
        if any(type(v) is not int or v < 0 for v in x) or any(sum(x[:k]) < k for k in range(1, len(x)+1)):
            raise ValueError('source is not Catalan')
        if automaton.read(x) != automaton.read((1, 1)) or automaton.read(sweep(x)) != automaton.read((2, 0)):
            raise ValueError('unexpected source sector outputs')
        vector = _sum(sweep_difference(automaton, x), _scale(-1, sweep_difference(automaton, (1,)*len(x))))
        if vector != row['vector']:
            raise ValueError('incorrect physical sweep-difference vector')
        vectors.append(vector)
    verify_basis(vectors, record['basis'])
    if sorted(row['mode'] for row in record['comparisons']) != ['aligned', 'staggered']:
        raise ValueError('both reference comparisons are required')
    reports = [verify_comparison(automaton, row, record['basis']) for row in record['comparisons']]
    return {'minimum_even_width': cutoff, 'integer_rank': len(record['basis']),
            'physical_sources': len(vectors), 'comparisons': reports}
