"""Loop marker analysis and a paid inverse-tail exit for completion counting."""

from arithmetic_return_family import inverse_sweep
from completion_from_code import catalan, completion_from_code
from erasure_marginal_clock import natural


def balanced_lengths(state):
    mass = 0
    result = [0]
    for length, value in enumerate(state, 1):
        mass += value
        if mass == length:
            result.append(length)
    return tuple(result)


def cycle_marker_maps(cycle, work=None):
    """All phase maps of a supplied actual cycle, with no additional sweeps.

    Prefix/suffix composition avoids replaying a lap separately per phase.
    Constructing and certifying the input cycle is the caller's paid work.
    Results are (phase, balanced physical lengths, remaining lengths).
    """
    if not cycle:
        raise ValueError('a nonempty ordinary cycle is required')
    if work is None:
        work = {}

    def charge(key, amount):
        work[key] = work.get(key, 0) + amount

    labels = [balanced_lengths(x) for x in cycle]
    charge('prefix_scan_coordinates', sum(map(len, cycle)))
    edges = []
    for phase, lengths in enumerate(labels):
        after = cycle[(phase + 1) % len(cycle)]
        edge = {k: k - int(k > 0 and after[k - 1] > 0) for k in lengths}
        edges.append(edge)
        charge('marker_edge_entries', len(edge))
    prefix = [dict(zip(labels[0], labels[0]))]
    for edge in edges:
        prefix.append({k: edge[value] for k, value in prefix[-1].items()})
        charge('prefix_composition_entries', len(prefix[-1]))
    suffix = dict(zip(labels[0], labels[0]))
    base_entries = sum(map(len, edges)) + sum(map(len, prefix))
    for phase in reversed(range(len(cycle))):
        suffix = {k: suffix[value] for k, value in edges[phase].items()}
        charge('suffix_composition_entries', len(suffix))
        result = tuple(prefix[phase][suffix[k]] for k in labels[phase])
        charge('loop_composition_entries', len(result))
        work['peak_map_entries'] = max(work.get('peak_map_entries', 0),
                                       base_entries + len(suffix) + len(result))
        yield phase, labels[phase], result


def root_tail_match(width, endpoint):
    natural(width, 'width', 1)
    endpoint = catalan(endpoint)
    if len(endpoint) != width:
        raise ValueError('endpoint width does not match the root')
    current = (width,) + (0,) * (width - 1)
    work = {'inverse_sweeps': 0, 'inverse_gates': 0,
            'comparisons': 0, 'comparison_coordinates': 0,
            'constructed_coordinates': width}
    for backward in range(width):
        work['comparisons'] += 1
        work['comparison_coordinates'] += width  # an explicit upper charge
        if endpoint == current:
            return {'status': 'match', 'backward_steps': backward, 'work': work}
        if backward < width - 1:
            current = inverse_sweep(current)
            work['inverse_sweeps'] += 1
            work['inverse_gates'] += width - 1
            work['constructed_coordinates'] += width
    return {'status': 'not_in_root_tail', 'work': work}


def count_tail_first(width, erasure_sweep_cap=2_000_000,
                     assembly_sweep_cap=1_000_000, retain_jumps=False):
    """Complete exact counter, reusing its seed when the tail test fails."""
    natural(width, 'width', 1)
    natural(erasure_sweep_cap, 'erasure_sweep_cap')
    natural(assembly_sweep_cap, 'assembly_sweep_cap')
    if type(retain_jumps) is not bool:
        raise ValueError('retain_jumps must be Boolean')
    work = {'erasure_sweeps': 0, 'erasure_gates': 0,
            'assembly_sweeps': 0, 'assembly_gates': 0,
            'completion_queries': 0, 'code_coordinates': 0,
            'cycle_skipped_sweeps': 0, 'empty_wait_sweeps': 0,
            'tail_inverse_sweeps': 0, 'tail_inverse_gates': 0,
            'tail_comparisons': 0, 'tail_comparison_coordinates': 0,
            'tail_constructed_coordinates': 0}
    jumps = []

    def query(state):
        answer = completion_from_code(state,
            erasure_sweep_cap - work['erasure_sweeps'],
            assembly_sweep_cap - work['assembly_sweeps'])
        work['completion_queries'] += 1
        erasure = answer['code_construction']['work']
        work['erasure_sweeps'] += erasure['sweeps']
        work['erasure_gates'] += erasure['gates']
        work['code_coordinates'] += erasure['event_coordinates']
        if 'assembly' in answer:
            assembly = answer['assembly']['work']
            work['assembly_sweeps'] += assembly['sweeps']
            work['assembly_gates'] += assembly['gates']
            for key in ('cycle_skipped_sweeps', 'empty_wait_sweeps'):
                work[key] += assembly[key]
        return answer

    root = (width,) + (0,) * (width - 1)
    seed = query(root)
    tail = None

    def record(status, **fields):
        result = {'status': status, 'width': width, 'seed': seed,
                  'work': dict(work), **fields}
        if tail is not None:
            result['tail_test'] = tail
        if retain_jumps:
            result['jumps'] = list(jumps)
        return result

    def complete(period, visits, branch):
        epsilon = visits % 2 if width >= 2 else 0
        return record('complete', branch=branch, period=period,
                      terminal_visits=visits, epsilon=epsilon,
                      pulses=(1 + epsilon) * period - width + 1)

    if seed['status'] != 'complete':
        return record(seed['status'])
    tail = root_tail_match(width, seed['state'])
    for key, value in tail['work'].items():
        work['tail_' + key] += value
    if tail['status'] == 'match':
        period = seed['clock'] + tail['backward_steps']
        return complete(period, seed['terminal_visits'], 'single_completion')

    anchor = current = seed['state']
    clock = visits = 0
    while True:
        jump = query(current)
        if jump['status'] != 'complete':
            return record(jump['status'], incomplete_query=jump)
        if retain_jumps:
            jumps.append(jump)
        clock += jump['clock']
        visits += jump['terminal_visits']
        current = jump['state']
        if current == anchor:
            assert work['erasure_sweeps'] == clock + seed['clock']
            return complete(clock, visits, 'completion_cycle')
