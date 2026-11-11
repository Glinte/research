"""Exact finite controls for the stateless streaming-rotor obstruction.

No Snaperz simulator is constructed. Equal aggregate input codes imply
equal aggregate traffic, not equal per-frame outputs. See the proof note.
"""

from math import comb, prod

from arrival_threshold import SwitchGraph


def run_word(graph, initial, frames, max_tokens=10000, max_steps=1000000):
    """Route explicit small batches, retaining bits and exact port counts.

    A frame injects a nonnegative vector indexed by graph vertices. Tokens
    are routed one at a time in vertex order. Exact per-token loop detection
    distinguishes nontermination from the global work cap. Returned memory
    and counts cover completed frames only; attempted work includes a
    partially executed failed frame. This is a reference simulation.
    tokens_completed counts completed token routes, including any in an
    unfinished frame; it is a work counter, not a completed-frame output.
    """
    size = len(graph.even)
    frames = tuple(tuple(frame) for frame in frames)
    if (type(initial) is not int or not 0 <= initial < 1 << size
            or type(max_tokens) is not int or max_tokens < 0
            or type(max_steps) is not int or max_steps < 0
            or any(len(frame) != size or any(type(c) is not int or c < 0 for c in frame)
                   for frame in frames)):
        raise ValueError('valid memory, nonnegative integer batches, and caps required')
    total_tokens = sum(map(sum, frames))
    phase = initial
    final_completed = initial
    steps = routed = 0
    completed = []
    totals = [[0]*size, [0]*size]
    exits = [0, 0]

    def result(status, reason=None):
        return {'status': status, 'reason': reason, 'phase_after_completed_frames': final_completed,
                'frames_completed': len(completed), 'frames': completed,
                'even_counts': tuple(totals[0]), 'odd_counts': tuple(totals[1]),
                'exit_counts': tuple(exits), 'rotor_steps': steps,
                'tokens_completed': routed, 'requested_tokens': total_tokens}

    if total_tokens > max_tokens:
        return result('inconclusive', 'token_cap')
    for frame in frames:
        counts = [[0]*size, [0]*size]
        sink_counts = [0, 0]
        before = phase
        for entry, multiplicity in enumerate(frame):
            for _ in range(multiplicity):
                vertex, seen = entry, set()
                while vertex >= 0:
                    if (vertex, phase) in seen:
                        return result('nonterminating', 'repeated_token_memory')
                    if steps >= max_steps:
                        return result('inconclusive', 'step_cap')
                    seen.add((vertex, phase))
                    port = (phase >> vertex) & 1
                    counts[port][vertex] += 1
                    phase ^= 1 << vertex
                    vertex = (graph.even, graph.odd)[port][vertex]
                    steps += 1
                sink_counts[-1-vertex] += 1
                routed += 1
        completed.append({'before': before, 'after': phase,
                          'even_counts': tuple(counts[0]), 'odd_counts': tuple(counts[1]),
                          'exit_counts': tuple(sink_counts)})
        final_completed = phase
        for port in (0, 1):
            totals[port] = [a+b for a, b in zip(totals[port], counts[port])]
            exits[port] += sink_counts[port]
    return result('complete')


def aggregate_input(frames):
    frames = tuple(tuple(frame) for frame in frames)
    if not frames or any(len(frame) != len(frames[0]) for frame in frames):
        raise ValueError('nonempty batch list with a common dimension required')
    return tuple(map(sum, zip(*frames)))


def aggregate_signature(result):
    if result['status'] != 'complete':
        raise ValueError('complete run required for a stabilization signature')
    return (result['phase_after_completed_frames'], result['even_counts'],
            result['odd_counts'], result['exit_counts'])


def dual_rail_and_graph():
    """One-shot AND, plus a waste switch for complementary input tokens."""
    return SwitchGraph((-1, -1), (-2, -1))


def dual_rail_code(a, b):
    if type(a) is not int or a not in (0, 1) or type(b) is not int or b not in (0, 1):
        raise ValueError('two integer bits required')
    return a+b, 2-a-b


def input_capacity(horizon, maxima):
    """Necessary injectivity bound; never assert that a passing code exists.

    Avoid constructing 2**horizon: the input capacity has bit length at
    most the sum of the supplied maxima's bit lengths, even for huge H.
    """
    maxima = tuple(maxima)
    if (type(horizon) is not int or horizon < 1 or not maxima
            or any(type(t) is not int or t < 0 for t in maxima)):
        raise ValueError('positive horizon and nonnegative site capacities required')
    capacity = prod(t+1 for t in maxima)
    bits = capacity.bit_length()-1
    return {'horizon': horizon, 'input_sites': len(maxima),
            'floor_log2_input_capacity': bits, 'passes_necessary_condition': bits >= horizon,
            'encoding_constructed': False}


def total_input_capacity(horizon, sites, token_bound):
    if (type(horizon) is not int or horizon < 1 or type(sites) is not int or sites < 1
            or type(token_bound) is not int or token_bound < 0):
        raise ValueError('positive horizon/sites and nonnegative token bound required')
    bits = comb(token_bound+sites, sites).bit_length()-1
    return {'horizon': horizon, 'input_sites': sites, 'total_token_bound': token_bound,
            'floor_log2_input_capacity': bits, 'passes_necessary_condition': bits >= horizon,
            'encoding_constructed': False}


def timestamp_inner_product(first, second):
    """A paid escape: ternary timestamps, followed by external digit decoding.

    Each frame uses an affine time-dependent code 3**t*(a_t+b_t) at one
    input site. The scalar total contains H ternary digits, with no carries.
    A one-switch graph with both ports exiting reveals the total token
    count; an external nonlinear decoder counts its digits equal to two.
    This pays Theta(H) input bits and H encoder/decoder iterations.
    """
    first, second = tuple(first), tuple(second)
    if (not first or len(first) != len(second)
            or any(type(b) is not int or b not in (0, 1) for b in first+second)):
        raise ValueError('equal nonempty integer bit strings required')
    encoded, power = 0, 1
    for a, b in zip(first, second):
        encoded += power*(a+b)
        power *= 3
    remaining, decoded = encoded, 0
    for _ in first:
        remaining, digit = divmod(remaining, 3)
        decoded += digit == 2
    assert remaining == 0
    return {'horizon': len(first), 'encoded_tokens': encoded,
            'worst_case_tokens': power-1, 'encoded_token_bits': encoded.bit_length(),
            'worst_case_token_bits': (power-1).bit_length(), 'decoded_inner_product': decoded,
            'encoder_iterations': len(first), 'external_decoder_iterations': len(first),
            'literal_rotor_steps': 0, 'time_dependent_code': True,
            'nonlinear_external_readout': True}
