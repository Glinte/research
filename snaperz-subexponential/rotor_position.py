"""A continuous rotor walk with two internal gate-control milestones.

This is a candidate interface, not a Snaperz compiler. The optional scratch
bit is unconstrained at boundaries and is never reset between gates.
"""

from arrival_threshold import SwitchGraph
from rotor_clock_obstruction import canonical_boundaries


def position_graph(routing, bound=3, auxiliary=True):
    """Three path registers, q0, q1, and optionally one scratch switch.

    Destination labels: six register endpoints, q0, q1, then scratch.
    Free ports: six register exits, both ports of q0, q1, then scratch.
    All edges remain internal; milestones are observed without restarting.
    """
    if type(bound) is not int or bound < 3 or type(auxiliary) is not bool:
        raise ValueError('bound >= 3 and a Boolean auxiliary flag are required')
    controls = 2 + int(auxiliary)
    entries = tuple(v for i in range(3) for v in (i * bound, (i + 1) * bound - 1))
    entries += tuple(range(3 * bound, 3 * bound + controls))
    if (len(routing) != 6 + 2 * controls
            or any(type(v) is not int or not 0 <= v < len(entries) for v in routing)):
        raise ValueError('invalid routing')
    even, odd = [], []
    for cell in range(3):
        for offset in range(bound):
            v = cell * bound + offset
            even.append(v - 1 if offset else entries[routing[2 * cell]])
            odd.append(v + 1 if offset + 1 < bound else entries[routing[2 * cell + 1]])
    for i in range(controls):
        even.append(entries[routing[6 + 2 * i]])
        odd.append(entries[routing[7 + 2 * i]])
    return SwitchGraph(tuple(even), tuple(odd), 3 * bound)


def expected_memory(t, bound=3):
    """Required data and milestone bits; no prescribed scratch value."""
    state, _ = canonical_boundaries()[t % 10]
    data = sum(((1 << a) - 1) << (i * bound) for i, a in enumerate(state))
    q0 = ((t + 1) // 2) & 1
    q1 = (t // 2) & 1
    return data | (q0 << (3 * bound)) | (q1 << (3 * bound + 1))


def trace(routing, bound=3, auxiliary=True):
    """Audit 40 consecutive gates, enough to certify this finite template.

    Data and the two milestone bits repeat every 20 gates. With one scratch
    bit, three such aligned boundaries contain a repeated complete state.
    The token and memory persist throughout. Return first failure or success.
    """
    graph = position_graph(routing, bound, auxiliary)
    q0, q1 = 3 * bound, 3 * bound + 1
    required_mask = (1 << (q1 + 1)) - 1
    memory, vertex = expected_memory(0, bound), q0
    boundaries = [memory]
    for t in range(40):
        seen = set()
        while True:
            key = vertex, memory
            if key in seen:
                return dict(failed_boundary=t, reason='internal loop', memories=boundaries)
            seen.add(key)
            bit = (memory >> vertex) & 1
            memory ^= 1 << vertex
            vertex = (graph.odd if bit else graph.even)[vertex]
            if vertex in (q0, q1):
                break
        if vertex != q0 + ((t + 1) & 1):
            return dict(failed_boundary=t, reason='wrong milestone', memories=boundaries)
        if memory & required_mask != expected_memory(t + 1, bound):
            return dict(failed_boundary=t, reason='wrong data or control bits', memories=boundaries)
        boundaries.append(memory)
    return dict(failed_boundary=None, reason='repeated valid execution', memories=boundaries)


def obstruction_certificate():
    """Finite ingredients of the path-register/no-scratch proof in Round 52."""
    xs = [s for s, _ in canonical_boundaries()[::2]]
    coefficients = (1, -1, 1, -1)
    balance = tuple(sum(c * x[i] for c, x in zip(coefficients, xs)) for i in range(3))
    time_sum = sum(k * c for k, c in enumerate(coefficients))
    clock_sum = sum((k & 1) * c for k, c in enumerate(coefficients))
    # C(x_k,clock_k)=C(x_0,0)+k*g; after five sweeps H=5*g.
    forced_multiple = time_sum - 5 * clock_sum
    return dict(sweep_states=xs, occupancy_relation=coefficients,
                occupancy_balance=balance, time_sum=time_sum, clock_sum=clock_sum,
                required_period=10, forced_zero_multiple=forced_multiple)


if __name__ == '__main__':
    import json

    print(json.dumps(obstruction_certificate(), indent=2))
