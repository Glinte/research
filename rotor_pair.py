"""Fixed-mass positive Snaperz gates in alternating-switch memory.

The topology depends on the mass. This is not a variable-mass gate or a
Snaperz-to-ARRIVAL compiler. See round48.md for the invariant and limits.
"""

from dataclasses import dataclass

from arrival_threshold import SwitchGraph


def invoke(graph, phase):
    """Inject one token, preserving memory; return (sink or None, memory).

    This is a small-instance reference simulator, with exact loop detection.
    Bit zero selects the even port on the next visit; bit one selects odd.
    """
    if type(phase) is not int or not 0 <= phase < 1 << len(graph.even):
        raise ValueError('phase must be a switch bit mask')
    vertex = graph.start
    seen = set()
    while vertex >= 0:
        state = (vertex, phase)
        if state in seen:
            return None, phase
        seen.add(state)
        port = (phase >> vertex) & 1
        phase ^= 1 << vertex
        vertex = (graph.odd if port else graph.even)[vertex]
    return vertex, phase


@dataclass(frozen=True)
class FixedMassGate:
    mass: int
    graph: SwitchGraph
    weights: tuple[int, ...]

    def decode(self, phase):
        """Decode any memory mask as (a, mass-a), with 1 <= a <= mass."""
        if type(phase) is not int or not 0 <= phase < 1 << len(self.weights):
            raise ValueError('phase must be a switch bit mask')
        potential = sum(w for i, w in enumerate(self.weights) if phase >> i & 1)
        a = 1 + (-potential) % self.mass
        return a, self.mass - a

    def encode(self, a, b):
        """Choose a valid mask in O(log mass) arithmetic operations.

        Signed weights cover an integer interval of at least mass values.
        Greedily represent a shifted residue using their absolute values.
        Distinct masks may decode to the same pair; scratch is not reset.
        """
        if (type(a) is not int or type(b) is not int
                or a < 1 or b < 0 or a + b != self.mass):
            raise ValueError('positive first coordinate and fixed mass required')
        shift = sum(-w for w in self.weights if w < 0)
        target = (1 - a + shift) % self.mass
        phase = 0
        for i in reversed(range(len(self.weights))):
            weight = self.weights[i]
            take = target >= abs(weight)
            if take:
                target -= abs(weight)
            if take != (weight < 0):
                phase |= 1 << i
        assert target == 0
        return phase


def fixed_mass_gate(mass):
    """Construct an optimal ceil(log2 mass)-switch positive pair gate.

    For non-powers of two, the graph follows binary comparison with mass:
    less exits, greater restarts at the entry, equality continues. The
    switches alternate deterministically; no random bits are used.
    """
    if type(mass) is not int or mass < 2:
        raise ValueError('mass must be an integer at least two')
    k = (mass - 1).bit_length()
    even, odd, weights = [], [], []
    if mass == 1 << k:
        for i in range(k):
            even.append(-1)
            odd.append(i + 1 if i + 1 < k else -1)
            weights.append(1 << i)
    else:
        for i in range(k):
            successor = i + 1 if i + 1 < k else 0
            bit = (mass >> (k - 1 - i)) & 1
            w = 1 + (mass >> (k - i))
            even.append(-1 if bit else successor)
            odd.append(successor if bit else 0)
            weights.append(w if bit else 1 - w)
    return FixedMassGate(mass, SwitchGraph(tuple(even), tuple(odd)), tuple(weights))
