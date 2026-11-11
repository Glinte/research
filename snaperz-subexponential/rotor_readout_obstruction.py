"""Exact readout discrepancy and an optimal isolated variable-mass rotor gate.

The harmonic certificate concerns absorbing exit labels. It does not bound
arbitrary internal edge counts. The mass construction has an external
arithmetic decoder, not an implemented rotor read/write interface.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import lcm

from arrival_threshold import SwitchGraph
from rotor_pair import FixedMassGate, fixed_mass_gate


def _integer(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return value


def _mask(graph, phase):
    _integer(phase, "phase")
    if phase >= 1 << len(graph.even):
        raise ValueError("phase exceeds the rotor memory")


@dataclass(frozen=True)
class HarmonicBudget:
    graph: SwitchGraph
    selected: frozenset
    hitting: tuple
    weights: tuple
    elimination_updates: int

    @property
    def variation(self):
        return sum(map(abs, self.weights), Fraction(0))

    def potential(self, phase):
        _mask(self.graph, phase)
        return sum((w for i, w in enumerate(self.weights) if (phase >> i) & 1), Fraction(0))

    def identity_residual(self, initial, final, entries, exits):
        entries, exits = tuple(entries), tuple(exits)
        if len(entries) != len(exits) or any(exit not in (-1, -2) for exit in exits):
            raise ValueError("one absorbing exit per completed entry required")
        if any(type(v) is not int or not 0 <= v < len(self.hitting) for v in entries):
            raise ValueError("invalid entry")
        observed = sum(exit in self.selected for exit in exits)
        return (observed-sum((self.hitting[v] for v in entries), Fraction(0))
                -self.potential(initial)+self.potential(final))


def harmonic_budget(graph, selected=(-2,), *, max_switches=256):
    """Solve the exact Dirichlet problem, without removing reachable traps.

    Vertices with no directed path to a selected sink have hitting value
    zero. The remaining substochastic matrix is transient and invertible.
    Raises on a size cap; it never supplies a guessed potential.
    """
    _integer(max_switches, "max_switches")
    size = len(graph.even)
    if size > max_switches:
        raise ValueError("harmonic solve switch budget exceeded")
    selected = frozenset(selected)
    if not selected <= {-1, -2}:
        raise ValueError("selected exits must be -1 or -2")
    reverse = [[] for _ in range(size)]
    live = set()
    for v, successors in enumerate(zip(graph.even, graph.odd)):
        for w in successors:
            if w >= 0:
                reverse[w].append(v)
            elif w in selected:
                live.add(v)
    pending = list(live)
    while pending:
        for v in reverse[pending.pop()]:
            if v not in live:
                live.add(v)
                pending.append(v)
    vertices = sorted(live)
    index = {v: i for i, v in enumerate(vertices)}
    dim = len(vertices)
    matrix = [[Fraction(2*(i == j)) for j in range(dim)]+[Fraction(0)]
              for i in range(dim)]
    for i, v in enumerate(vertices):
        for w in (graph.even[v], graph.odd[v]):
            if w in live:
                matrix[i][index[w]] -= 1
            elif w in selected:
                matrix[i][-1] += 1
    updates = 0
    for col in range(dim):
        pivot = next(row for row in range(col, dim) if matrix[row][col])
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        divisor = matrix[col][col]
        matrix[col] = [x/divisor for x in matrix[col]]
        updates += dim+1
        for row in range(dim):
            if row == col or not matrix[row][col]:
                continue
            factor = matrix[row][col]
            matrix[row] = [a-factor*b for a, b in zip(matrix[row], matrix[col])]
            updates += dim+1
    hitting = [Fraction(0)]*size
    for i, v in enumerate(vertices):
        hitting[v] = matrix[i][-1]

    def h(v):
        return hitting[v] if v >= 0 else Fraction(v in selected)

    weights = tuple(h(v)-h(graph.even[v]) for v in range(size))
    assert all(0 <= value <= 1 for value in hitting)
    assert all(2*h(v) == h(graph.even[v])+h(graph.odd[v]) for v in range(size))
    result = HarmonicBudget(graph, selected, tuple(hitting), weights, updates)
    assert 2*result.variation <= size
    return result


def run_invocations(graph, phase, entries, *, max_steps=1000000):
    """Reference execution with exact loop detection and a total step cap.

    On interruption, phase_after_completed is the last completed boundary,
    not the memory of the partially executed next invocation. Steps spent
    on that unsuccessful invocation are still charged.
    """
    _mask(graph, phase)
    _integer(max_steps, "max_steps")
    entries = tuple(entries)
    if any(type(v) is not int or not 0 <= v < len(graph.even) for v in entries):
        raise ValueError("invalid entry")
    exits, used, steps = [], [], 0
    status = "complete"
    for entry in entries:
        vertex, trial, seen = entry, phase, set()
        while vertex >= 0:
            state = (vertex, trial)
            if state in seen:
                status = "nonterminating"
                break
            if steps == max_steps:
                status = "inconclusive"
                break
            seen.add(state)
            port = (trial >> vertex) & 1
            trial ^= 1 << vertex
            vertex = (graph.odd if port else graph.even)[vertex]
            steps += 1
        if status != "complete":
            break
        phase = trial
        exits.append(vertex)
        used.append(entry)
    return {"status": status, "phase_after_completed": phase,
            "entries_completed": used, "exits": exits, "rotor_steps": steps,
            "completed_invocations": len(exits)}


def finite_read_tree(horizon, bit, *, keep_label=True):
    """Supply a finite answer budget; outputs fail after all leaves are used.

    The optional unused label bit supplies a fixed external logical decoder.
    It does not route tokens or increase the answer budget.
    """
    _integer(horizon, "horizon", 1)
    if type(bit) is not int or bit not in (0, 1) or type(keep_label) is not bool:
        raise ValueError("binary datum and boolean keep_label required")
    leaves = 1 << (horizon-1).bit_length()
    even, odd = [], []
    for v in range(2*leaves-1):
        even.append(2*v+1 if v < leaves-1 else -1)
        odd.append(2*v+2 if v < leaves-1 else -2)
    phase = (((1 << leaves)-1) << (leaves-1)) if bit else 0
    label = None
    if keep_label:
        label = len(even)
        even.append(-1)
        odd.append(-1)
        phase |= bit << label
    return {"graph": SwitchGraph(tuple(even), tuple(odd)), "phase": phase,
            "answer_budget": leaves, "label_switch": label}


@dataclass(frozen=True)
class UniversalMassGate:
    bound: int
    common_period: int
    core: FixedMassGate
    graph: SwitchGraph
    label_bits: int

    def decode(self, phase):
        _mask(self.graph, phase)
        core_bits = len(self.core.weights)
        mass = 2+(phase >> core_bits)
        if mass > self.bound:
            raise ValueError("unadmitted mass label")
        potential = sum(w for i, w in enumerate(self.core.weights) if (phase >> i) & 1)
        a = 1+(-potential) % mass
        return a, mass-a

    def encode(self, a, b):
        _integer(a, "a", 1)
        _integer(b, "b")
        mass = a+b
        if not 2 <= mass <= self.bound:
            raise ValueError("pair mass outside the construction")
        phase = self.core.encode(a, self.common_period-a)
        return phase | ((mass-2) << len(self.core.weights))


def universal_mass_gate(bound):
    """O(B) switches for the isolated positive gate, without branch outputs."""
    _integer(bound, "bound", 2)
    common_period = 1
    for mass in range(2, bound+1):
        common_period = lcm(common_period, mass)
    core = fixed_mass_gate(common_period)
    label_bits = (bound-2).bit_length()
    graph = SwitchGraph(core.graph.even+(-1,)*label_bits,
                        core.graph.odd+(-1,)*label_bits, core.graph.start)
    return UniversalMassGate(bound, common_period, core, graph, label_bits)


def pair_reset_count(horizon, mass, first=None):
    _integer(horizon, "horizon")
    _integer(mass, "mass", 2)
    if first is None:
        first = mass
    _integer(first, "first", 1)
    if first > mass:
        raise ValueError("first occupancy exceeds mass")
    return (horizon+mass-first)//mass


def affine_witness_bound(coefficients, inputs, outputs, *, scale=1, fixed_initial_memory=True):
    """Graph-independent lower bound from an affine logical-input relation.

    The conclusion is conditional on affine token encoding and literal
    selected-exit counts equal to scale*outputs. Rotor initialization may
    be arbitrary unless the caller promises one fixed initial memory.
    """
    coefficients, inputs, outputs = tuple(coefficients), tuple(map(tuple, inputs)), tuple(outputs)
    _integer(scale, "scale", 1)
    if type(fixed_initial_memory) is not bool:
        raise ValueError("fixed_initial_memory must be bool")
    if not coefficients or len(coefficients) != len(inputs) or len(inputs) != len(outputs):
        raise ValueError("matching nonempty witness lists required")
    if any(type(c) is not int for c in coefficients) or sum(coefficients) != 0:
        raise ValueError("integral affine coefficients summing to zero required")
    norm = sum(map(abs, coefficients))
    if not norm:
        raise ValueError("nonzero affine relation required")
    dimension = len(inputs[0])
    if any(len(x) != dimension or any(type(v) is not int for v in x) for x in inputs):
        raise ValueError("equal-dimensional integral logical inputs required")
    if any(sum(c*x[j] for c, x in zip(coefficients, inputs)) for j in range(dimension)):
        raise ValueError("logical inputs do not satisfy the affine relation")
    for value in outputs:
        _integer(value, "output")
    contrast = scale*sum(c*y for c, y in zip(coefficients, outputs))
    factor = 4 if fixed_initial_memory else 2
    lower = (factor*abs(contrast)+norm-1)//norm
    return {"required_switches": lower, "scaled_output_contrast": contrast,
            "coefficient_l1_norm": norm, "fixed_initial_memory": fixed_initial_memory,
            "requires_affine_token_encoding": True, "requires_literal_exit_counts": True}
