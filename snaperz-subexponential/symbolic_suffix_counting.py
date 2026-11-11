"""Contract compressed boundary-word families against complete suffixes.

Addition counts derivations, so distinct-word counting needs unambiguity.
Modular output is explicitly a residue; exact recovery needs an independent
bound on the final counts. No canonical history is constructed here.
"""

from dataclasses import dataclass

from snaperz import catalan_number, states, sweep


@dataclass(frozen=True)
class BoundaryNode:
    kind: str
    arguments: tuple
    length: int


class BoundaryCircuit:
    """Shared concatenation/addition circuit, without a huge word-count field."""

    def __init__(self):
        self.nodes = []
        self._intern = {}
        self.empty = self._node("empty", (), 0)

    def _node(self, kind, arguments, length):
        key = kind, arguments
        if key not in self._intern:
            self._intern[key] = len(self.nodes)
            self.nodes.append(BoundaryNode(kind, arguments, length))
        return self._intern[key]

    def letter(self, flux, required):
        if (type(flux) is not int or type(required) is not int or
                not ((flux, required) in ((0, -1), (1, -1)) or
                     (flux <= 0 and required == -flux))):
            raise ValueError("a physical boundary letter is required")
        return self._node("letter", (flux, required), 1)

    def join(self, left, right):
        if left == self.empty:
            return right
        if right == self.empty:
            return left
        return self._node("join", (left, right), self.nodes[left].length+self.nodes[right].length)

    def add(self, left, right):
        if self.nodes[left].length != self.nodes[right].length:
            raise ValueError("added word families must have equal temporal length")
        return self._node("add", (left, right), self.nodes[left].length)

    def power(self, root, exponent):
        if type(exponent) is not int or exponent < 0:
            raise ValueError("nonnegative integer repetition count required")
        result, block = self.empty, root
        while exponent:
            if exponent & 1:
                result = self.join(result, block)
            exponent //= 2
            if exponent:
                block = self.join(block, block)
        return result

    def word(self, letters):
        """Consume an explicit word; this scan is charged, not accelerated."""
        row = [self.letter(*letter) for letter in letters]
        while len(row) > 1:
            row = [self.join(row[i], row[i+1] if i+1 < len(row) else self.empty)
                   for i in range(0, len(row), 2)]
        return row[0] if row else self.empty

    def reachable(self, root):
        seen, pending = set(), [root]
        while pending:
            index = pending.pop()
            if index in seen:
                continue
            seen.add(index)
            node = self.nodes[index]
            if node.kind in ("join", "add"):
                pending.extend(node.arguments)
        return tuple(sorted(seen))


class SuffixBudget(Exception):
    pass


def suffix_states(width):
    if type(width) is not int or width < 1:
        raise ValueError("positive integer suffix width required")
    return tuple(state[1:] for state in states(width+1))


def contact_mask(state):
    mass, mask = 0, 0
    for index in range(len(state)-1, -1, -1):
        mass += state[index]
        if mass == len(state)-index:
            mask |= 1 << index
    return mask


def suffix_step(state, letter):
    flux, required = letter
    if required >= 0 and state[0] != required:
        return None
    if state[0]+flux < 0:
        return None
    return sweep((state[0]+flux,)+state[1:])


def count_boundary_family(circuit, root, width, initial_height=None, modulus=None,
                          max_states=5000, max_products=20000000, max_integer_bits=100000):
    """Count closed, fully contacting suffix runs, split by terminal parity.

    Exact arithmetic reports counts. Modular arithmetic reports residues,
    without silently assuming a bound or the circuit's unambiguity.
    A cap returns an incomplete result and never partial counts.
    """
    if type(width) is not int or width < 1:
        raise ValueError("positive integer suffix width required")
    if initial_height is not None and (type(initial_height) is not int or initial_height < 0):
        raise ValueError("nonnegative integer initial height required")
    if modulus is not None and (type(modulus) is not int or modulus < 3 or modulus % 2 == 0):
        raise ValueError("an odd integer modulus at least three is required")
    if any(type(cap) is not int or cap < 1 for cap in (max_states, max_products, max_integer_bits)):
        raise ValueError("positive integer construction budgets required")
    period = circuit.nodes[root].length
    if period < 1:
        raise ValueError("positive temporal length required")
    order = circuit.reachable(root)
    size = catalan_number(width+1)
    work = {"letter_state_checks": 0, "scalar_products": 0, "matrix_additions": 0,
            "evaluated_nodes": 0, "maximum_integer_bits": 0, "completed_evaluations": 0}
    metadata = {"suffix_width": width, "suffix_states": size, "temporal_length": period,
                "reachable_circuit_nodes": len(order), "allocated_circuit_nodes": len(circuit.nodes),
                "initial_height": initial_height, "modulus": modulus, "work": work}
    if size > max_states:
        return {"status": "state_budget", **metadata, "max_states": max_states}
    configurations = suffix_states(width)
    indices = {state: i for i, state in enumerate(configurations)}
    contacts = tuple(contact_mask(state) for state in configurations)
    starts = tuple(i for i, state in enumerate(configurations)
                   if initial_height is None or sum(state) == width-initial_height)

    def reduce(value):
        if modulus is not None:
            value %= modulus
        bits = abs(value).bit_length()
        work["maximum_integer_bits"] = max(work["maximum_integer_bits"], bits)
        if bits > max_integer_bits:
            raise SuffixBudget("integer_budget")
        return value

    def add(left, right):
        result = []
        for a, b in zip(left, right):
            row = dict(a)
            for target, value in b.items():
                work["matrix_additions"] += 1
                combined = reduce(row.get(target, 0)+value)
                if combined:
                    row[target] = combined
                else:
                    row.pop(target, None)
            result.append(row)
        return result

    def multiply(left, right):
        result = []
        for source_row in left:
            row = {}
            for middle, a in source_row.items():
                for target, b in right[middle].items():
                    if work["scalar_products"] == max_products:
                        raise SuffixBudget("product_budget")
                    work["scalar_products"] += 1
                    combined = reduce(row.get(target, 0)+a*b)
                    if combined:
                        row[target] = combined
                    else:
                        row.pop(target, None)
            result.append(row)
        return result

    transitions = {}
    for index in order:
        node = circuit.nodes[index]
        if node.kind == "letter":
            destinations = []
            for state in configurations:
                work["letter_state_checks"] += 1
                destinations.append(indices.get(suffix_step(state, node.arguments)))
            transitions[index] = tuple(destinations)
    totals = []
    try:
        for sigma in (1, -1):
            accumulated = 0
            for forbidden in range(1 << width):
                values = {}
                for index in order:
                    node = circuit.nodes[index]
                    work["evaluated_nodes"] += 1
                    if node.kind == "empty":
                        value = [{i: 1} for i in range(size)]
                    elif node.kind == "letter":
                        value = []
                        for i, target in enumerate(transitions[index]):
                            if target is None or contacts[i] & forbidden:
                                value.append({})
                            else:
                                weight = sigma if configurations[i][-1] else 1
                                value.append({target: reduce(weight)})
                    else:
                        a, b = (values[child] for child in node.arguments)
                        value = multiply(a, b) if node.kind == "join" else add(a, b)
                    values[index] = value
                trace = sum(values[root][i].get(i, 0) for i in starts)
                accumulated = reduce(accumulated+(-1 if forbidden.bit_count() % 2 else 1)*trace)
                work["completed_evaluations"] += 1
            totals.append(accumulated)
    except SuffixBudget as error:
        return {"status": str(error), **metadata, "max_products": max_products,
                "max_integer_bits": max_integer_bits}
    total, signed = totals
    if modulus is None:
        assert (total+signed) % 2 == 0 and total >= abs(signed)
        return {"status": "complete_exact", **metadata, "total": total,
                "even": (total+signed)//2, "odd": (total-signed)//2}
    inverse_two = (modulus+1)//2
    return {"status": "complete_modular", **metadata, "total_residue": total,
            "even_residue": ((total+signed)*inverse_two) % modulus,
            "odd_residue": ((total-signed)*inverse_two) % modulus}


def motif_choice_circuit(repeats):
    """Independent low/high output words; all-high is removed by contact.

    For the physical motif-prefix interpretation prescribe initial height
    one. No motif-specific acceptance rule is used by the counter.
    """
    if type(repeats) is not int or repeats < 1:
        raise ValueError("positive integer motif count required")
    circuit = BoundaryCircuit()
    low = circuit.word(((0, -1), (0, -1), (0, -1), (0, 0), (1, -1), (-1, 1)))
    high = circuit.word(((0, -1), (0, -1), (0, -1), (-2, 2), (1, -1), (1, -1)))
    return circuit, circuit.power(circuit.add(low, high), repeats)


def stitched_prefix_circuit(depth, reference_width, block_widths, repeats,
                            max_sweeps=1000000):
    """A charged, unambiguous prefix family with a common all-one start.

    Every word contains the larger reference's root head exactly once.
    With repeats>=1 it therefore has no full reference-width completion.
    The generic suffix counter is not given that rejection rule.
    """
    from math import lcm
    from fixed_lookahead_obstruction import projected_cycle, strip_frontiers

    block_widths = tuple(block_widths)
    if (len(block_widths) != 2 or len(set(block_widths)) != 2 or
            not all(depth < m < reference_width for m in block_widths)):
        raise ValueError("two distinct block widths between depth and reference width required")
    if type(repeats) is not int or repeats < 1:
        raise ValueError("positive integer choice count required")
    circuit, loops, nodes = BoundaryCircuit(), {}, {}
    for width in (*block_widths, reference_width):
        loop = projected_cycle(width, depth, max_sweeps)
        loops[width] = loop
        frontier = strip_frontiers(loop.rows, depth)[-1]
        nodes[width] = circuit.word(zip(*frontier))
    length = lcm(*(loops[width].period for width in block_widths))
    blocks = tuple(circuit.power(nodes[width], length//loops[width].period)
                   for width in block_widths)
    choices = circuit.power(circuit.add(*blocks), repeats)
    root = circuit.join(nodes[reference_width], choices)
    metadata = {"prefix_width": depth, "reference_width": reference_width,
                "suffix_width": reference_width-depth,
                "reference_period": loops[reference_width].period,
                "block_widths": block_widths,
                "block_periods": [loops[width].period for width in block_widths],
                "equal_block_length": length, "independent_binary_choices": repeats,
                "paid_reference_sweeps": sum(loop.period for loop in loops.values()),
                "paid_reference_gates": sum(loop.period*(loop.width-1) for loop in loops.values()),
                "scanned_boundary_letters": sum(loop.period for loop in loops.values())}
    return circuit, root, metadata
