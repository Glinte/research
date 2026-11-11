"""Short input/output coordinate words with an exponentially large flow SLP.

Rows are individual Catalan states, not a claimed temporal trajectory.
The large flow grammar is deliberately not constructed.
"""

from dataclasses import dataclass

from annotated_circuit_obstruction import WordGrammar
from coordinate_lap_certificates import grammar_word
from snaperz import catalan_number


def sweep_with_trace(state):
    row, before, flows = list(state), [], []
    for i in range(len(row)-1):
        u, b = row[i], row[i+1]
        f = 0 if u == 0 else -b if u == 1 else 1
        before.append(u)
        flows.append(f)
        row[i], row[i+1] = u-f, b+f
    return tuple(row), tuple(before), tuple(flows)


class WordMaps:
    """Unary letter substitutions only; no synchronized word operations."""
    def __init__(self, grammar):
        self.grammar, self.memo = grammar, {}

    def apply(self, root, mapping):
        mapping = tuple(mapping)
        key = (root, mapping)
        pending = [root]
        while pending:
            index = pending[-1]
            entry = (index, mapping)
            if entry in self.memo:
                pending.pop()
                continue
            node = self.grammar.nodes[index]
            if node.symbol is not None:
                self.memo[entry] = self.grammar.terminal(mapping[node.symbol])
            elif (node.left, mapping) not in self.memo:
                pending.append(node.left)
                continue
            elif (node.right, mapping) not in self.memo:
                pending.append(node.right)
                continue
            else:
                self.memo[entry] = self.grammar.join(self.memo[(node.left, mapping)],
                                                       self.memo[(node.right, mapping)])
            pending.pop()
        return self.memo[key]


@dataclass(frozen=True)
class FlowExample:
    bits: int
    width: int
    horizon: int
    anchor_length: int
    grammar: WordGrammar
    coordinates: tuple
    swept_coordinates: tuple
    pre_gate: tuple
    metadata: dict

    def row(self, time):
        return tuple(self.grammar.at(root, time) for root in self.coordinates)

    def output(self, time):
        return tuple(self.grammar.at(root, time) for root in self.swept_coordinates)

    def pre(self, time):
        return tuple(self.grammar.at(root, time) for root in self.pre_gate)

    def coded_flow(self, time):
        if time < self.anchor_length:
            return self.width+sweep_with_trace(self.row(time))[2][1]
        t, a = time-self.anchor_length, 1 << self.bits
        return self.width+(1 if (t+1) % a == 0 else -1 if (t+1) % (a+1) == 0 else 0)


def construct_example(bits, anchored=True, max_nodes=1000000):
    if type(bits) is not int or bits < 1:
        raise ValueError("positive integer exponent required")
    n, a = 2*bits+4, 1 << bits
    b, length = a+1, a*(a+1)
    grammar = WordGrammar(max_nodes)
    maps = WordMaps(grammar)
    zero, one, two = (grammar.terminal(v) for v in range(3))
    a_block = grammar.join(grammar.power(zero, a-1), one)
    b_block = grammar.join(grammar.power(zero, b-1), one)
    A, B = grammar.power(a_block, b), grammar.power(b_block, a)
    a_prefix, b_prefix = grammar.power(a_block, b-1), grammar.power(b_block, a-1)
    A_cut = grammar.join(a_prefix, grammar.power(zero, a))
    B_cut = grammar.join(b_prefix, grammar.power(zero, b))
    A_last_two = grammar.join(a_prefix, grammar.join(grammar.power(zero, a-1), two))
    constant = grammar.power(one, length)
    inputs = (maps.apply(B, (3, 2)), A, B, maps.apply(A, (1, 0)))+(constant,)*(n-4)
    # All post-gate-two behavior depends only on D=A_cut.
    base0 = sweep_with_trace((3, 0, 0, 1)+(1,)*(n-4))
    base1 = sweep_with_trace((3, 1, 0, 0)+(1,)*(n-4))
    outputs = (maps.apply(B, (2, 1)), maps.apply(B_cut, (1, 2)), A)+tuple(
        maps.apply(A_cut, (base0[0][i], base1[0][i])) for i in range(3, n))
    pre = (maps.apply(B, (3, 2)), maps.apply(A, (1, 2)), A_last_two)+tuple(
        maps.apply(A_cut, (base0[1][i], base1[1][i])) for i in range(3, n-1))
    anchor = n if anchored else 0
    if anchored:
        rows = [(n-t,)+(1,)*t+(0,)*(n-t-1) for t in range(n)]
        traces = [sweep_with_trace(row) for row in rows]
        inputs = tuple(grammar.join(grammar_word(grammar, [row[i] for row in rows]), root)
                       for i, root in enumerate(inputs))
        outputs = tuple(grammar.join(grammar_word(grammar, [trace[0][i] for trace in traces]), root)
                        for i, root in enumerate(outputs))
        pre = tuple(grammar.join(grammar_word(grammar, [trace[1][i] for trace in traces]), root)
                    for i, root in enumerate(pre))
    assert length+anchor <= catalan_number(n)
    metadata = {"pulse_periods": (a, b), "pulse_horizon": length, "anchor_rows": anchor,
                "allocated_grammar_nodes": len(grammar.nodes),
                "coordinate_roots": len(inputs), "swept_coordinate_roots": len(outputs),
                "pre_gate_roots": len(pre), "gate_trace_sources": anchor+2,
                "explicit_source_gate_operations": (anchor+2)*(n-1),
                "anchor_symbols_compiled": anchor*(3*n-1),
                "flow_factor_length": b, "distinct_flow_factors_lower_bound": length-b,
                "flow_concatenation_lower_bound": a,
                "large_flow_grammar_constructed": False, "temporal_trajectory_claimed": False}
    return FlowExample(bits, n, length+anchor, anchor, grammar, inputs, outputs, pre, metadata)


def count_symbol(grammar, root, symbol):
    values = []
    for node in grammar.nodes:
        values.append(int(node.symbol == symbol) if node.symbol is not None
                      else values[node.left]+values[node.right])
    return values[root]
