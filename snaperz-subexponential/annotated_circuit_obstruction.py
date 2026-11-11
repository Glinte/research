"""Extract support grammars from annotated prefix circuits without time expansion.

The generic extractor validates suffix paths only. Accurate, sound prefix
annotations are a separate promise; the stopped-graph constructor supplies
that promise for the certificate wrapper.
"""

from dataclasses import dataclass

from snaperz import catalan_number
from symbolic_suffix_counting import suffix_states, suffix_step


def support_mask(state):
    return sum(int(value > 0) << j for j, value in enumerate(state))


@dataclass(frozen=True)
class WordNode:
    symbol: int | None
    left: int | None
    right: int | None
    length: int


class WordGrammar:
    """A shared binary grammar; None denotes the empty output word."""

    def __init__(self, max_nodes=1000000):
        self.nodes, self._intern, self.max_nodes = [], {}, max_nodes

    def _node(self, key, value):
        if key not in self._intern:
            if len(self.nodes) == self.max_nodes:
                raise ExtractionBudget("output_grammar_budget")
            self._intern[key] = len(self.nodes)
            self.nodes.append(value)
        return self._intern[key]

    def terminal(self, symbol):
        if type(symbol) is not int or symbol < 0:
            raise ValueError("nonnegative integer symbol required")
        return self._node(("symbol", symbol), WordNode(symbol, None, None, 1))

    def join(self, left, right):
        if left is None:
            return right
        if right is None:
            return left
        return self._node(("join", left, right), WordNode(
            None, left, right, self.nodes[left].length+self.nodes[right].length))

    def power(self, root, repetitions):
        if type(repetitions) is not int or repetitions < 0:
            raise ValueError("nonnegative integer repetition count required")
        result = None
        while repetitions:
            if repetitions & 1:
                result = self.join(result, root)
            repetitions //= 2
            if repetitions:
                root = self.join(root, root)
        return result

    def length(self, root):
        return 0 if root is None else self.nodes[root].length

    def at(self, root, position):
        if not 0 <= position < self.length(root):
            raise IndexError("position outside output word")
        node = self.nodes[root]
        while node.symbol is None:
            left = self.nodes[node.left]
            if position < left.length:
                node = left
            else:
                position -= left.length
                node = self.nodes[node.right]
        return node.symbol

    def materialize(self, root, max_symbols=1000000):
        if self.length(root) > max_symbols:
            raise ExtractionBudget("explicit_output_budget")
        result, pending = [], ([] if root is None else [root])
        while pending:
            node = self.nodes[pending.pop()]
            if node.symbol is None:
                pending.extend((node.right, node.left))
            else:
                result.append(node.symbol)
        return tuple(result)

    def summary(self, root):
        seen, pending = set(), ([] if root is None else [root])
        while pending:
            index = pending.pop()
            if index in seen:
                continue
            seen.add(index)
            node = self.nodes[index]
            if node.symbol is None:
                pending.extend((node.left, node.right))
        return {"output_length": self.length(root), "allocated_output_nodes": len(self.nodes),
                "reachable_output_nodes": len(seen),
                "output_concatenations": sum(self.nodes[i].symbol is None for i in seen),
                "output_terminals": sum(self.nodes[i].symbol is not None for i in seen)}


class ExtractionBudget(Exception):
    pass


@dataclass(frozen=True)
class SupportWitness:
    grammar: WordGrammar
    root: int | None
    metadata: dict

    def summary(self):
        return {"status": "suffix_witness", **self.metadata, **self.grammar.summary(self.root)}


def extract_support_word(circuit, root, prefix_width, suffix_width, max_states=5000,
                         max_products=20000000, max_output_nodes=1000000,
                         max_matrix_rows=2000000):
    if (type(prefix_width) is not int or prefix_width < 1 or
            type(suffix_width) is not int or suffix_width < 1):
        raise ValueError("positive integer prefix and suffix widths required")
    if any(type(cap) is not int or cap < 1 for cap in
           (max_states, max_products, max_output_nodes, max_matrix_rows)):
        raise ValueError("positive integer extraction budgets required")
    order = () if root is None else circuit.reachable(root)
    for index in order:
        node = circuit.nodes[index]
        if node.kind == "letter":
            raise ValueError("every real terminal needs a prefix support annotation")
        if node.kind == "observed" and not (node.arguments[2] < (1 << prefix_width)
                                            and node.arguments[2] & 1):
            raise ValueError("prefix support mask must fit its width and start with a positive cell")
    size = catalan_number(suffix_width+1)
    concatenations = sum(circuit.nodes[i].kind == "join" for i in order)
    work = {"pair_products": 0, "evaluated_nodes": 0, "letter_state_checks": 0,
            "peak_matrix_rows": 0, "chosen_concatenation_entries": 0}
    metadata = {"prefix_width": prefix_width, "suffix_width": suffix_width, "suffix_states": size,
                "input_nodes": len(order), "input_concatenations": concatenations,
                "output_concatenation_upper_bound": concatenations*size*size, "work": work}
    if root is None:
        return {"status": "no_suffix_witness", **metadata}
    if size > max_states:
        return {"status": "suffix_state_budget", **metadata, "max_states": max_states}
    configurations = suffix_states(suffix_width)
    indices = {state: i for i, state in enumerate(configurations)}
    zero = indices[(0,)*suffix_width]
    grammar = WordGrammar(max_output_nodes)
    empty_row = {}
    uses = {index: 0 for index in order}
    for index in order:
        if circuit.nodes[index].kind in ("join", "add"):
            for child in circuit.nodes[index].arguments:
                uses[child] += 1
    values, live_rows = {}, 0
    try:
        for index in order:
            if live_rows+size > max_matrix_rows:
                raise ExtractionBudget("suffix_matrix_budget")
            node = circuit.nodes[index]
            work["evaluated_nodes"] += 1
            if node.kind == "empty":
                value = [{i: None} for i in range(size)]
            elif node.kind == "stop":
                value = [{zero: None} if i == zero else empty_row for i in range(size)]
            elif node.kind == "observed":
                value = []
                for state in configurations:
                    work["letter_state_checks"] += 1
                    target = indices.get(suffix_step(state, node.arguments[:2]))
                    if target is None:
                        value.append(empty_row)
                    else:
                        mask = node.arguments[2] | (support_mask(state) << prefix_width)
                        value.append({target: grammar.terminal(mask)})
            elif node.kind == "add":
                left, right = (values[child] for child in node.arguments)
                value = []
                for a, b in zip(left, right):
                    row = dict(a)
                    for target, witness in b.items():
                        row.setdefault(target, witness)
                    value.append(row if row else empty_row)
            elif node.kind == "join":
                left, right = (values[child] for child in node.arguments)
                value = []
                for a in left:
                    row = {}
                    for middle, first in a.items():
                        for target, second in right[middle].items():
                            if work["pair_products"] == max_products:
                                raise ExtractionBudget("pair_product_budget")
                            work["pair_products"] += 1
                            if target not in row:
                                work["chosen_concatenation_entries"] += 1
                                row[target] = grammar.join(first, second)
                    value.append(row if row else empty_row)
            else:
                raise ValueError("unsupported annotated circuit node")
            values[index] = value
            live_rows += size
            work["peak_matrix_rows"] = max(work["peak_matrix_rows"], live_rows)
            if node.kind in ("join", "add"):
                for child in node.arguments:
                    uses[child] -= 1
                    if uses[child] == 0:
                        del values[child]
                        live_rows -= size
    except ExtractionBudget as error:
        return {"status": str(error), **metadata, "allocated_output_nodes": len(grammar.nodes)}
    if zero not in values[root][zero]:
        return {"status": "no_suffix_witness", **metadata}
    output = values[root][zero][zero]
    assert sum(node.symbol is None for node in grammar.nodes) <= concatenations*size*size
    return SupportWitness(grammar, output, metadata)


def extract_certified_support(certificate, **budgets):
    if not certificate.support_annotations:
        raise ValueError("a support-annotated stopped-prefix certificate is required")
    result = extract_support_word(certificate.circuit, certificate.root, certificate.graph.cut,
                                  certificate.graph.width-certificate.graph.cut, **budgets)
    if isinstance(result, SupportWitness):
        assert 1 <= result.grammar.length(result.root) <= certificate.horizon
        summary = result.summary()
        n = certificate.graph.width
        if n >= 3:
            assert summary["output_length"] <= (2*n-5)*(summary["output_concatenations"]+1)
    return result


def counter_coordinate_grammars(bits):
    """Small individual mask words; the tuple word has 2^bits distinct masks.

    The corresponding root-concatenation states are Catalan and erodible,
    but are not asserted to form an ordinary sweep trajectory.
    """
    if type(bits) is not int or bits < 1:
        raise ValueError("positive integer number of independent bits required")
    grammar = WordGrammar()
    zeros, ones = [grammar.terminal(0)], [grammar.terminal(1)]
    for _ in range(bits):
        zeros.append(grammar.join(zeros[-1], zeros[-1]))
        ones.append(grammar.join(ones[-1], ones[-1]))
    roots = []
    for j in range(bits):
        bit_word = grammar.power(grammar.join(zeros[j], ones[j]), 1 << (bits-j-1))
        roots.extend((ones[bits], bit_word))
    period = 1 << bits
    return grammar, tuple(roots), {"physical_width": 2*bits, "word_length": period,
                                  "shared_coordinate_nodes": len(grammar.nodes),
                                  "joint_mask_concatenation_lower_bound": period-1,
                                  "serialized_concatenation_lower_bound": (period+2*bits-2)//(2*bits-1),
                                  "dynamical_trajectory_claimed": False}
