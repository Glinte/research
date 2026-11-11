"""Automatic stopped-prefix baseline and one-contraction canonical counts.

The baseline enumerates a uniform prefix automaton and may be exponential.
It does not consume a supplied orbit. Generic circuit evaluation produces
residues; only a complete constructor certificate permits clock decoding.
"""

from collections import deque
from dataclasses import dataclass

from snaperz import catalan_number
from symbolic_suffix_counting import BoundaryCircuit, suffix_states, suffix_step


class ReturnBudget(Exception):
    pass


class StoppedCircuit(BoundaryCircuit):
    def __init__(self, max_nodes=None):
        self.max_nodes = max_nodes
        super().__init__()

    def _node(self, kind, arguments, length):
        if (self.max_nodes is not None and (kind, arguments) not in self._intern
                and len(self.nodes) == self.max_nodes):
            raise ReturnBudget("circuit_budget")
        return super()._node(kind, arguments, length)

    def stop(self):
        return self._node("stop", (), 1)

    def observed(self, flux, required, support):
        if type(support) is not int or support < 0:
            raise ValueError("a nonnegative integer prefix support mask is required")
        self.letter(flux, required)  # Validate the physical letter; interning charges this node.
        return self._node("observed", (flux, required, support), 1)


@dataclass(frozen=True)
class PrefixGraph:
    width: int
    cut: int
    states: tuple
    rows: tuple
    work: dict

    def summary(self):
        return {"width": self.width, "prefix_width": self.cut,
                "suffix_width": self.width-self.cut, "kept_prefix_states": len(self.states),
                "kept_prefix_edges": sum(map(len, self.rows)), "work": self.work}


def stopped_prefix_graph(width, cut, max_states=10000, max_edges=100000):
    if not (type(width) is int and type(cut) is int and 1 <= cut < width):
        raise ValueError("integer width > cut >= 1 required")
    if any(type(cap) is not int or cap < 2 for cap in (max_states, max_edges)):
        raise ValueError("prefix budgets must be integers at least two")
    root = (width,)+(0,)*(cut-1)
    configurations, indices, rows = [root, None], {root: 0}, []
    work = {"internal_prefix_gates": 0, "candidate_edges": 0, "enumerated_prefix_states": 2}

    def capped(reason):
        return {"status": reason, "width": width, "prefix_width": cut, "work": work,
                "completed_rows": len(rows), "max_states": max_states, "max_edges": max_edges}

    position = 0
    while position < len(configurations):
        state = configurations[position]
        if state is None:
            choices = ((None, None),)  # Stopped state, padding symbol.
        else:
            mass = sum(state)
            following = list(state)
            for j in range(cut-1):
                work["internal_prefix_gates"] += 1
                if following[j] == 1:
                    following[j], following[j+1] = following[j+1]+1, 0
                elif following[j] >= 2:
                    following[j] -= 1
                    following[j+1] += 1
            before = following[-1]
            if before == 0:
                letters = ((0, -1),)
            elif before >= 2:
                letters = ((1, -1),)
            else:
                remaining = width-mass
                letters = tuple((-b, b) for b in range(max(0, remaining-(width-cut)+1), remaining+1))
            choices = tuple((tuple(following[:-1])+(before-letter[0],), letter) for letter in letters)
        row = []
        for following, letter in choices:
            if work["candidate_edges"] == max_edges:
                return capped("prefix_edge_budget")
            work["candidate_edges"] += 1
            if following is None or following == root:
                target = 1
            else:
                if following not in indices:
                    if len(configurations) == max_states:
                        return capped("prefix_state_budget")
                    indices[following] = len(configurations)
                    configurations.append(following)
                    work["enumerated_prefix_states"] += 1
                target = indices[following]
            row.append((target, letter))
        rows.append(tuple(row))
        position += 1

    reverse = [[] for _ in rows]
    for source, row in enumerate(rows):
        for target, _ in row:
            reverse[target].append(source)
    good, pending = {1}, deque([1])
    while pending:
        for source in reverse[pending.popleft()]:
            if source not in good:
                good.add(source)
                pending.append(source)
    assert 0 in good  # The actual canonical loop supplies a path to stopping.
    retained = sorted(good)
    remap = {old: new for new, old in enumerate(retained)}
    assert remap[0] == 0 and remap[1] == 1
    return PrefixGraph(width, cut, tuple(configurations[i] for i in retained),
                       tuple(tuple((remap[target], letter) for target, letter in rows[i] if target in good)
                             for i in retained), work)


@dataclass(frozen=True)
class StoppedCertificate:
    graph: PrefixGraph
    horizon: int
    circuit: StoppedCircuit
    root: int | None
    work: dict
    support_annotations: bool = False

    def summary(self):
        return {"prefix_graph": self.graph.summary(), "horizon": self.horizon,
                "allocated_circuit_nodes": len(self.circuit.nodes),
                "reachable_circuit_nodes": (0 if self.root is None else len(self.circuit.reachable(self.root))),
                "constructor_work": self.work, "support_annotations": self.support_annotations}


def compile_stopped_graph(graph, horizon, max_nodes=100000, max_products=1000000,
                          support_annotations=False):
    if type(horizon) is not int or horizon < 1:
        raise ValueError("positive integer horizon required")
    if any(type(cap) is not int or cap < 1 for cap in (max_nodes, max_products)):
        raise ValueError("positive integer circuit budgets required")
    circuit = StoppedCircuit(max_nodes)
    work = {"symbolic_products": 0, "symbolic_alternatives": 0, "matrix_products": 0}

    def multiply(left, right):
        work["matrix_products"] += 1
        result = []
        for source_row in left:
            row = {}
            for middle, a in source_row.items():
                for target, b in right[middle].items():
                    if work["symbolic_products"] == max_products:
                        raise ReturnBudget("circuit_product_budget")
                    work["symbolic_products"] += 1
                    combined = circuit.join(a, b)
                    if target in row:
                        work["symbolic_alternatives"] += 1
                        combined = circuit.add(row[target], combined)
                    row[target] = combined
            result.append(row)
        return result

    try:
        power = []
        for source, edges in enumerate(graph.rows):
            row = {}
            for target, letter in edges:
                if letter is None:
                    node = circuit.stop()
                elif support_annotations:
                    mask = sum(int(value > 0) << j for j, value in enumerate(graph.states[source]))
                    node = circuit.observed(*letter, mask)
                else:
                    node = circuit.letter(*letter)
                row[target] = circuit.add(row[target], node) if target in row else node
            power.append(row)
        result = [{i: circuit.empty} for i in range(len(graph.rows))]
        exponent = horizon
        while exponent:
            if exponent & 1:
                result = multiply(result, power)
            exponent //= 2
            if exponent:
                power = multiply(power, power)
    except ReturnBudget as error:
        return {"status": str(error), "prefix_graph": graph.summary(), "horizon": horizon,
                "allocated_circuit_nodes": len(circuit.nodes), "work": work,
                "max_nodes": max_nodes, "max_products": max_products}
    return StoppedCertificate(graph, horizon, circuit, result[0].get(1), work, support_annotations)


def evaluate_stopped_circuit(circuit, root, suffix_width, horizon, modulus=None,
                             max_states=5000, max_products=20000000, max_matrix_rows=2000000):
    if type(suffix_width) is not int or suffix_width < 1:
        raise ValueError("positive integer suffix width required")
    if type(horizon) is not int or horizon < 1 or (root is not None and circuit.nodes[root].length != horizon):
        raise ValueError("positive horizon must match the circuit length")
    modulus = 2*horizon+1 if modulus is None else modulus
    if type(modulus) is not int or modulus < 3 or modulus % 2 == 0:
        raise ValueError("odd integer modulus at least three required")
    if any(type(cap) is not int or cap < 1 for cap in (max_states, max_products, max_matrix_rows)):
        raise ValueError("positive integer evaluation budgets required")
    size = catalan_number(suffix_width+1)
    order = () if root is None else circuit.reachable(root)
    work = {"letter_state_checks": 0, "triple_products": 0, "entry_additions": 0,
            "evaluated_nodes": 0, "peak_matrix_rows": 0}
    metadata = {"suffix_width": suffix_width, "suffix_states": size, "horizon": horizon,
                "modulus": modulus, "reachable_circuit_nodes": len(order), "work": work}
    if root is None:
        return {"status": "complete_modular", **metadata, "count_residue": 0,
                "duration_residue": 0, "terminal_sign_residue": 0}
    if size > max_states:
        return {"status": "suffix_state_budget", **metadata, "max_states": max_states}
    configurations = suffix_states(suffix_width)
    indices = {state: i for i, state in enumerate(configurations)}
    zero = indices[(0,)*suffix_width]
    empty_row = {}  # Shared read-only row; every mutation starts from a copy.

    def plus(a, b):
        return tuple((x+y) % modulus for x, y in zip(a, b))

    def times(a, b):
        return ((a[0]*b[0]) % modulus, (a[1]*b[0]+a[0]*b[1]) % modulus,
                (a[2]*b[2]) % modulus)

    def add(left, right):
        result = []
        for a, b in zip(left, right):
            row = dict(a)
            for target, value in b.items():
                work["entry_additions"] += 1
                combined = plus(row.get(target, (0, 0, 0)), value)
                if any(combined):
                    row[target] = combined
                else:
                    row.pop(target, None)
            result.append(row if row else empty_row)
        return result

    def multiply(left, right):
        result = []
        for source_row in left:
            row = {}
            for middle, a in source_row.items():
                for target, b in right[middle].items():
                    if work["triple_products"] == max_products:
                        raise ReturnBudget("suffix_product_budget")
                    work["triple_products"] += 1
                    combined = plus(row.get(target, (0, 0, 0)), times(a, b))
                    if any(combined):
                        row[target] = combined
                    else:
                        row.pop(target, None)
            result.append(row if row else empty_row)
        return result

    uses = {index: 0 for index in order}
    for index in order:
        if circuit.nodes[index].kind in ("join", "add"):
            for child in circuit.nodes[index].arguments:
                uses[child] += 1
    values, live_rows = {}, 0
    try:
        for index in order:
            if live_rows+size > max_matrix_rows:
                raise ReturnBudget("suffix_matrix_budget")
            node = circuit.nodes[index]
            work["evaluated_nodes"] += 1
            if node.kind == "empty":
                value = [{i: (1, 0, 1)} for i in range(size)]
            elif node.kind == "stop":
                value = [{zero: (1, 0, 1)} if i == zero else empty_row for i in range(size)]
            elif node.kind in ("letter", "observed"):
                value = []
                for state in configurations:
                    work["letter_state_checks"] += 1
                    target = indices.get(suffix_step(state, node.arguments[:2]))
                    value.append(empty_row if target is None else
                                 {target: (1, 1, (modulus-1) if state[-1] else 1)})
            elif node.kind in ("join", "add"):
                a, b = (values[child] for child in node.arguments)
                value = multiply(a, b) if node.kind == "join" else add(a, b)
            else:
                raise ValueError("unsupported stopped-circuit node")
            values[index] = value
            live_rows += size
            work["peak_matrix_rows"] = max(work["peak_matrix_rows"], live_rows)
            if node.kind in ("join", "add"):
                for child in node.arguments:
                    uses[child] -= 1
                    if uses[child] == 0:
                        del values[child]
                        live_rows -= size
    except ReturnBudget as error:
        return {"status": str(error), **metadata, "max_products": max_products,
                "max_matrix_rows": max_matrix_rows}
    count, duration, sign = values[root][zero].get(zero, (0, 0, 0))
    return {"status": "complete_modular", **metadata, "count_residue": count,
            "duration_residue": duration, "terminal_sign_residue": sign}


def decode_stopped_certificate(certificate, result):
    if result["status"] != "complete_modular":
        raise ValueError("a completed contraction is required")
    width = certificate.graph.width
    if (result["horizon"] != certificate.horizon or result["modulus"] <= certificate.horizon
            or result["suffix_width"] != width-certificate.graph.cut):
        raise ValueError("contraction parameters do not certify this clock")
    if result["count_residue"] == 0:
        assert certificate.horizon < catalan_number(width)
        return {"status": "no_return_by_horizon", "width": width, "horizon": certificate.horizon}
    assert result["count_residue"] == 1
    period = result["duration_residue"]
    assert 1 <= period <= certificate.horizon
    assert result["terminal_sign_residue"] in (1, result["modulus"]-1)
    epsilon = int(result["terminal_sign_residue"] != 1)
    return {"status": "complete", "width": width, "period": period, "epsilon": epsilon,
            "pulses": (1+epsilon)*period-width+1, "horizon": certificate.horizon}


def count_from_stopped_prefix(width, cut, max_prefix_states=10000, max_prefix_edges=100000,
                              max_circuit_nodes=100000, max_circuit_products=1000000,
                              max_suffix_states=5000, max_suffix_products=20000000,
                              max_suffix_matrix_rows=2000000):
    if type(width) is not int or width < 1:
        raise ValueError("positive integer width required")
    if width == 1:
        return {"status": "complete", "width": 1, "period": 1, "epsilon": 0, "pulses": 1,
                "width_one_exception": True}
    graph = stopped_prefix_graph(width, cut, max_prefix_states, max_prefix_edges)
    if isinstance(graph, dict):
        return graph
    certificate = compile_stopped_graph(graph, catalan_number(width), max_circuit_nodes, max_circuit_products)
    if isinstance(certificate, dict):
        return certificate
    result = evaluate_stopped_circuit(certificate.circuit, certificate.root, width-cut,
                                     certificate.horizon, max_states=max_suffix_states,
                                     max_products=max_suffix_products,
                                     max_matrix_rows=max_suffix_matrix_rows)
    if result["status"] != "complete_modular":
        return {**result, "construction": certificate.summary()}
    decoded = decode_stopped_certificate(certificate, result)
    return {**decoded, "construction": certificate.summary(), "contraction": result,
            "method": "explicit uniform prefix baseline; no subexponential bound"}
