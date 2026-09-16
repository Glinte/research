"""Exact edge-weight synthesis on a supplied domain, without orbit traversal.

The domain remains an input. This is not a subexponential constructor for the
canonical domain, and arithmetic level-set filtering can itself grow large.
"""

from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm

from distance_diagram import DistanceDiagram, Expr


def prefix_color(prefix):
    a, b, c = prefix
    if a == 1:
        return int(b >= 2 and c > 0)
    if b == 0:
        return int(a >= 3 and c > 0)
    return int(b >= 2)


def gate(a, b):
    if a == 0:
        return 0, b
    if a == 1:
        return b + 1, 0
    return a - 1, b + 1


def catalan_domain(n, color=None):
    if n < 1 or color not in (None, 0, 1):
        raise ValueError("positive length and color None, 0, or 1 required")
    if n < 3 and color == 1:
        raise ValueError("empty requested domain")
    diagram = DistanceDiagram(n)

    @lru_cache(None)
    def build(i, total, prefix):
        if color is not None and i == 3 and prefix:
            if prefix_color(prefix) != color:
                return None
            return build(i, total, ())
        if i == n:
            return Expr(0, 0) if total == n else None
        values = [n - total] if i == n - 1 else range(max(0, i + 1 - total), n - total + 1)
        branches = {}
        for a in values:
            memory = prefix + (a,) if color is not None and i < 3 else ()
            child = build(i + 1, total + a, memory)
            if child is not None:
                branches[a] = child
        return diagram.make(i, branches) if branches else None

    expr = build(0, 0, ())
    build.cache_clear()
    build = None
    if expr is None:
        raise ValueError("empty requested domain")
    return diagram, expr


class ExactSystem:
    """Sparse fraction-free row echelon form over Q, including an affine term."""
    def __init__(self, variables):
        self.variables = variables
        self.pivots = {}
        self.inconsistent = False
        self.rows = 0

    @staticmethod
    def normalize(row):
        divisor = 0
        for value in row.values():
            divisor = gcd(divisor, abs(value))
        if not divisor:
            return {}
        if row[min(row)] < 0:
            divisor = -divisor
        return {j: value // divisor for j, value in row.items() if value}

    def add(self, row):
        self.rows += 1
        if self.inconsistent:
            return
        row = self.normalize({j: value for j, value in row.items() if value})
        while row:
            pivot = min(row)
            if pivot == self.variables:
                self.inconsistent = True
                return
            if pivot not in self.pivots:
                self.pivots[pivot] = row
                return
            old = self.pivots[pivot]
            a, b = row[pivot], old[pivot]
            new = {j: b * value for j, value in row.items()}
            for j, value in old.items():
                new[j] = new.get(j, 0) - a * value
                if not new[j]:
                    del new[j]
            row = self.normalize(new)

    def solution(self, free=None, homogeneous=False):
        if self.inconsistent and not homogeneous:
            return None
        values = [Fraction(0)] * self.variables
        for j, value in (free or {}).items():
            values[j] = Fraction(value)
        for pivot in sorted(self.pivots, reverse=True):
            row = self.pivots[pivot]
            rhs = Fraction(0 if homogeneous else -row.get(self.variables, 0))
            rhs -= sum(value * values[j] for j, value in row.items() if pivot < j < self.variables)
            values[pivot] = rhs / row[pivot]
        return values

    def kernel(self):
        if self.inconsistent:
            raise ValueError("kernel requested from inconsistent affine system")
        return [self.solution({j: 1}, homogeneous=True) for j in range(self.variables)
                if j not in self.pivots]


class Template:
    def __init__(self, diagram, domain, memory=0):
        if diagram.order != "forward":
            raise ValueError("streaming synthesis currently uses forward coordinate order")
        if memory < 0:
            raise ValueError("nonnegative memory required")
        self.diagram, self.domain = diagram, domain
        self.cardinality = diagram.stats(domain)["cardinality"]
        self.features = {}
        self.branches = {}
        self.levels = {}
        if memory == 0:
            self.root = domain.node
            for node in diagram.reachable(domain):
                level, edges = diagram.nodes[node]
                self.levels[node] = level
                self.branches[node] = {a: child for a, _, child in edges}
        else:
            memo = {}

            def refine(node, history):
                if node == 0:
                    return 0
                key = node, history
                if key in memo:
                    return memo[key]
                level, edges = diagram.nodes[node]
                branches = {a: refine(child, (history + (a,))[-memory:]) for a, _, child in edges}
                fresh = len(self.branches) + 1
                self.branches[fresh] = branches
                self.levels[fresh] = level
                memo[key] = fresh
                return fresh

            self.root = refine(domain.node, ())
            memo.clear()
            refine = None
        for node in sorted(self.branches):
            for a in sorted(self.branches[node])[1:]:
                self.features[node, a] = len(self.features)
        self.variables = len(self.features)

    def path_features(self, state):
        node, result = self.root, {}
        for a in state:
            variable = self.features.get((node, a))
            if variable is not None:
                result[variable] = result.get(variable, 0) + 1
            node = self.branches[node][a]
        return result

    def instantiate(self, values):
        scale = lcm(*(value.denominator for value in values)) if values else 1
        # Callers of the countdown solve require scale=1; homogeneous invariant
        # vectors may be scaled freely to integer functions.
        integers = [int(value * scale) for value in values]
        converted = {0: Expr(0, 0)}
        for node in sorted(self.branches, key=lambda v: self.levels[v], reverse=True):
            level = self.levels[node]
            branches = {}
            for a, child in self.branches[node].items():
                variable = self.features.get((node, a))
                weight = integers[variable] if variable is not None else 0
                branches[a] = self.diagram.shift(converted[child], weight)
            converted[node] = self.diagram.make(level, branches)
        return converted[self.root], scale

    def equations(self, countdown=False, system_factory=ExactSystem):
        """Generate all path constraints via a polynomial streaming product.

        A product node stores input/template positions, the sweep carrier and
        whether the input prefix still matches R. Merge differences plus final
        equations span all complete-path equations, without listing those paths.
        """
        n = self.diagram.n
        period = self.cardinality
        system = system_factory(self.variables)
        initial = {self.variables: 1} if countdown else {}
        layer = {(self.root, self.root, None, True): initial}
        product_states = product_edges = 0

        def alter(form, variable, amount):
            if variable is not None:
                form[variable] = form.get(variable, 0) + amount
                if not form[variable]:
                    del form[variable]

        for i in range(n):
            next_layer = {}
            product_states += len(layer)
            for (input_node, output_node, carrier, marker), prefix_form in layer.items():
                for a, child in self.branches[input_node].items():
                    product_edges += 1
                    form = dict(prefix_form)
                    alter(form, self.features.get((input_node, a)), -1)
                    if i == 0:
                        next_output, next_carrier = output_node, a
                    else:
                        emitted, next_carrier = gate(carrier, a)
                        if emitted not in self.branches[output_node]:
                            raise ValueError("domain is not invariant under the sweep")
                        next_output = self.branches[output_node][emitted]
                        alter(form, self.features.get((output_node, emitted)), 1)
                    next_marker = marker and a == (n if i == 0 else 0)
                    key = (child, next_output, next_carrier, next_marker)
                    if key in next_layer:
                        difference = dict(form)
                        for j, value in next_layer[key].items():
                            alter(difference, j, -value)
                        system.add(difference)
                    else:
                        next_layer[key] = form
            layer = next_layer
        product_states += len(layer)
        for (input_node, output_node, carrier, marker), prefix_form in layer.items():
            assert input_node == 0
            if carrier not in self.branches[output_node]:
                raise ValueError("domain is not invariant under the sweep")
            assert self.branches[output_node][carrier] == 0
            form = dict(prefix_form)
            alter(form, self.features.get((output_node, carrier)), 1)
            if countdown and marker:
                alter(form, self.variables, -period)
            system.add(form)
        return system, {"product_states": product_states, "product_edges": product_edges,
                        "variables": self.variables, "equations": system.rows,
                        "rank": len(system.pivots), "inconsistent": system.inconsistent}


def select_value(diagram, expr, target, max_subproblems=100000):
    """Exact level-set restriction; not claimed polynomial in diagram size."""
    maximum = {0: 0}
    for node in sorted(diagram.reachable(expr), key=lambda v: diagram.nodes[v][0], reverse=True):
        maximum[node] = max(weight + maximum[child] for _, weight, child in diagram.nodes[node][1])
    memo = {}

    def visit(node, remaining):
        key = node, remaining
        if key in memo:
            return memo[key]
        if len(memo) >= max_subproblems:
            raise ValueError("level-set subproblem budget exceeded")
        if remaining < 0 or remaining > maximum[node]:
            result = None
        elif node == 0:
            result = Expr(0, 0)
        else:
            level, edges = diagram.nodes[node]
            branches = {}
            for a, weight, child in edges:
                selected = visit(child, remaining - weight)
                if selected is not None:
                    branches[a] = selected
            result = diagram.make(level, branches) if branches else None
        memo[key] = result
        return result

    result = visit(expr.node, target - expr.offset)
    count = len(memo)
    memo.clear()
    visit = None
    return result, count


def first_state(diagram, domain):
    state, node = [], domain.node
    while node:
        a, _, node = diagram.nodes[node][1][0]
        state.append(a)
    return tuple(state)
