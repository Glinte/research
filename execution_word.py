"""Exact guarded execution of grammar-compressed, labelled branch words.

The bounded state domain is {0,...,n}**n. A summary describes one prescribed
word, not all possible executions of a sweep or a compact power of the sweep.
Rules are topologically ordered: empty, event, or binary concatenation.
"""

from dataclasses import dataclass


def _integer(value):
    return type(value) is int


@dataclass(frozen=True)
class Summary:
    n: int
    length: int
    permutation: tuple
    offsets: tuple
    lower: tuple
    upper: tuple
    first_gate: int | None
    scheduled: bool

    def accepts(self, state):
        return (len(state) == self.n
                and all(_integer(x) and lo <= x <= hi
                        for x, lo, hi in zip(state, self.lower, self.upper)))

    def apply(self, state):
        if not self.accepts(state):
            raise ValueError("state violates an execution guard or bound")
        return tuple(state[j] + c
                     for j, c in zip(self.permutation, self.offsets))


def identity(n):
    if not _integer(n) or n < 1:
        raise ValueError("length must be a positive integer")
    return Summary(n, 0, tuple(range(n)), (0,) * n, (0,) * n,
                   (n,) * n, None, True)


def event_summary(n, gate, branch):
    result = identity(n)
    if not _integer(gate) or not 0 <= gate < n - 1:
        raise ValueError("gate index out of range")
    if branch not in ("zero", "forward", "reset"):
        raise ValueError("unknown branch")
    permutation = list(result.permutation)
    offsets = [0] * n
    lower, upper = [0] * n, [n] * n
    if branch == "zero":
        upper[gate] = 0
    elif branch == "forward":
        lower[gate] = 2
        upper[gate + 1] = n - 1
        offsets[gate], offsets[gate + 1] = -1, 1
    else:
        lower[gate] = upper[gate] = 1
        upper[gate + 1] = n - 1
        permutation[gate], permutation[gate + 1] = gate + 1, gate
        offsets[gate], offsets[gate + 1] = 1, -1
    return Summary(n, 1, tuple(permutation), tuple(offsets), tuple(lower),
                   tuple(upper), gate, True)


def compose(first, second):
    """Execute first, then second; pull back every second-word guard."""
    if first.n != second.n:
        raise ValueError("summary lengths differ")
    n = first.n
    lower, upper = list(first.lower), list(first.upper)
    for i, j in enumerate(first.permutation):
        lower[j] = max(lower[j], second.lower[i] - first.offsets[i])
        upper[j] = min(upper[j], second.upper[i] - first.offsets[i])
    permutation = tuple(first.permutation[j] for j in second.permutation)
    offsets = tuple(first.offsets[j] + c
                    for j, c in zip(second.permutation, second.offsets))
    scheduled = first.scheduled and second.scheduled
    if first.length and second.length:
        scheduled = scheduled and (
            second.first_gate == (first.first_gate + first.length) % (n - 1))
    start = first.first_gate if first.length else second.first_gate
    return Summary(n, first.length + second.length, permutation, offsets,
                   tuple(lower), tuple(upper), start, scheduled)


class ExecutionGrammar:
    """A shared DAG of immutable rules, with cached exact summaries.

    Building from an explicit trace is allowed for diagnostics, but is not a
    uniform fast constructor. The verifier and prefix evaluator never expand
    rules into event lists.
    """

    def __init__(self, n):
        identity(n)
        self.n = n
        self._rules = []
        self._intern = {}
        self._summaries = []
        self.empty = self.add(("empty",))

    @property
    def rules(self):
        return tuple(self._rules)

    def __len__(self):
        return len(self._rules)

    def _check_node(self, node):
        if not _integer(node) or not 0 <= node < len(self._rules):
            raise ValueError("invalid rule reference")

    def add(self, rule):
        rule = tuple(rule)
        if rule == ("empty",):
            pass
        elif len(rule) == 3 and rule[0] == "event":
            event_summary(self.n, rule[1], rule[2])
        elif len(rule) == 3 and rule[0] == "concat":
            self._check_node(rule[1])
            self._check_node(rule[2])
        else:
            raise ValueError("invalid grammar rule")
        if rule not in self._intern:
            self._intern[rule] = len(self._rules)
            self._rules.append(rule)
        return self._intern[rule]

    def event(self, gate, branch):
        return self.add(("event", gate, branch))

    def concat(self, first, second):
        self._check_node(first)
        self._check_node(second)
        if first == self.empty:
            return second
        if second == self.empty:
            return first
        return self.add(("concat", first, second))

    def word(self, events):
        """Balanced grammar from an explicit iterable; diagnostic input only."""
        layer = [self.event(i, branch) for i, branch in events]
        if not layer:
            return self.empty
        while len(layer) > 1:
            layer = [self.concat(layer[i], layer[i + 1])
                     if i + 1 < len(layer) else layer[i]
                     for i in range(0, len(layer), 2)]
        return layer[0]

    def power(self, node, exponent):
        self._check_node(node)
        if not _integer(exponent) or exponent < 0:
            raise ValueError("exponent must be a nonnegative integer")
        result = self.empty
        while exponent:
            if exponent & 1:
                result = self.concat(result, node)
            exponent >>= 1
            if exponent:
                node = self.concat(node, node)
        return result

    def summary(self, node):
        self._check_node(node)
        while len(self._summaries) <= node:
            rule = self._rules[len(self._summaries)]
            if rule[0] == "empty":
                result = identity(self.n)
            elif rule[0] == "event":
                result = event_summary(self.n, rule[1], rule[2])
            else:
                result = compose(self._summaries[rule[1]], self._summaries[rule[2]])
            self._summaries.append(result)
        return self._summaries[node]

    def prefix(self, node, length):
        """Summarize an event prefix without expansion or Python recursion."""
        whole = self.summary(node)
        if not _integer(length) or not 0 <= length <= whole.length:
            raise ValueError("prefix length out of range")
        result = identity(self.n)
        while length:
            current = self.summary(node)
            if length == current.length:
                return compose(result, current)
            _, left, right = self._rules[node]
            left_summary = self.summary(left)
            if length <= left_summary.length:
                node = left
            else:
                result = compose(result, left_summary)
                length -= left_summary.length
                node = right
        return result

    def prefix_node(self, node, length):
        """Construct at most one new concatenation per level of a prefix."""
        whole = self.summary(node)
        if not _integer(length) or not 0 <= length <= whole.length:
            raise ValueError("prefix length out of range")
        result = self.empty
        while length:
            current = self.summary(node)
            if length == current.length:
                return self.concat(result, node)
            _, left, right = self._rules[node]
            size = self.summary(left).length
            if length <= size:
                node = left
            else:
                result = self.concat(result, left)
                length -= size
                node = right
        return result

    def compact(self, node):
        """Copy only reachable rules; discarded construction work still counts."""
        self._check_node(node)
        reachable, pending = set(), [node]
        while pending:
            current = pending.pop()
            if current in reachable:
                continue
            reachable.add(current)
            rule = self._rules[current]
            if rule[0] == "concat":
                pending.extend(rule[1:])
        result, references = ExecutionGrammar(self.n), {}
        for current in sorted(reachable):
            rule = self._rules[current]
            if rule[0] == "concat":
                rule = ("concat", references[rule[1]], references[rule[2]])
            references[current] = result.add(rule)
        return result, references[node]

    def to_dict(self, root):
        self._check_node(root)
        return {"version": 1, "length": self.n,
                "rules": [list(rule) for rule in self._rules], "root": root}

    @classmethod
    def from_dict(cls, data):
        if not isinstance(data, dict) or data.get("version") != 1:
            raise ValueError("unsupported grammar format")
        grammar = cls(data["length"])
        references = []
        if not isinstance(data["rules"], list):
            raise ValueError("rules must be a list")
        for raw in data["rules"]:
            if not isinstance(raw, list) or not raw:
                raise ValueError("invalid grammar rule")
            rule = tuple(raw)
            if rule[0] == "concat":
                if (len(rule) != 3 or any(not _integer(i) or not 0 <= i < len(references)
                                          for i in rule[1:])):
                    raise ValueError("references must point to earlier rules")
                rule = ("concat", references[rule[1]], references[rule[2]])
            references.append(grammar.add(rule))
        root = data["root"]
        if not _integer(root) or not 0 <= root < len(references):
            raise ValueError("invalid root rule")
        return grammar, references[root]
