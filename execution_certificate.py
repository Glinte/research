"""Count exact Snaperz pulses from a supplied ordered return grammar.

No orbit simulation, integer factorization, or supplied phase labels are used.
Root markers are counted by sums of univariate functions of input coordinates.
"""

import argparse
import json

from execution_word import ExecutionGrammar
from snaperz import height


class ReturnObserver:
    """Sparse tables H_i(v), for 0<=v<=n, counting gate-0 root resets.

    Each table is meaningful on its corresponding summary's legal box.
    Storage is at most O(s*n**2); sparse dictionaries avoid allocating zeros.
    A marker is the event (gate 0, reset, right input n-1). It signifies an
    actual root return on nonnegative states of total mass n; verify_return
    additionally enforces the canonical sweep schedule and initial root.
    """

    def __init__(self, grammar, checkpoint=None):
        self.grammar = grammar
        self._tables = []
        self.table_entries = 0
        self.checkpoint = checkpoint

    def tables(self, node):
        grammar = self.grammar
        grammar.summary(node)
        n = grammar.n
        while len(self._tables) <= node:
            current = len(self._tables)
            rule = grammar._rules[current]
            result = [{} for _ in range(n)]
            if rule[0] == "event" and rule[1:] == (0, "reset"):
                result[1][n - 1] = 1
            elif rule[0] == "concat":
                left, right = rule[1:]
                first = grammar.summary(left)
                result = [dict(table) for table in self._tables[left]]
                for i, table in enumerate(self._tables[right]):
                    target = result[first.permutation[i]]
                    for value, count in table.items():
                        original = value - first.offsets[i]
                        if 0 <= original <= n:
                            target[original] = target.get(original, 0) + count
            summary = grammar.summary(current)
            # These entries can never contribute on the legal input domain.
            result = tuple({v: count for v, count in table.items()
                            if lo <= v <= hi}
                           for table, lo, hi in zip(result, summary.lower, summary.upper))
            self._tables.append(result)
            self.table_entries += sum(len(table) for table in result)
            if self.checkpoint is not None:
                self.checkpoint()
        return self._tables[node]

    def count(self, node, state):
        summary = self.grammar.summary(node)
        if not summary.accepts(state):
            raise ValueError("state violates an execution guard or bound")
        return sum(table.get(value, 0) for table, value in zip(self.tables(node), state))

    def first_marker(self, node, state):
        """One-based event index of the first marked reset; no expansion."""
        if self.count(node, state) == 0:
            raise ValueError("word contains no marked return")
        skipped = 0
        while self.grammar._rules[node][0] == "concat":
            _, left, right = self.grammar._rules[node]
            if self.count(left, state):
                node = left
            else:
                summary = self.grammar.summary(left)
                skipped += summary.length
                state = summary.apply(state)
                node = right
        return skipped + 1


def verify_return(grammar, node):
    n = grammar.n
    summary = grammar.summary(node)
    root = (n,) + (0,) * (n - 1)
    if n == 1:
        if summary.length:
            raise ValueError("length one has no gates")
        return {"period": 1, "epsilon": 0, "pulses": 1,
                "midpoint": None, "supplied_sweeps": 0, "root_returns": 0,
                "event_length": 0, "grammar_rules": len(grammar.rules)}
    if (not summary.length or not summary.scheduled or summary.first_gate != 0
            or summary.length % (n - 1)):
        raise ValueError("word must consist of positive complete canonical sweeps")
    if summary.apply(root) != root:
        raise ValueError("word does not return the root")
    observer = ReturnObserver(grammar)
    returns = observer.count(node, root)
    sweeps = summary.length // (n - 1)
    if not returns or sweeps % returns:
        raise ValueError("inconsistent return multiplicity")
    period = sweeps // returns
    # An independent traversal of the marked DAG checks the multiplicity result.
    if observer.first_marker(node, root) != (period - 1) * (n - 1) + 1:
        raise ValueError("inconsistent first-return location")
    midpoint = None
    epsilon = 0
    if period % 2 == 0:
        midpoint = grammar.prefix(node, (period // 2) * (n - 1)).apply(root)
        epsilon = int(height(midpoint) == 1)
    return {"period": period, "epsilon": epsilon,
            "pulses": (1 + epsilon) * period - n + 1,
            "midpoint": midpoint, "supplied_sweeps": sweeps,
            "root_returns": returns, "event_length": summary.length,
            "grammar_rules": len(grammar.rules)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", help="JSON execution grammar")
    args = parser.parse_args()
    try:
        with open(args.certificate) as stream:
            data = json.load(stream)
        grammar, node = ExecutionGrammar.from_dict(data)
        result = verify_return(grammar, node)
    except (ValueError, KeyError, TypeError, OSError) as error:
        parser.exit(1, f"invalid execution certificate: {error}\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
