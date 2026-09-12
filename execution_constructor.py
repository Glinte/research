"""Bounded construction from length alone by reusing guarded branch words.

A cache entry is a word of 2**k sweeps, applicable throughout its exact guard
box. A cache miss is split into two half-words, or one literal sweep at k=0.
This constructor is complete without caps, but has no subexponential bound.
Literal sweeps, unsuccessful lookups, and intermediate rules are reported.
"""

import argparse
from collections import defaultdict
import json
import time

from execution_certificate import ReturnObserver, verify_return
from execution_word import ExecutionGrammar
from guard_index import GuardIndex
from snaperz import catalan_number


class ConstructionLimit(RuntimeError):
    pass


class WordConstructor:
    def __init__(self, n, *, max_rules=10000, max_build_calls=100000,
                 max_guard_checks=500000, max_table_entries=1000000,
                 timeout=30.0, lookup="linear"):
        if (any(type(v) is not int or v < 1 for v in
                (max_rules, max_build_calls, max_guard_checks, max_table_entries))
                or timeout <= 0):
            raise ValueError("resource limits must be positive")
        if lookup not in ("linear", "indexed"):
            raise ValueError("lookup must be linear or indexed")
        self.grammar = ExecutionGrammar(n)
        self.lookup = lookup
        self.max_rules = max_rules
        self.max_build_calls = max_build_calls
        self.max_guard_checks = max_guard_checks
        self.max_table_entries = max_table_entries
        self.timeout = timeout
        self.started = time.monotonic()
        self.observer = ReturnObserver(self.grammar, checkpoint=self._budget)
        self.cache = defaultdict(list)
        self.cached = defaultdict(set)
        self.origins = {}
        self.indexes = {}
        self.exact_indexes = defaultdict(dict)
        self.exact_queries = 0
        self.hits_by_level = defaultdict(int)
        self.different_hits_by_level = defaultdict(int)
        self.build_calls = self.guard_checks = self.literal_sweeps = 0
        self.literal_gates = self.cache_hits = self.different_state_hits = 0
        self.reused_sweeps = self.max_level = 0
        self.certificate = None
        self.verification_seconds = 0.0

    def _budget(self):
        if time.monotonic() - self.started > self.timeout:
            raise ConstructionLimit("time_limit")
        if len(self.grammar) > self.max_rules:
            raise ConstructionLimit("rule_limit")
        if self.build_calls > self.max_build_calls:
            raise ConstructionLimit("build_limit")
        if self.guard_checks > self.max_guard_checks:
            raise ConstructionLimit("guard_limit")
        if self.observer.table_entries > self.max_table_entries:
            raise ConstructionLimit("table_limit")

    def _literal(self, state):
        """The unavoidable base operation, counted explicitly as simulation."""
        x, events = list(state), []
        for i in range(self.grammar.n - 1):
            a, b = x[i:i + 2]
            if a == 0:
                branch = "zero"
            elif a == 1:
                branch = "reset"
                x[i], x[i + 1] = b + 1, 0
            else:
                branch = "forward"
                x[i] -= 1
                x[i + 1] += 1
            events.append((i, branch))
            self.literal_gates += 1
        self.literal_sweeps += 1
        return self.grammar.word(events), tuple(x)

    def _lookup(self, level, state):
        self.build_calls += 1
        self.max_level = max(self.max_level, level)
        self._budget()
        if self.lookup == "linear":
            candidates = reversed(self.cache[level])
        elif 2**level >= 2 * self.grammar.n - 3:
            # Round 42: this long an itinerary has only one Catalan input.
            self.exact_queries += 1
            node = self.exact_indexes[level].get(state)
            candidates = () if node is None else (node,)
        else:
            index = self.indexes.get(level)
            node = None if index is None else index.find(state)
            candidates = () if node is None else (node,)
        for node in candidates:
            self.guard_checks += 1
            self._budget()
            summary = self.grammar.summary(node)
            if summary.accepts(state):
                self.cache_hits += 1
                self.reused_sweeps += 2**level
                self.different_state_hits += int(self.origins[node] != state)
                self.hits_by_level[level] += 1
                self.different_hits_by_level[level] += int(self.origins[node] != state)
                return node, summary.apply(state)
            if self.lookup == "indexed":
                raise AssertionError("index returned a word with invalid guards")
        return None

    def _register(self, level, state, node, end):
        self._budget()
        if self.grammar.summary(node).apply(state) != end:
            raise AssertionError("constructor disagrees with guarded summary")
        if node not in self.cached[level]:
            self.cached[level].add(node)
            self.cache[level].append(node)
            self.origins[node] = state
            if self.lookup == "indexed":
                if 2**level >= 2 * self.grammar.n - 3:
                    self.exact_indexes[level][state] = node
                else:
                    if level not in self.indexes:
                        self.indexes[level] = GuardIndex(self.grammar.n)
                    summary = self.grammar.summary(node)
                    self.indexes[level].add(node, summary.lower, summary.upper)
        return node, end

    def build(self, level, state):
        """Iterative depth-first evaluation, so large levels do not recurse."""
        pending = [(level, state, 0, None)]
        answer = None
        while pending:
            current, start, stage, left = pending.pop()
            if stage == 0:
                hit = self._lookup(current, start)
                if hit is not None:
                    answer = hit
                elif current == 0:
                    node, end = self._literal(start)
                    answer = self._register(current, start, node, end)
                else:
                    pending.append((current, start, 1, None))
                    pending.append((current - 1, start, 0, None))
            elif stage == 1:
                pending.append((current, start, 2, answer[0]))
                pending.append((current - 1, answer[1], 0, None))
            else:
                node = self.grammar.concat(left, answer[0])
                answer = self._register(current, start, node, answer[1])
        return answer

    def run(self):
        n = self.grammar.n
        root = (n,) + (0,) * (n - 1)
        result = {"length": n}
        try:
            self._budget()
            if n == 1:
                compact, node = self.grammar, self.grammar.empty
            else:
                for level in range(catalan_number(n).bit_length() + 1):
                    node, _ = self.build(level, root)
                    if self.observer.count(node, root):
                        marker = self.observer.first_marker(node, root)
                        sweeps = (marker - 1) // (n - 1) + 1
                        node = self.grammar.prefix_node(node, sweeps * (n - 1))
                        self._budget()
                        compact, node = self.grammar.compact(node)
                        break
                else:
                    raise AssertionError("Catalan bound passed without a return")
            # Rebuild from the serialized public interface before verification.
            certificate = compact.to_dict(node)
            verification_started = time.monotonic()
            independent, other = ExecutionGrammar.from_dict(certificate)
            result.update(verify_return(independent, other))
            self.verification_seconds = time.monotonic() - verification_started
            self._budget()
            self.certificate = certificate
            result["status"] = "verified"
        except ConstructionLimit as error:
            result["status"] = str(error)
        indexes = [index.stats() for index in self.indexes.values()]
        result.update({"lookup": self.lookup,
                       "build_calls": self.build_calls, "guard_checks": self.guard_checks,
                       "literal_sweeps": self.literal_sweeps,
                       "literal_gate_steps": self.literal_gates,
                       "cache_hits": self.cache_hits,
                       "different_state_hits": self.different_state_hits,
                       "reused_sweeps": self.reused_sweeps,
                       "max_level": self.max_level,
                       "constructed_rules": len(self.grammar),
                       "observer_entries": self.observer.table_entries,
                       "hits_by_level": dict(self.hits_by_level),
                       "different_hits_by_level": dict(self.different_hits_by_level),
                       "different_reused_sweeps": sum(2**k * v for k, v in
                                                      self.different_hits_by_level.items()),
                       "max_different_reuse_sweeps": max((2**k for k, v in
                                                          self.different_hits_by_level.items()
                                                          if v), default=0),
                       "index_boxes": sum(s["boxes"] for s in indexes),
                       "index_queries": sum(s["queries"] for s in indexes),
                       "index_coordinate_probes": sum(s["coordinate_probes"] for s in indexes),
                       "index_posting_updates": sum(s["posting_updates"] for s in indexes),
                       "index_posting_bits": sum(s["posting_bits"] for s in indexes),
                       "exact_index_queries": self.exact_queries,
                       "exact_index_entries": sum(len(index) for index in self.exact_indexes.values()),
                       "verification_seconds": self.verification_seconds,
                       "elapsed_seconds": time.monotonic() - self.started})
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int)
    parser.add_argument("--max-rules", type=int, default=10000)
    parser.add_argument("--max-build-calls", type=int, default=100000)
    parser.add_argument("--max-guard-checks", type=int, default=500000)
    parser.add_argument("--max-table-entries", type=int, default=1000000)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--lookup", choices=("linear", "indexed"), default="linear")
    parser.add_argument("--certificate", help="save a successful return grammar as JSON")
    args = parser.parse_args()
    try:
        constructor = WordConstructor(args.length, max_rules=args.max_rules,
                                      max_build_calls=args.max_build_calls,
                                      max_guard_checks=args.max_guard_checks,
                                      max_table_entries=args.max_table_entries,
                                      timeout=args.timeout, lookup=args.lookup)
        result = constructor.run()
        if args.certificate and constructor.certificate is not None:
            with open(args.certificate, "w") as stream:
                json.dump(constructor.certificate, stream, separators=(",", ":"))
                stream.write("\n")
    except (ValueError, OSError) as error:
        parser.exit(1, f"execution construction failed: {error}\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
