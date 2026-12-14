"""Verify the leaf ordering, linear grammar and isolated retiming."""

import unittest

from rank_gap_leaves import (
    Grammar, contracted, cycle, leaf_row, ordered, path_count, replay, retimed,
)
from rank_gap_root import Event, graph
from rank_gap_extract import packed
from rank_gap_word import marks
from rank_release_images import Lap


def direct(lap):
    """Keep actual leaf lists in each queue in chronological order."""
    queues = [[] for _ in range(lap.n+1)]
    labels = [None]*len(lap.rows)
    delayed = 0
    rows = lap.rows[1:] + lap.rows[:1]
    for t, events in enumerate(marks(rows)):
        queues[1] = [t]
        for a in sorted(events, reverse=True):
            if not queues[a]:
                continue
            start, y = events[a]
            i = queues[a][-1]
            assert queues[a][0] > start
            delayed += (i < t-1)
            labels[i] = Event(a, y)
            queues[len(y)].extend(queues[a])
            queues[a] = []
        assert [x for q in reversed(queues) for x in q] == list(range(t+1))
    return tuple(labels), delayed


class LeafTests(unittest.TestCase):
    def test_from_index(self):
        for n in (3, 12, 13, 19, 25):
            answer, index, _ = packed(n)
            grammar = Grammar(*ordered(index.children(), n, index.sinks))
            self.assertEqual(len(list(grammar.letters())), answer["period"])
            self.assertEqual(ordered(index.children(), n, index.sinks),
                             ordered(graph(n)[0], n))

    def test_order_and_grammar(self):
        delayed = 0
        for n in range(2, 22):
            lap = Lap(n)
            children, _ = graph(n)
            rules, sinks = ordered(children, n)
            grammar = Grammar(rules, sinks)
            self.assertLessEqual(len(grammar.joins)-1, 3*len(rules))
            for v, kids in rules.items():
                if not kids:
                    continue
                for w, outer in rules.items():
                    if v.cut != w.cut or len(kids) > len(outer) or kids[0] not in outer:
                        continue
                    i = outer.index(kids[0])
                    self.assertEqual(outer[i:i+len(kids)], kids)
            expected, skips = direct(lap)
            delayed += skips
            self.assertEqual(tuple(grammar.letters()), expected)
            self.assertLessEqual(len(rules), (n-1)*len(set(expected)))
            parents = contracted(grammar.joins, grammar.start, n)
            self.assertEqual(path_count(parents), len(expected))
            seen = {v: set() for v in expected}
            stack = []
            for v in expected:
                collected = []
                while stack and len(stack[-1].row) < len(v.row):
                    collected.append(stack.pop())
                nodes = []
                x = v
                while rules[x]:
                    nodes.extend(rules[x][:-1])
                    x = rules[x][-1]
                self.assertEqual(nodes, collected[::-1])
                self.assertEqual(len(set(nodes)), len(nodes))
                for child in nodes:
                    seen[child].add(v)
                stack.append(v)
            self.assertEqual(seen, parents)
            for t, v in enumerate(expected):
                row = lap.rows[(t+1) % len(expected)]
                self.assertEqual(leaf_row(v), row[:len(v.row)])
                current = v
                while rules[current]:
                    current = rules[current][-1]
                self.assertEqual(current.cut, 1)
                self.assertEqual(current.row, row[:len(current.row)])
                self.assertEqual(current.row.count(0), row.count(0))
        self.assertGreater(delayed, 100)

    def test_replay(self):
        for n in range(2, 15):
            lap = Lap(n)
            word, _ = direct(lap)
            intervals = {}
            for i in range(len(word)):
                seen = 0
                widest = word[i]
                for t in range(i, len(word)):
                    if len(word[t].row) > len(widest.row):
                        widest = word[t]
                    b = len(widest.row)
                    seen |= lap.masks[t]
                    self.assertFalse(seen >> b & 1)
                    intervals.setdefault(b, set()).update(range(i, t+1))
                    if t-i in (0, 1, 3, 10, 31):
                        self.assertEqual(replay(word[i:t+1]), word[i:t+1])
            for b, times in intervals.items():
                for t in times:
                    y = lap.rows[(t+1) % len(word)][:b]
                    self.assertEqual(retimed(cycle(y), 0), word[t])
