"""Reconstruct the successful particle graph from particle_arch.cpp."""

from collections import Counter
from dataclasses import dataclass
from functools import cached_property
from subprocess import check_output


def rotate(w, t):
    t %= len(w)
    return w[t:] + w[:t]


def heights(w):
    """Integrate any time rotation of a normalized word, minimum height 1."""
    h, a = [], 0
    for c in w:
        h.append(a)
        a += (c == "U") - (c == "D")
    if a or not h:
        raise ValueError("unbalanced particle profile")
    shift = 1 - min(h)
    return tuple(b + shift for b in h)


def successors(w, allowed=None):
    """All raw next words with contact, at the same time origin as w."""
    h = heights(w) + (1,)
    if h[0] != 1:
        raise ValueError("start the input at its minimum")

    def extend(t, b, first, out, contact):
        while t < len(w):
            if allowed is not None and out not in allowed:
                return
            c = w[t]
            if (c == "D" and b < 0) or (c == "J" and b != -1):
                return
            d = b + (c == "U") - (c == "D")
            if d < 0:
                yield from extend(t + 1, 0, first, out + "D", contact or h[t+1] == 1)
                out += "J"
                b = -1
            elif d == 0:
                out += "U"
                b = -1
            else:
                out += "F"
                b = d
            t += 1
        if b == first and contact:
            yield out

    yield from extend(0, 0, 0, "", False)
    yield from extend(0, -1, -1, "", False)


@dataclass
class Graph:
    p: int
    reachable: int
    edges: int
    words: tuple[str, ...]

    @cached_property
    def rows(self):
        index = {}
        for i, w in enumerate(self.words):
            for t in range(self.p):
                index.setdefault(rotate(w, t), (i, t))
        prefixes = {w[:t] for w in index for t in range(self.p)}
        return tuple(tuple(index[k] for k in successors(w, prefixes) if k in index)
                     for w in self.words)

    @cached_property
    def cycles(self):
        """Strong components that contain a cycle, with internal edge counts."""
        seen, order = set(), []
        pred = [[] for _ in self.words]
        for i, row in enumerate(self.rows):
            for j, _ in row:
                pred[j].append(i)
        stack = [(0, False)]
        while stack:
            i, done = stack.pop()
            if done:
                order.append(i)
            elif i not in seen:
                seen.add(i)
                stack.append((i, True))
                stack.extend((j, False) for j, _ in self.rows[i])
        if len(seen) != len(self.words):
            raise ValueError("unreachable vertex")
        result = []
        while order:
            root = order.pop()
            if root not in seen:
                continue
            seen.remove(root)
            block = [root]
            for i in block:
                for j in pred[i]:
                    if j in seen:
                        block.append(j)
                        seen.remove(j)
            s = frozenset(block)
            count = sum(j in s for i in s for j, _ in self.rows[i])
            if count:
                result.append((s, count))
        return tuple(result)

    def counts(self, width):
        """All erodible states fixed by the supplied power, including empty."""
        answer, layer = [1], {0: 1}
        for _ in range(width):
            new = Counter()
            answer.append(sum(n for i, n in layer.items() if "J" not in self.words[i]))
            for i, n in layer.items():
                for j, _ in self.rows[i]:
                    new[j] += n
            layer = new
        return answer


def parse(lines):
    lines = iter(lines)
    for header in lines:
        p, reachable, edges, useful = map(int, header.split())
        words = tuple(next(lines).strip() for _ in range(useful))
        if words[0] != "F" * p or any(len(w) != p for w in words):
            raise ValueError("invalid transfer")
        yield Graph(p, reachable, edges, words)


def graphs(program, periods):
    yield from parse(check_output([program, *map(str, periods)], text=True).splitlines())


if __name__ == "__main__":
    import sys

    for graph in graphs(sys.argv[1], range(1, int(sys.argv[2]) + 1)):
        print(graph.p, graph.reachable, graph.edges, len(graph.words),
              [(len(s), count) for s, count in graph.cycles])
