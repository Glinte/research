"""Weighted grammars for supplied reset words, not canonical constructors.

Every terminal is a positive reset height. Its physical duration equals
its value. Building a grammar from a list explicitly consumes that list.
The subsequent transformations operate on rules without expanding words.
"""

from dataclasses import dataclass
from functools import lru_cache


# Root-aligned suffix of the certified 112-reset block. See the arbitrary-
# suffix certificates in arithmetic-induction-closure.md, not just L=17.
TEMPLATE = (
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2, 10,
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2, 12,
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2, 12,
    2, 4, 2, 6, 2, 4, 2, 14, 2, 4, 2, 6, 2, 4, 2, 12,
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2, 12,
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2, 10,
    2, 4, 2, 6, 2, 4, 2, 10, 2, 4, 2, 6, 2, 4, 2,
)


@dataclass(frozen=True)
class Node:
    value: int | None
    left: int | None
    right: int | None
    length: int
    weight: int
    depth: int


class Grammar:
    """Binary concatenation DAG; None represents the empty word."""

    def __init__(self):
        self.nodes = []
        self._intern = {}

    def _node(self, key, node):
        if key not in self._intern:
            self._intern[key] = len(self.nodes)
            self.nodes.append(node)
        return self._intern[key]

    def terminal(self, value):
        if type(value) is not int or value < 1:
            raise ValueError("positive integer reset heights required")
        return self._node(("v", value), Node(value, None, None, 1, value, 0))

    def join(self, left, right):
        if left is None:
            return right
        if right is None:
            return left
        a, b = self.nodes[left], self.nodes[right]
        return self._node(("c", left, right), Node(
            None, left, right, a.length + b.length, a.weight + b.weight,
            1 + max(a.depth, b.depth)))

    def from_word(self, values):
        """Balanced pairing with sharing; input scan is not accelerated."""
        row = [self.terminal(v) for v in values]
        while len(row) > 1:
            row = [self.join(row[i], row[i + 1] if i + 1 < len(row) else None)
                   for i in range(0, len(row), 2)]
        return row[0] if row else None

    def at(self, root, index):
        if root is None or not 0 <= index < self.nodes[root].length:
            raise IndexError("word index out of range")
        node = self.nodes[root]
        while node.value is None:
            left = self.nodes[node.left]
            if index < left.length:
                node = left
            else:
                index -= left.length
                node = self.nodes[node.right]
        return node.value

    def locate(self, root, time):
        """Return (reset index, height, local sweep offset) by weight."""
        if root is None or not 0 <= time < self.nodes[root].weight:
            raise IndexError("physical time out of range")
        node, index = self.nodes[root], 0
        while node.value is None:
            left = self.nodes[node.left]
            if time < left.weight:
                node = left
            else:
                index += left.length
                time -= left.weight
                node = self.nodes[node.right]
        return index, node.value, time

    def head_pair(self, root, time):
        """First two occupancies of a valid cyclic reset history only.

        This routine does not certify physical realizability of the word.
        """
        if root is None:
            raise ValueError("a nonempty cyclic history is required")
        node = self.nodes[root]
        index, height, offset = self.locate(root, time % node.weight)
        following = self.at(root, (index + 1) % node.length)
        return height - offset, (0 if offset == 0 else following - 1)

    def morphism(self, root, replacement):
        """Replace terminals by words, memoizing every source rule."""
        target = Grammar()

        @lru_cache(None)
        def visit(index):
            if index is None:
                return None
            node = self.nodes[index]
            if node.value is not None:
                return target.from_word(replacement(node.value))
            return target.join(visit(node.left), visit(node.right))

        return target, visit(root)

    def project(self, root, modulus, residue=0):
        """Select positions congruent to residue without expanding the word.

        At most modulus memo entries are needed per source rule.
        """
        if modulus < 1 or not 0 <= residue < modulus:
            raise ValueError("positive modulus and canonical residue required")
        target = Grammar()

        @lru_cache(None)
        def visit(index, phase):
            if index is None:
                return None
            node = self.nodes[index]
            if phase >= node.length:
                return None
            if node.value is not None:
                return target.terminal(node.value)
            left = self.nodes[node.left]
            return target.join(visit(node.left, phase),
                               visit(node.right, (phase - left.length) % modulus))

        return target, visit(root, residue)

    def inflate(self, root):
        """Map a normalized F_(31,435) head to its 112 physical resets."""
        return self.morphism(root, lambda value: (value + 16,) + TEMPLATE)

    def residual(self, root):
        """Extract holes, assuming the supplied root-aligned template law.

        This does not check that intervening symbols equal TEMPLATE.
        """
        selected, start = self.project(root, 112)
        return selected.morphism(start, lambda value: (value - 16,))

    def size(self, root):
        seen, pending = set(), [root]
        while pending:
            index = pending.pop()
            if index is None or index in seen:
                continue
            seen.add(index)
            node = self.nodes[index]
            if node.value is None:
                pending.extend((node.left, node.right))
        return len(seen)


def reset_heights(heads):
    """Root-aligned positive reset heights from an explicitly supplied lap."""
    return [head for t, head in enumerate(heads) if heads[t - 1] == 1]
