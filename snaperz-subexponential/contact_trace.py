"""Shared finite contact words with exact next-hit queries.

Rows describe positive-time states. Bit k-1 is contact at cut k; cut
zero is implicit and always present. No physical realization is assumed
by this word algebra. Its caller must construct traces from valid moves.
"""

from collections import Counter
from weakref import WeakValueDictionary

from erasure_marginal_clock import natural


class TraceLimit(Exception):
    pass


class Trace:
    __slots__ = ('identity', 'kind', 'args', 'length', 'mask', 'height',
                 'depth', '__weakref__')

    def __init__(self, identity, kind, args, length, mask, height, depth):
        self.identity, self.kind, self.args = identity, kind, args
        self.length, self.mask = length, mask
        self.height, self.depth = height, depth


class TraceFactory:
    def __init__(self, node_cap=500_000, charge=None, work=None):
        natural(node_cap, 'node_cap')
        self.node_cap = node_cap
        self.work = Counter() if work is None else work
        self._charge = charge
        self.nodes = WeakValueDictionary()
        self.serial = 0
        self.empty = Trace(0, 'constant', (), 0, 0, 0, 0)

    def charge(self, key, amount=1):
        if self._charge is None:
            self.work[key] += amount
        else:
            self._charge(key, amount)

    def _lookup(self, key):
        self.charge('trace_intern_lookups')
        found = self.nodes.get(key)
        if found is not None:
            self.charge('trace_intern_hits')
        return found

    def _new(self, key, kind, args, length, mask, height, depth):
        if len(self.nodes) >= self.node_cap:
            raise TraceLimit('node_cap')
        self.charge('trace_nodes_created')
        self.serial += 1
        result = Trace(self.serial, kind, args, length, mask, height, depth)
        self.nodes[key] = result
        self.work['peak_live_trace_nodes'] = max(
            self.work['peak_live_trace_nodes'], len(self.nodes))
        self.work['maximum_trace_depth'] = max(self.work['maximum_trace_depth'], depth)
        self.work['maximum_trace_clock_bits'] = max(
            self.work['maximum_trace_clock_bits'], length.bit_length())
        self.work['maximum_trace_mask_bits'] = max(
            self.work['maximum_trace_mask_bits'], mask.bit_length())
        return result

    def constant(self, mask, length=1):
        natural(mask, 'mask')
        natural(length, 'length')
        if not length:
            return self.empty
        key = ('constant', mask, length)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'constant', (), length, mask, 0, 1)

    def _cat(self, first, second):
        key = ('concat', first.identity, second.identity)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'concat', (first, second), first.length + second.length,
            first.mask | second.mask, 1 + max(first.height, second.height),
            1 + max(first.depth, second.depth))

    def _balance(self, left, right):
        if left.height > right.height + 1:
            a, b = left.args
            if a.height >= b.height:
                return self._cat(a, self._cat(b, right))
            b0, b1 = b.args
            return self._cat(self._cat(a, b0), self._cat(b1, right))
        if right.height > left.height + 1:
            a, b = right.args
            if b.height >= a.height:
                return self._cat(self._cat(left, a), b)
            a0, a1 = a.args
            return self._cat(self._cat(left, a0), self._cat(a1, b))
        return self._cat(left, right)

    def concat(self, first, second):
        self.charge('trace_concatenations')
        if not first.length:
            return second
        if not second.length:
            return first
        if first.kind == second.kind == 'constant' and first.mask == second.mask:
            return self.constant(first.mask, first.length + second.length)
        if first.height > second.height + 1:
            a, b = first.args
            return self._balance(a, self.concat(b, second))
        if second.height > first.height + 1:
            a, b = second.args
            return self._balance(self.concat(first, a), b)
        return self._cat(first, second)

    def repeat(self, node, copies):
        natural(copies, 'copies')
        if not copies or not node.length:
            return self.empty
        if copies == 1:
            return node
        if node.kind == 'constant':
            return self.constant(node.mask, node.length * copies)
        if node.kind == 'repeat':
            base, previous = node.args
            return self.repeat(base, previous * copies)
        key = ('repeat', node.identity, copies)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'repeat', (node, copies), node.length * copies,
            node.mask, 0, node.depth + 1)

    def restrict(self, node, width):
        natural(width, 'width')
        mask = node.mask & ((1 << width) - 1)
        if mask == node.mask:
            return node
        if not mask or node.kind == 'constant':
            return self.constant(mask, node.length)
        if node.kind == 'crop':
            return self.restrict(node.args[0], min(width, node.args[1]))
        key = ('crop', node.identity, width)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'crop', (node, width), node.length, mask, 0, node.depth + 1)

    def shift(self, node, offset):
        natural(offset, 'offset')
        if not offset or not node.mask:
            return node
        if node.kind == 'constant':
            return self.constant(node.mask << offset, node.length)
        if node.kind == 'shift':
            return self.shift(node.args[0], node.args[1] + offset)
        key = ('shift', node.identity, offset)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'shift', (node, offset), node.length, node.mask << offset,
            0, node.depth + 1)

    def product(self, left, right, offset):
        natural(offset, 'offset')
        if left.length != right.length or left.mask >> offset:
            raise ValueError('equal-duration traces with disjoint spatial cuts required')
        if not left.mask:
            return self.shift(right, offset)
        if not right.mask:
            return left
        mask = left.mask | (right.mask << offset)
        if left.kind == right.kind == 'constant':
            return self.constant(mask, left.length)
        key = ('product', left.identity, right.identity, offset)
        found = self._lookup(key)
        return found if found is not None else self._new(
            key, 'product', (left, right, offset), left.length, mask,
            0, 1 + max(left.depth, right.depth))

    def slice(self, node, start, length):
        natural(start, 'start')
        natural(length, 'length')
        if start + length > node.length:
            raise ValueError('slice outside trace')
        if not length:
            return self.empty
        if start == 0 and length == node.length:
            return node
        if node.kind == 'constant':
            return self.constant(node.mask, length)
        if node.kind == 'slice':
            return self.slice(node.args[0], start + node.args[1], length)
        key = ('slice', node.identity, start, length)
        found = self._lookup(key)
        if found is not None:
            return found
        mask = self.range_or(node, start, start + length)
        if not mask:
            return self.constant(0, length)
        return self._new(key, 'slice', (node, start), length, mask, 0, node.depth + 1)

    def range_or(self, node, start, stop):
        """Exact union of contact bits in a half-open time range."""
        if not 0 <= start <= stop <= node.length:
            raise ValueError('range outside trace')
        answer = 0
        pending = [(node, start, stop, node.mask, 0)]
        while pending:
            item, a, b, keep, shift = pending.pop()
            self.charge('trace_range_nodes')
            if a == b or not item.mask & keep:
                continue
            if (a == 0 and b == item.length) or item.kind == 'constant':
                answer |= (item.mask & keep) << shift
                continue
            kind, args = item.kind, item.args
            if kind == 'concat':
                left, right = args
                if a < left.length:
                    pending.append((left, a, min(b, left.length), keep, shift))
                if b > left.length:
                    pending.append((right, max(0, a - left.length),
                                    b - left.length, keep, shift))
            elif kind == 'slice':
                pending.append((args[0], a + args[1], b + args[1], keep, shift))
            elif kind == 'crop':
                pending.append((args[0], a, b, keep & ((1 << args[1]) - 1), shift))
            elif kind == 'shift':
                pending.append((args[0], a, b, keep >> args[1], shift + args[1]))
            elif kind == 'product':
                left, right, offset = args
                pending.append((left, a, b, keep & ((1 << offset) - 1), shift))
                pending.append((right, a, b, keep >> offset, shift + offset))
            elif kind == 'repeat':
                base = args[0]
                q0, r0 = divmod(a, base.length)
                q1, r1 = divmod(b - 1, base.length)
                if q0 == q1:
                    pending.append((base, r0, r1 + 1, keep, shift))
                elif q1 - q0 >= 2 or r0 == 0 or r1 + 1 == base.length:
                    answer |= (base.mask & keep) << shift
                else:
                    pending.append((base, r0, base.length, keep, shift))
                    pending.append((base, 0, r1 + 1, keep, shift))
            else:
                raise AssertionError(kind)
        return answer

    def first(self, node, cut, start=0, stop=None):
        """First index in [start,stop) having the chosen contact, or None."""
        natural(cut, 'cut')
        stop = node.length if stop is None else stop
        if not 0 <= start <= stop <= node.length:
            raise ValueError('query outside trace')
        self.charge('trace_first_queries')
        if start == stop:
            return None
        if cut == 0:
            return start
        pending = [(node, cut, start, stop, 0)]
        while pending:
            item, k, a, b, origin = pending.pop()
            self.charge('trace_first_nodes')
            if a == b or not item.mask & (1 << (k - 1)):
                continue
            kind, args = item.kind, item.args
            if kind == 'constant':
                return origin + a
            if kind == 'concat':
                left, right = args
                if b > left.length:
                    pending.append((right, k, max(0, a - left.length),
                                    b - left.length, origin + left.length))
                if a < left.length:
                    pending.append((left, k, a, min(b, left.length), origin))
            elif kind == 'slice':
                pending.append((args[0], k, a + args[1], b + args[1], origin - args[1]))
            elif kind == 'crop':
                pending.append((args[0], k, a, b, origin))
            elif kind == 'shift':
                if k > args[1]:
                    pending.append((args[0], k - args[1], a, b, origin))
            elif kind == 'product':
                left, right, offset = args
                pending.append((left if k <= offset else right,
                                k if k <= offset else k - offset, a, b, origin))
            elif kind == 'repeat':
                base = args[0]
                q, r = divmod(a, base.length)
                next_copy = (q + 1) * base.length
                if b > next_copy:
                    pending.append((base, k, 0, min(base.length, b - next_copy),
                                    origin + next_copy))
                pending.append((base, k, r, min(base.length, b - q * base.length),
                                origin + q * base.length))
            else:
                raise AssertionError(kind)
        return None

    def events(self, node, marker):
        natural(marker, 'marker')
        result = []
        elapsed = 0
        while marker and elapsed < node.length:
            hit = self.first(node, marker - 1, elapsed)
            if hit is None:
                break
            elapsed = hit + 1
            result.append(elapsed)
            marker -= 1
        self.charge('trace_event_coordinates', len(result))
        return tuple(result)

    def eroding(self, node, width, events):
        """Crop ordinary contacts to the surviving full eroder after each event."""
        result = self.empty
        start = 0
        remaining = width
        for event in events:
            boundary = event - 1
            if boundary > start:
                part = self.restrict(self.slice(node, start, boundary - start), remaining)
                result = self.concat(result, part)
            remaining -= 1
            start = boundary
        result = self.concat(result, self.restrict(
            self.slice(node, start, node.length - start), remaining))
        return result
