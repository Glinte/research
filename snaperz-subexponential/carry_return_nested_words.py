"""Concatenation grammars with interleaved terminals. See carry-return-nested.md."""

from math import gcd, lcm
from typing import NamedTuple

from carry_return_linear import _field_update, _modular_update, _template
from carry_return_strides import Stripe, count
from local_history_words import Progression, Words, combine


def small_prime_stride(limit, cutoff):
    """LCM of all integers at most limit with prime factors at most cutoff."""
    if type(limit) is not int or type(cutoff) is not int or min(limit, cutoff) < 1:
        raise ValueError('use positive integers')
    stride = 1
    for d in range(2, min(limit, cutoff)+1):
        power = d
        while power <= limit//d:
            power *= d
        stride = lcm(stride, power)
    return stride


def _lane_nonzero(words, streams, start, length, modulus):
    """First bad offset in an interval, using one scan across all strides."""
    r = len(streams)
    margin = 1 if modulus is None else modulus.bit_length()-1
    bases, lanes = {}, {}
    end = best = start+length
    pending = [(start, 1, length)]
    while pending:
        first, step, size = pending.pop()
        if first >= best:
            continue
        if size == 1:
            total = sum(words.at(x, first) for x in streams)
            if (total % modulus if modulus else total):
                best = first
            continue

        # A previous node in the same lane cannot have diverged at a
        # stride split. Bisections visit its earlier positions first.
        u, a = divmod(first, step)
        k = 1 << (size-1).bit_length()
        if u-k >= count(start, a, step) and u+2*k <= count(end, a, step):
            if (a, step) not in lanes:
                lanes[a, step] = tuple(words.sample(x, a, step) for x in streams)
            width = (k-1)//(r*margin)+1
            templates, offsets = zip(*(_template(words, x, u, k, width)
                                       for x in lanes[a, step]))
            if None in templates:
                m = words.value[offsets[templates.index(None)]].stride
                for i in reversed(range(min(size, m))):
                    pending.append((first+i*step, step*m, count(size, i, m)))
                continue

            # Nodes of scale k occupy more than k/2 positions. Distinct
            # starts in the same phase differ by at least 2k positions.
            key = a, step, k, (2*u//k) % 6, templates
            if modulus and modulus != 2:
                parts = bases.setdefault(key, [(modulus, (None,)*r)])
                if not _modular_update(parts, offsets, modulus):
                    continue
            elif not _field_update(bases, key, offsets, modulus == 2):
                continue

        half = size//2
        pending.append((first+half*step, step, size-half))
        pending.append((first, step, half))
    return best-start


class NestedWords(Words):
    """Use integer letters and interleavings. A zero root is the empty word."""

    def __init__(self):
        super().__init__()
        self.parts = {}
        self.images = {}
        self.sums = {}

    def interleave(self, lanes):
        lanes = tuple(lanes)
        n, m = sum(self.size[x] for x in lanes), len(lanes)
        if m < 1 or any(self.size[x] != count(n, i, m) for i, x in enumerate(lanes)):
            raise ValueError('incompatible interleaved lane lengths')
        if m == 1:
            return lanes[0]
        if n <= m:
            x = 0
            for y in lanes:
                x = self.join(x, y)
            return x
        # An atomic terminal for the outer concatenation tree. Its AVL
        # height is one, irrespective of the guaranteed positive bit length.
        word = self.letter(Stripe(lanes, n))
        self.size[word] = n
        return word

    def terminal(self, x):
        return self.size[x] > 1 and not self.children[x]

    def at(self, x, i):
        if not 0 <= i < self.size[x]:
            raise IndexError(i)
        while self.size[x] > 1:
            if self.children[x]:
                left, right = self.children[x]
                if i < self.size[left]:
                    x = left
                else:
                    i -= self.size[left]
                    x = right
            else:
                piece = self.value[x]
                i, a = divmod(i, piece.stride)
                x = piece.lanes[a]
        return self.value[x]

    def slice(self, x, start, stop):
        if not self.terminal(x):
            return super().slice(x, start, stop)
        assert 0 <= start <= stop <= self.size[x]
        if not start and stop == self.size[x]:
            return x
        piece = self.value[x]
        m = piece.stride
        lanes = [0]*m
        for i in range(min(m, stop-start)):
            q, a = divmod(start+i, m)
            lanes[i] = self.slice(piece.lanes[a], q, q+count(stop-start, i, m))
        return self.interleave(lanes)

    def image(self, x, f):
        """Apply a length-preserving letter map."""
        if not x or f is None:
            return x
        key = x, f
        if key not in self.images:
            if self.children[x]:
                a, b = self.children[x]
                y = self.join(self.image(a, f), self.image(b, f))
            elif self.terminal(x):
                y = self.interleave(self.image(lane, f) for lane in self.value[x].lanes)
            else:
                y = self.letter(f(self.value[x]))
            self.images[key] = y
        return self.images[key]

    def sample(self, x, start, step):
        """Represent x[start::step] with 0<=start<step."""
        if start >= self.size[x]:
            return 0
        if step == 1 or self.size[x] == 1:
            return x
        key = x, start, step
        if key not in self.parts:
            if self.children[x]:
                a, b = self.children[x]
                right = (start-self.size[a]) % step
                y = self.join(self.sample(a, start, step), self.sample(b, right, step))
            else:
                piece = self.value[x]
                cycle = piece.stride//gcd(step, piece.stride)
                skip = step*cycle//piece.stride
                length = count(piece.length, start, step)
                lanes = [0]*cycle
                for i in range(min(length, cycle)):
                    q, a = divmod(start+i*step, piece.stride)
                    # The whole residue class within this lane is used.
                    # start+i*step < cycle*step, so q < skip.
                    lanes[i] = self.sample(piece.lanes[a], q, skip)
                y = self.interleave(lanes)
            self.parts[key] = y
        return self.parts[key]

    def flatten(self, x, stride):
        """Reassemble full residue classes, cancelling internal stride factors."""
        if type(stride) is not int or stride < 1:
            raise ValueError('use a positive stride')
        if stride >= self.size[x]:
            return self.build(self.at(x, i) for i in range(self.size[x]))
        return self.interleave(self.sample(x, a, stride) for a in range(stride))

    def extract(self, x, start, step, size):
        q, a = divmod(start, step)
        y = self.sample(x, a, step)
        return self.slice(y, q, q+size)

    def near(self, pattern, text, lo, hi):
        if self.terminal(pattern):
            return self.terminal_near(pattern, text, lo, hi)
        return super().near(pattern, text, lo, hi)

    def terminal_near(self, pattern, text, lo, hi):
        """One operand is an interleaving. Split possible starts by its stride."""
        length = self.size[pattern]
        if not length or hi-lo > length:
            raise ValueError('use a nonempty pattern and a short search window')
        terminal = pattern if self.terminal(pattern) else text
        m = self.value[terminal].stride
        lo, hi = max(0, lo), min(hi, self.size[text]-length)
        groups = []
        for a in range(lo, min(hi+1, lo+m)):
            limit = (hi-a)//m
            part = Progression(0, limit)
            for i in range(min(length, m)):
                needle = self.sample(pattern, i, m)
                # Keep the whole text lane. Arbitrary clipped endpoints
                # would create extra states in the crossing table.
                shift, lane = divmod(a+i, m)
                haystack = self.sample(text, lane, m)
                hits = self.near(needle, haystack, shift, shift+limit)
                part = part.intersect(hits.shift(-shift) if hits else None)
                if part is None:
                    break
            if part:
                groups.append(Progression(a+m*part.first, a+m*part.last, m*part.step))
        return combine(groups)

    def lane_sum(self, streams, modulus):
        """One shared table per complete query, across all lane splits."""
        return self.terminal_sum(streams, 0, self.size[streams[0]], None, modulus)

    def terminal_sum(self, streams, start, length, terminal, modulus):
        """Check an interval. An enclosing terminal need not be known."""
        key = streams, start, length, modulus
        if key not in self.sums:
            self.sums[key] = _lane_nonzero(self, streams, start, length, modulus)
        return self.sums[key]


class View(NamedTuple):
    rule: int
    first: int
    step: int
    stride: int


class ViewTable(NestedWords):
    """Search and sum table for arithmetic slices of one original grammar.

    Each composite slot points to an original rule, first index, stride
    and length. Repeated sampling composes indices at the source. These
    views need no concatenation or balancing during the queries.
    """

    def __init__(self, source):
        super().__init__()
        self.source = source
        self.views = {}

    def root(self, x):
        return self.view(x, 0, 1, self.source.size[x])

    def view(self, x, start, step, size):
        if not size:
            return 0
        source = self.source
        assert 0 <= start and start+(size-1)*step < source.size[x]
        if size == 1:
            return self.letter(source.at(x, start))
        key = x, start, step, size
        if key in self.views:
            return self.views[key]
        children, stride = None, 0
        if source.children[x]:
            a, b = source.children[x]
            cut = source.size[a]
            n = count(cut, start, step)
            if n >= size:
                self.views[key] = self.view(a, start, step, size)
                return self.views[key]
            if not n:
                self.views[key] = self.view(b, start-cut, step, size)
                return self.views[key]
            children = (self.view(a, start, step, n), self.view(b, start+n*step-cut, step, size-n))
        else:
            atom = source.value[x]
            m = atom.stride
            stride = m//gcd(step, m)
            if stride == 1:
                q, i = divmod(start, m)
                self.views[key] = self.view(atom.lanes[i], q, step//m, size)
                return self.views[key]
        result = len(self.size)
        self.views[key] = result
        self.size.append(size)
        self.height.append(1+max(self.height[i] for i in children) if children else 1)
        self.children.append(children)
        self.value.append(View(x, start, step, stride))
        return result

    def at(self, x, i):
        if not 0 <= i < self.size[x]:
            raise IndexError(i)
        if self.size[x] == 1:
            return self.value[x]
        v = self.value[x]
        return self.source.at(v.rule, v.first+i*v.step)

    def sample(self, x, start, step):
        return self.extract(x, start, step, count(self.size[x], start, step))

    def extract(self, x, start, step, size):
        if size == 0:
            return 0
        assert 0 <= start and start+(size-1)*step < self.size[x]
        if self.size[x] == 1:
            return x
        v = self.value[x]
        return self.view(v.rule, v.first+start*v.step, v.step*step, size)


class UniformWords(NestedWords):
    """Keep the stored grammar separate from all recursively sampled views."""

    def __init__(self):
        super().__init__()
        self.table = ViewTable(self)

    def near(self, pattern, text, lo, hi):
        t = self.table
        return t.near(t.root(pattern), t.root(text), lo, hi)

    def terminal_sum(self, streams, start, length, terminal, modulus):
        t = self.table
        roots = tuple(t.root(x) for x in streams)
        return t.terminal_sum(roots, start, length, None, modulus)
