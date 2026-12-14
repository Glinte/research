"""Verify particle walks from independently timed visits to each position."""

from math import lcm
from typing import NamedTuple

from level_history import Check as Projections
from local_history import Predictor, Work
from local_history_words import Words


U, D, F, J = -1, 1, 0, 2
FAR = 2


class Visit(NamedTuple):
    move: int
    right: int
    after: int
    delay: int = 0


def sweep(positions):
    """Forward rank update. Motion U goes one site left, D one right."""
    row = list(positions)
    moves = [F]
    for i in range(1, len(row)):
        gap = row[i]-row[i-1]
        if gap >= 2:
            m = F
        elif gap == 1:
            m = U
        elif i+1 < len(row) and row[i+1] == row[i]:
            m = J
        else:
            m = D
        moves.append(m)
        if m in (D, U):
            row[i] += m
    visits = {}
    for i, j in enumerate(positions):
        r = after = 0
        if i+1 < len(row):
            r = min(2, positions[i+1]-j)
            after = min(2, row[i+1]-row[i])
        visits[i, j] = Visit(moves[i], r, after)
    return tuple(row), visits


class Walks:
    """A walk starts at zero and consumes the next record at its position."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def count(self, x, direction):
        if not x:
            return 0
        key = x, direction
        if key not in self.cache:
            if self.w.children[x]:
                a, b = self.w.children[x]
                result = self.count(a, direction) + self.count(b, direction)
            else:
                result = int(self.w.value[x].move == direction)
            self.cache[key] = result
        return self.cache[key]

    def select(self, x, direction, kth):
        """Length through departure number kth, zero for none, None if short."""
        if not kth:
            return 0
        if self.count(x, direction) < kth:
            return None
        length = 0
        while self.w.children[x]:
            a, b = self.w.children[x]
            left = self.count(a, direction)
            if kth <= left:
                x = a
            else:
                x = b
                kth -= left
                length += self.w.size[a]
        return length+1

    def exits(self, stacks, end, used, origin=0):
        """Counts for the prefix ending at end after used departures there."""
        w = self.w
        counts = [0]*len(stacks)
        counts[end] = used
        # Every last exit points towards end. Between origin and end
        # there is one more crossing towards end than away from it.
        for side in (-1, 1):
            part = w.slice(stacks[end], 0, used)
            j = end+side
            while 0 <= j < len(stacks):
                need = self.count(part, side) + (j >= origin if side < 0 else j <= origin)
                if not need:
                    break
                k = self.select(stacks[j], -side, need)
                if k is None:
                    return None
                counts[j] = k
                part = w.slice(stacks[j], 0, k)
                j += side
            if self.count(part, side):
                return None
        return counts

    def read(self, stacks, ticks, origin=0):
        """Return the endpoint and counts, or None if the walk stops early."""
        for end in range(max(0, origin-ticks), min(len(stacks), origin+ticks+1)):
            x = stacks[end]
            low, high = 0, min(ticks, self.w.size[x])
            while low <= high:
                mid = (low+high)//2
                counts = self.exits(stacks, end, mid, origin)
                if counts is None or sum(counts) > ticks:
                    high = mid-1
                elif sum(counts) == ticks:
                    return end, counts
                else:
                    low = mid+1
        return None


# The gap to the right, truncated at two, both before and after the
# sweep. The table gives the motion of the *next* particle.
RULE = {
    (U, 0, 0): U, (U, 1, FAR): F, (U, FAR, FAR): F,
    (D, 1, 0): J, (D, 1, 1): D, (D, FAR, FAR): F, (D, FAR, 0): U,
    (J, 0, 0): J, (J, 0, 1): D,
    (F, 0, 0): J, (F, 0, 1): D, (F, 1, 0): U, (F, FAR, FAR): F,
}
END = 3


def arriving_gap(previous):
    # A visit after a departure to the left returns by D. A visit
    # after a departure to the right returns by U. Stays are immediate.
    return {U: 1, D: 0, F: FAR, J: 0}[previous.move]


def closing_bit(c):
    """Keep an outgoing field only for D from a far gap."""
    return c if c.move == D and c.right == FAR else c._replace(after=0)


REDUCED_RULE = {closing_bit(Visit(*key))[:3] for key in RULE}


def invalid(previous, current, reduced=False, min_gap=FAR):
    m, r, after, delay = current
    if r not in (0, 1, FAR):
        return 1
    if previous.move in (F, J):
        if reduced:
            if (previous.move, previous.right, r) not in RULE:
                return 1
        elif previous.after != r:
            return 1
    if previous.move == U:
        # A first visit above zero is treated as an arrival after
        # an unmarked U. A nested departure must return still far.
        if r == FAR and previous.right != FAR:
            return 1
        if previous.right and r != (FAR if previous.right == FAR else 0):
            return 1
    if m == END:
        return None
    if previous.move == F and m not in (F, U):
        return 1
    marked = previous.move == U and previous.right >= min_gap
    if (marked and delay < 2) or (not marked and delay != 0):
        return 1
    return None


def illegal(c):
    return 1 if c[:3] not in RULE else None


def invalid_reduced(previous, current):
    return invalid(previous, current, True)


def illegal_reduced(c):
    return 1 if c[:3] not in REDUCED_RULE else None


def invalid_before(previous, current):
    return invalid(previous, current, True, 1)


def invalid_arcs(previous, current):
    return invalid(previous, current, True, FAR+1)


def illegal_before(c):
    return 1 if c.after else illegal_reduced(c)


def not_head(c):
    return 1 if c.move != F else None


def not_last(c):
    return 1 if c.move not in (U, D, F) or c.right or c.after else None


def send_up(c):
    return (c.right, c.after) if c.move == D else None


def receive_up(previous, current):
    if previous.move == U:
        return (FAR if previous.right else 1, current.right)
    return None


def receive_up_reduced(previous, current):
    if previous.move == U and not previous.right:
        # A near D has no output field. Compare its result separately.
        return (1, 0)
    return receive_up(previous, current)


def receive_up_before(previous, current):
    if previous.move == U:
        return (FAR if previous.right else 1, 0)
    return None


def send_down(c):
    return c.after if c.move == U else None


def send_down_reduced(c):
    return (FAR if c.right else 0) if c.move == U else None


def receive_down(previous, current):
    return current.right if previous.move == D else None


def nested_time(c):
    return c.delay or None


def outer_time(previous, current):
    return current.delay if current.delay and previous.right == 1 else None


def moduli(n):
    """The maximal powers of each prime through 4n."""
    powers = []
    for p in range(2, 4*n+1):
        if all(p % a for a in range(2, p)):
            q = p
            while q*p <= 4*n:
                q *= p
            powers.append(q)
    return tuple(powers)


def remainder(q):
    # Keep zero for an absent field. The positive codes use [q,2q).
    return lambda t: q + t % q


def presence(c):
    return c._replace(delay=2 if c.delay else 0)


def far(c):
    return c if c.right == FAR else None


def clock_before(c):
    return c if c.right or c.delay else None


def tie_out(c):
    return RULE[c[:3]] if c.right == 0 else None


def near_out(c):
    return RULE[c[:3]] if c.right == 1 else None


def tie_in(previous, current):
    return current.move if arriving_gap(previous) == 0 else None


def near_in(previous, current):
    return current.move if arriving_gap(previous) == 1 else None


def tie_out_reduced(c, following):
    if c.right == 0:
        # U has a forced output and a stay ends at this same position.
        return U if c.move == U else RULE[c.move, 0, following.right]
    return None


def near_out_reduced(c):
    # J here represents the two possible responses J and D.
    return {U: F, F: U, D: J}[c.move] if c.right == 1 else None


def near_in_reduced(previous, current):
    m = near_in(previous, current)
    return J if m == D else m


def arrival_out(previous, current):
    if previous.move == U and not previous.right:
        return D if current.right else J
    return None


def arrival_in(previous, current):
    m = near_in(previous, current)
    return m if m in (J, D) else None


class Groups(NamedTuple):
    # A first group may continue a left sibling. Only later completed
    # groups are emitted. Kind 0 means there has been no separator.
    before: int
    kind: int
    tail: int = 0
    first: int = 0
    second: int = 0


class Timings:
    """Sum weights up to separators in a compressed word, in order."""

    def __init__(self, words, all_returns=False):
        self.w = words
        self.all_returns = all_returns
        self.cache = {}

    def group(self, weight, kind, waits):
        if waits:
            # A run of F ending at U includes that last step.
            if kind == 1 and weight:
                return self.w.letter(weight+1), 0
        elif kind in (1, 2):
            # A downward excursion includes its opening U and closing D.
            duration = self.w.letter(weight+2)
            return (duration, 0) if kind == 1 else (0, duration)
        return 0, 0

    def merge(self, a, b, waits):
        if not a.kind:
            return b._replace(before=a.before+b.before)
        if not b.kind:
            return a._replace(tail=a.tail+b.before)
        left, right = self.group(a.tail+b.before, b.kind, waits)
        join = self.w.join
        return Groups(a.before, a.kind, b.tail,
                      join(join(a.first, left), b.first),
                      join(join(a.second, right), b.second))

    def scan(self, x, waits):
        if not x:
            return Groups(0, 0)
        key = x, waits
        if key in self.cache:
            return self.cache[key]
        if self.w.children[x]:
            a, b = self.w.children[x]
            result = self.merge(self.scan(a, waits), self.scan(b, waits), waits)
        else:
            m, r, after, delay = self.w.value[x]
            if waits:
                result = Groups(int(m == F), {F: 0, U: 1}.get(m, 3))
            else:
                kind = 0
                if m == D:
                    kind = 3 if r != FAR else (1 if self.all_returns or after == FAR else 2)
                # The extra duration on a return to a near gap belongs
                # to the lower position's clock, never this group.
                result = Groups((delay if r == FAR else 0) + (m in (F, J)), kind)
        self.cache[key] = result
        return result

    def words(self, x, waits):
        summary = self.scan(x, waits)
        a, b = self.group(summary.before, summary.kind, waits)
        return self.w.join(a, summary.first), self.w.join(b, summary.second)


OUTER, NESTED, VISIT, BLANK = 3, 4, 5, 6


def opening(c):
    if c.move == U and c.right:
        return OUTER if c.right == 1 else NESTED
    return None


def far_move(c):
    return c.move if c.right == FAR else None


def wait_move(previous, current):
    if current.move == F or previous.move == F and current.move == U:
        return current.move
    return None


def arc_letters(records, blanks=False):
    """One visit per rank and one letter per open positive-gap excursion."""
    positions = {i: j for i, j in records}
    out = {}
    for (i, j), c in records.items():
        out[i, j] = Visit(c.move, c.right, 0)
        symbol = opening(c)
        if symbol is not None:
            out[i, j, "arc"] = symbol
        for h in range(j+1, positions.get(i+1, j)):
            out[i, h, "arc"] = (VISIT if h == j+1 else BLANK) if blanks else c.move
    return out


def blank_tick(c):
    return c if c == BLANK else None


def forget_opening(c):
    return NESTED if c == OUTER else c


def forget_depth(c):
    return VISIT if c == BLANK else c


def split_letters(records):
    """Keep opening types and interior depths on separate clocks."""
    out = {}
    for key, c in arc_letters(records, True).items():
        if len(key) == 2:
            out[key] = c
        else:
            out[key] = forget_opening(c)
            out[key[:2]+("duration",)] = forget_depth(c)
    return out


def decode_visit(c, following):
    if c == VISIT:
        return U if following == BLANK else F if following == VISIT else D
    return c if c in (OUTER, NESTED, BLANK) else J  # J always fails the scan


class Arc(NamedTuple):
    # Signed depth is positive on outer excursions, negative on nested ones.
    depth: int = 0
    starts: int = 0
    first: int = 0
    deeper: int = 0
    nested: int = 0
    waits: int = 0


class Arcs:
    """Verify auxiliary excursion words for one rank and position at a time."""

    def __init__(self, words, blanks=False, split=False):
        self.w = words
        self.blanks = blanks or split
        self.split = split
        self.cache = {}

    def blank_step(self, x, state):
        # State magnitude is 1 at the first level, 2 just after U,
        # 3 in a run of blanks. The sign still indicates the opener.
        w, m = self.w, self.w.value[x]
        if not state:
            if m == OUTER:
                return Arc(1, x, waits=w.letter(F))
            if m == NESTED:
                return Arc(-1, x, nested=w.letter(U))
            return None
        if m == BLANK:
            if abs(state) == 1:
                return None
            d = 3
        elif m in (U, D, F) and abs(state) != 2:
            d = {U: 2, D: 0, F: 1}[m]
        else:
            return None
        return Arc(d if state > 0 else -d, 0,
                   x if m != BLANK else 0, x if m in (U, BLANK) else 0,
                   w.letter(BLANK) if state < 0 else 0,
                   w.letter(F if d else U) if state > 0 else 0)

    def scan(self, x, j, depth=0):
        if not x:
            return Arc(depth)
        key = x, j, depth
        if key in self.cache:
            return self.cache[key]
        w = self.w
        result = None
        if w.children[x]:
            a, b = w.children[x]
            left = self.scan(a, j, depth)
            if left is not None:
                right = self.scan(b, j, left.depth)
                if right is not None:
                    result = Arc(right.depth, *(w.join(u, v) for u, v in zip(left[1:], right[1:])))
        elif self.blanks:
            result = self.blank_step(x, depth)
        else:
            m = w.value[x]
            if not depth and m in (OUTER, NESTED):
                result = Arc(1 if m == OUTER else -1, x, waits=w.letter(F) if m == OUTER else 0)
            elif depth and m in (U, D, F) and abs(depth)-m <= j:
                d = abs(depth)-m
                result = Arc(d if depth > 0 else -d, 0,
                             x if abs(depth) == 1 else 0, x if abs(depth) > 1 else 0,
                             x if depth < 0 else 0,
                             w.letter(F if d else U) if depth > 0 else 0)
        self.cache[key] = result
        return result

    def read(self, n, data, counts, offers, image):
        """Route required lengths from lower positions to higher ones."""
        w = self.w
        waits = {}
        for i in range(1, n-1):
            nested = 0
            for j in range(1, i+1):
                start = image(data.get((i, j), 0), opening)
                first = image(data.get((i, j-1), 0), far_move)
                key = i, j, "arc"
                old, offer = data.get(key, 0), offers.get(key, 0)
                deeper = image(nested, blank_tick) if self.blanks else nested
                k = w.size[start] + w.size[first] + w.size[deeper] - w.size[old]
                if not 0 <= k <= w.size[offer]:
                    return None
                if k:
                    counts[key] = k
                    data[key] = w.join(old, w.slice(offer, 0, k))
                word = data.get(key, 0)
                if self.split:
                    clock = i, j, "duration"
                    supplied = offers.get(clock, 0)
                    if k > w.size[supplied]:
                        return None
                    if k:
                        counts[clock] = k
                        data[clock] = w.join(data.get(clock, 0), w.slice(supplied, 0, k))
                    times = data.get(clock, 0)
                    # Check all opener locations before using either projection.
                    if not w.equal(image(word, forget_depth), image(times, forget_opening)):
                        return None
                    untyped = image(start, forget_opening)
                else:
                    untyped = start
                if self.blanks and word:
                    # The last V, if terminal, is known from the
                    # required list of first-level motions.
                    last = w.at(first, w.size[first]-1) if first else D
                    pad = BLANK if last == U else VISIT if last == F else OUTER
                    word = image(w.join(word, w.letter(pad)), decode_visit, True)
                arc = self.scan(word, j)
                if (arc is None or not w.equal(untyped, arc.starts)
                        or not w.equal(first, arc.first) or not w.equal(nested, arc.deeper)):
                    return None
                if self.split:
                    # Flatten each excursion to F ... F D. The depth scan
                    # distinguishes a final close from an unfinished wait.
                    pad = VISIT if arc.depth else OUTER
                    flat = image(w.join(times, w.letter(pad)), decode_visit, True)
                    arc = self.scan(flat, j)
                    if arc is None or not w.equal(start, arc.starts):
                        return None
                waits[key] = arc.waits
                nested = arc.nested
            if nested:
                return None
        return waits


class Prefix(NamedTuple):
    positions: tuple
    counts: dict


class Verify:
    """Check a prefix from the packed start. The step returning is excluded."""

    def __init__(self, words, divisors=(), gaps="both"):
        if gaps not in ("both", "close", "before", "arcs", "blanks", "split", "siblings"):
            raise ValueError("unknown gap encoding")
        self.gaps = gaps
        self.arcs = None
        if gaps in ("arcs", "blanks", "split"):
            self.arcs = Arcs(words, gaps == "blanks", gaps == "split")
            divisors = ()
        if gaps == "siblings":
            from rank_siblings import Siblings
            self.arcs = Siblings(words, blanks=True)
            divisors = ()
        self.all_returns = gaps == "before"
        self.mark = clock_before if self.all_returns else far
        self.w = words
        self.walks = Walks(words)
        self.maps = Projections(words)
        self.timings = Timings(words, self.all_returns)
        self.residues = {q: remainder(q) for q in divisors}
        self.span = lcm(*divisors) if divisors else None

    def encode(self, records):
        if self.gaps == "siblings":
            from rank_siblings import letters
            return letters(records)
        if self.gaps == "split":
            return split_letters(records)
        if self.arcs:
            return arc_letters(records, self.arcs.blanks)
        if self.gaps == "close":
            records = {key: closing_bit(c) for key, c in records.items()}
        elif self.all_returns:
            records = {key: c._replace(after=0) for key, c in records.items()}
        if not self.residues:
            return records
        out = {}
        for (i, j), c in records.items():
            out[i, j] = presence(c)
            if self.mark(c) is not None:
                for q, residue in self.residues.items():
                    out[i, j, q] = c._replace(delay=residue(c.delay)) if c.delay else c
        return out

    def prefix(self, n, offers, ticks, exclude_return=True, past=None, positions=None):
        w = self.w
        if past is None:
            past, positions = {}, (0,)*n
        if self.span and w.size[past.get((0, 0), 0)] + ticks >= self.span:
            return None
        counts, data, ends = {}, past.copy(), []
        for i in range(n):
            stacks = [offers.get((i, j), 0) for j in range(i+1)]
            path = self.walks.read(stacks, ticks, positions[i])
            if path is None:
                return None
            end, used = path
            ends.append(end)
            for j, k in enumerate(used):
                if k:
                    counts[i, j] = k
                    part = w.slice(stacks[j], 0, k)
                    data[i, j] = w.join(past.get((i, j), 0), part)
                    if self.residues:
                        marked = self.maps.image(part, self.mark)
                        length = w.size[marked]
                        if not length:
                            continue
                        for q in self.residues:
                            key = i, j, q
                            text = offers.get(key, 0)
                            if w.size[text] < length:
                                return None
                            y = w.slice(text, 0, length)
                            if not w.equal(self.maps.image(y, presence), marked):
                                return None
                            counts[key] = length
                            data[key] = w.join(past.get(key, 0), y)
        if any(x > y for x, y in zip(ends, ends[1:])):
            return None
        if ticks and exclude_return and (not ends[-1] or w.size[data[n-1, 0]] != 1):
            return None
        waits = self.arcs.read(n, data, counts, offers, self.maps.image) if self.arcs else {}
        if waits is None or not self.check(data, ends, waits):
            return None
        return Prefix(tuple(ends), counts)

    def check(self, data, ends, waits=None):
        w, image = self.w, self.maps.image
        reduced = self.gaps != "both"
        rule, check, up = {
            "both": (illegal, invalid, receive_up),
            "close": (illegal_reduced, invalid_reduced, receive_up_reduced),
            "before": (illegal_before, invalid_before, receive_up_before),
            "arcs": (illegal_before, invalid_arcs, receive_up_before),
            "blanks": (illegal_before, invalid_arcs, receive_up_before),
            "split": (illegal_before, invalid_arcs, receive_up_before),
            "siblings": (illegal_before, invalid_arcs, receive_up_before),
        }[self.gaps]
        give, take, deferred = waits or {}, {}, {}
        n = len(ends)
        base = {key for key in data if len(key) == 2}
        for i, j in base | set(enumerate(ends)):
            x = data.get((i, j), 0)
            last = i == n-1
            if image(x, not_last if last else rule) or (not i and image(x, not_head)):
                return False
            # At the root, rank i starts at zero with both gaps zero.
            # First arrival at any larger position is a move D.
            start = w.letter(Visit(U if j else J, 0, 0))
            pairs = w.join(start, x)
            arrivals = x
            if j == ends[i]:
                final = 0 if last else min(2, ends[i+1]-j)
                arrivals = w.join(x, w.letter(Visit(END, final, 0)))
            full = w.join(start, arrivals)
            if not j and arrivals and w.at(arrivals, 0).right:
                return False
            if image(full, check, True):
                return False

            if i:
                take[i-1, j, "tie"] = image(pairs, tie_in, True)
                take[i-1, j-1, "near"] = image(pairs, near_in_reduced if reduced else near_in, True)
                if reduced:
                    take[i-1, j, "arrival"] = image(pairs, arrival_in, True)
                if self.arcs:
                    take[i-1, j-1, "arc"] = image(pairs, wait_move, True)
                else:
                    wait = self.timings.words(x, True)[0]
                    for q in self.residues or (0,):
                        take[i-1, j-2, "wait", q] = image(wait, self.residues[q]) if q else wait
            if last:
                continue
            if reduced:
                # The final departure can be an unmatched U. Its
                # outgoing gap is fixed even without a next visit.
                padded = arrivals if j == ends[i] else w.join(x, w.letter(Visit(END, 0, 0)))
                give[i, j, "tie"] = image(padded, tie_out_reduced, True)
                give[i, j, "near"] = image(x, near_out_reduced)
                give[i, j, "arrival"] = image(full, arrival_out, True)
            else:
                give[i, j, "tie"] = image(x, tie_out)
                give[i, j, "near"] = image(x, near_out)
            give[i, j, "up"] = image(x, send_up)
            take[i, j-1, "up"] = image(full, up, True)
            give[i, j, "down"] = image(x, send_down_reduced if reduced else send_down)
            take[i, j+1, "down"] = image(full, receive_down, True)

            if self.arcs:
                continue
            for q in self.residues or (0,):
                timing = data.get((i, j, q), 0) if q else x
                inner, outer = self.timings.words(timing, False)
                if q:
                    inner = image(inner, self.residues[q])
                    outer = image(outer, self.residues[q])
                if self.all_returns:
                    give[i, j-1, "wait", q] = image(timing, outer_time, True)
                else:
                    give[i, j, "wait", q] = outer
                give[i, j, "duration", q] = inner
                take[i, j-1, "duration", q] = image(timing, nested_time)
            if x and j == ends[i]:
                prior = w.at(x, w.size[x]-1)
                if prior.move == U and (prior.right == FAR or self.all_returns and prior.right):
                    # The final arrival does not yet have a departure
                    # on which to store its completed duration.
                    for q in self.residues or (0,):
                        deferred[i, j-1, "duration", q] = prior.right

        for key, gap in deferred.items():
            a = give.get(key, 0)
            if not a:
                return False
            k = w.size[a]-1
            give[key] = w.slice(a, 0, k)
            if gap == 1:
                i, j, _, q = key
                wait = i, j, "wait", q
                give[wait] = w.join(give.get(wait, 0), w.slice(a, k, k+1))
        for key in give.keys() | take.keys():
            if not w.equal(give.get(key, 0), take.get(key, 0)):
                return False
        return True


class RankHistories:
    """Discover each visit word from earlier occurrences on the packed lap."""

    def __init__(self):
        self.words = Words()
        self.verify = Verify(self.words)
        self.histories = {}
        self.work = Work()

    def literal(self, row):
        """Recover the time of a previous departure only when needed."""
        w = self.words
        after, records = sweep(row)
        if self.verify.arcs:
            return after, self.verify.encode(records)
        for key, visit in records.items():
            if key not in self.histories:
                continue
            x = self.histories[key].data
            prior = w.at(x, w.size[x]-1)
            if prior.move == U and (prior.right == FAR or self.verify.all_returns and prior.right):
                i, j = key
                stacks = [self.histories[i, a].data if (i, a) in self.histories else 0
                          for a in range(i+1)]
                before = self.verify.walks.exits(stacks, j, w.size[x]-1)
                delay = sum(w.size[y] for y in stacks) - sum(before)
                records[key] = visit._replace(delay=delay)
        return after, self.verify.encode(records)

    def propose(self, row, after, first):
        w, histories = self.words, self.histories
        trials = {key: c for key, h in histories.items() if (c := h.propose())}
        if any(key not in trials or w.at(histories[key].data, trials[key].start) != c
               for key, c in first.items()):
            return None
        n = len(row)
        past = {key: h.data for key, h in histories.items()}
        offers = {key: w.slice(past[key], c.start, c.start+c.length)
                  for key, c in trials.items()}
        capacity = [0]*n
        for key, c in trials.items():
            if len(key) == 2:
                capacity[key[0]] += c.length
        low, high = 1, min(capacity)
        frame = Prefix(after, dict.fromkeys(first, 1))
        while low < high:
            mid = (low+high+1)//2
            trial = self.verify.prefix(n, offers, mid, past=past, positions=row)
            if trial is None:
                high = mid-1
            else:
                frame, low = trial, mid
        exhausted = False
        for key, k in frame.counts.items():
            c = trials[key]
            histories[key].copy(c.start, k)
            exhausted |= k == c.length
        self.work.copied += low
        self.work.longest = max(self.work.longest, low)
        return frame.positions, exhausted

    def packed(self, n, modular=False, gaps="both"):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.words = Words()
        self.verify = Verify(self.words, moduli(n) if modular else (), gaps)
        self.histories = {}
        self.work = Work()
        row = (0,)*n
        while True:
            after, records = self.literal(row)
            if not after[-1]:
                break
            self.work.rounds += 1
            result = self.propose(row, after, records)
            if result is not None:
                row, exhausted = result
                if exhausted:
                    continue
                after, records = self.literal(row)
                if not after[-1]:
                    break
                self.work.conflicts += 1
            for key, c in records.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(self.words)
                self.histories[key].put(c)
            row = after
            self.work.literals += 1

        period = self.work.copied + self.work.literals + 1
        last = self.histories.get((n-1, n-1))
        visits = (self.words.size[last.data] if last else 0) + (row[-1] == n-1)
        epsilon = visits % 2 if n > 1 else 0
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
