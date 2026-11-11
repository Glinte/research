"""Exact delayed height-three escape, with a finite local proof certificate.

The inverse ring map has local height rule J.  See
height-three-delayed-exit.md.  This is a finite excursion, not a period
formula or a canonical counter.  Binary widths need not be materialized.
"""

from dataclasses import dataclass

from height_two_certificate import local_height


U = (2, 1, 1)
V = (3, 2, 2)
W = (3, 2, 1, 1, 0)
EXIT = (1, 2, 3, 4, 3, 2, 1, 0)


@dataclass(frozen=True)
class HeightQuery:
    """A constant-piece word with at most five pending local updates."""

    segments: tuple  # (tuple of heights, positive repetition count)
    residual: int = 0

    def __post_init__(self):
        if type(self.residual) is not int or not 0 <= self.residual <= 5:
            raise ValueError('residual depth must be in 0,...,5')
        if not self.segments or any(
                not word or type(copies) is not int or copies < 1
                or any(type(a) is not int or a < 0 for a in word)
                for word, copies in self.segments):
            raise ValueError('nonempty height words and positive copies required')

    @property
    def width(self):
        return sum(len(word) * copies for word, copies in self.segments)

    def _base(self, index):
        index %= self.width
        for word, copies in self.segments:
            length = len(word) * copies
            if index < length:
                return word[index % len(word)]
            index -= length
        raise AssertionError('index outside repeated word')

    def height(self, index, work=None):
        if type(index) is not int:
            raise ValueError('integer index required')
        r = self.residual
        cone = tuple(self._base(index + j) for j in range(-r, r + 1))
        if work is not None:
            work['height_queries'] += 1
            work['base_coordinates'] += len(cone)
        for _ in range(r):
            following = tuple(local_height(*cone[j:j + 3])
                              for j in range(len(cone) - 2))
            if any(a is None for a in following):
                raise ValueError('illegal downward slope in local cone')
            if work is not None:
                work['local_height_updates'] += len(following)
            cone = following
        return cone[0]

    def occupancy(self, index, work=None):
        return 1 + self.height(index, work) - self.height(index - 1, work)

    def materialize(self, work=None):
        """Explicit occupancy output costs linear coordinate work in width."""
        h = tuple(self.height(i, work) for i in range(self.width))
        if work is not None:
            work['occupancy_coordinates'] += self.width
        return tuple(1 + a - h[i - 1] for i, a in enumerate(h))


def _check(k):
    if type(k) is not int or k < 2:
        raise ValueError('integer k >= 2 required')


def first_exit(k):
    _check(k)
    return 6 * k - 1


def query(k, time):
    """Exact inverse-ring state for 0 <= time <= first_exit(k).

    Time is physical sweeps, not return steps.  A descriptor uses at most
    three repeated words and a radius-five local cone.  It performs no
    sweeps over the source width and no construction of the skipped orbit.
    """
    stop = first_exit(k)
    if type(time) is not int or not 0 <= time <= stop:
        raise ValueError('time must lie between zero and the first height exit')
    if time == stop:
        pieces = (((1, 2, 1), k - 2), (EXIT, 1))
        return HeightQuery(tuple((w, c) for w, c in pieces if c))
    laps = min(time // 6, k - 1)
    pieces = ((U, laps), (V, k - 1 - laps), (W, 1))
    return HeightQuery(tuple((w, c) for w, c in pieces if c), time - 6 * laps)


def excursion(k):
    """Summary through the first exit; observations are zero throughout."""
    stop = first_exit(k)
    return dict(width=3 * k + 2, elapsed=stop, endpoint=query(k, stop),
                terminal_one_visits=0, terminal_parity=0,
                source_sweeps=0)


def _graph(blocks, following):
    """A labelled graph for cyclic concatenations of the indicated blocks.

    Each edge label is (source height, proposed target height).  Multiple
    continuations are allowed.  Nodes also retain their block position,
    so the certificate can check the two quiet boundary coordinates.
    """
    graph = {}
    for name, (source, target) in blocks.items():
        assert len(source) == len(target)
        for i, label in enumerate(zip(source, target)):
            ends = ([(name, i + 1)] if i + 1 < len(source)
                    else [(other, 0) for other in following[name]])
            graph[name, i] = tuple((label, end) for end in ends)
    return graph


def transport_graph():
    # U^j Z V^s W, with Z carrying the single V -> U replacement.
    return _graph({'U': (U, U), 'Z': (V, U), 'V': (V, V), 'W': (W, W)},
                  {'U': ('U', 'Z'), 'Z': ('V', 'W'),
                   'V': ('V', 'W'), 'W': ('U', 'Z')})


def collision_graph():
    # U^j (U W) -> (121)^j EXIT.
    return _graph({'U': (U, (1, 2, 1)), 'F': (U + W, EXIT)},
                  {'U': ('U', 'F'), 'F': ('U', 'F')})


def _verify_cones(graph, duration, cap_before, cap_at_end, quiet):
    """Check every radius-duration cone; raises on any failed obligation."""
    counts = dict(cones=0, local_height_updates=0, quiet_cones=0,
                  height_samples=0)

    def visit(node, labels, positions):
        if len(labels) == 2 * duration + 1:
            counts['cones'] += 1
            cone = tuple(a for a, _ in labels)
            central = positions[duration]
            fixed = cone[duration] if central in quiet else None
            counts['quiet_cones'] += int(fixed is not None)
            for time in range(duration + 1):
                counts['height_samples'] += len(cone)
                cap = cap_at_end if time == duration else cap_before
                assert all(0 <= a <= cap for a in cone), (time, labels, cone)
                if fixed is not None:
                    assert cone[len(cone) // 2] == fixed, (central, time, labels)
                if time == duration:
                    assert cone == (labels[duration][1],), (labels, cone)
                    break
                following = tuple(local_height(*cone[j:j + 3])
                                  for j in range(len(cone) - 2))
                assert all(a is not None for a in following), labels
                counts['local_height_updates'] += len(following)
                cone = following
            return
        for label, end in graph[node]:
            visit(end, labels + (label,), positions + (node,))

    for node in graph:
        visit(node, (), ())
    return counts


def build_certificate():
    """Fixed proof work, independent of width, phase and elapsed clock."""
    transport = _verify_cones(transport_graph(), 6, 3, 3,
                              {('W', 3), ('W', 4)})
    collision = _verify_cones(collision_graph(), 5, 3, 4,
                              {('F', 6), ('F', 7)})
    assert transport['cones'] == 198
    assert collision['cones'] == 51
    return dict(transport=transport, collision=collision)
