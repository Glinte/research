"""Complete unbounded first-H return partition for positive four-cell suffixes."""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache

from eight_prefix_four_controller import FIELDS, INITIAL, checked_point, observations, physical
from five_cell_certificate import equal, match
from seven_boundary_symbolic import verify_partition
from seven_channel_certificate import clock_add, normalize_clock
from six_return_certificate import transition


SOURCE = ((1, None),)+((0, None),)*3


@dataclass(frozen=True)
class Piece:
    box: tuple
    endpoint: tuple
    clock: tuple
    visits: int

    def apply(self, point):
        point = checked_point(point)
        if not all(low <= x and (high is None or x <= high) for x, (low, high) in zip(point, self.box)):
            raise ValueError('source outside the native box')
        target = tuple((point[i] if i >= 0 else 0)+offset for i, offset in self.endpoint)
        return dict(endpoint=physical(target), elapsed=self.clock[-1]+sum(c*x for c, x in zip(self.clock[:-1], point)),
                    terminal_visits=self.visits, head_one_returns=4, prefix_returns=1)


@lru_cache(maxsize=1)
def compiled_returns():
    pending = [(((1, 1),)*3+SOURCE, INITIAL, (0,)*8, 0)]
    work = Counter()
    for depth in range(4):
        following = []
        for box, state, clock, visits in pending:
            if depth and match(box, tuple((state[i], 1, 1) for i in range(3)))[0] is not None:
                raise AssertionError('premature H return on the positive source domain')
            work['symbolic_pre_states'] += 1
            for part, added in observations(box, state):
                for domain, endpoint in transition(part, state):
                    following.append((domain, endpoint, clock_add(clock, state[0]), visits+added))
        pending = following
    pieces = []
    for box, state, clock, visits in pending:
        if not all(equal(x, (-1, 1), box) for x in state[:3]):
            raise AssertionError('native positive source did not return to H')
        endpoint = []
        for i, offset in state[3:]:
            if i >= 0 and box[i][0] == box[i][1]:
                i, offset = -1, box[i][0]+offset
            endpoint.append((i-3 if i >= 0 else -1, offset))
        pieces.append(Piece(box[3:], tuple(endpoint), normalize_clock(clock, box)[3:], visits))
    verify_partition(SOURCE, pieces, 1)
    work['native_pieces'] = len(pieces)
    return tuple(pieces), dict(work)


def first_return(point):
    point = checked_point(point)
    selected = [piece for piece in compiled_returns()[0]
                if all(low <= x and (high is None or x <= high) for x, (low, high) in zip(point, piece.box))]
    if len(selected) != 1:
        raise AssertionError('native first-H partition does not select one rule')
    return selected[0].apply(point)
