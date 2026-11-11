"""A finite six-cell invariant class in the alternating even sectors.

Categories 0,...,4 are exact; 5 means odd >=5 and 6 means even >=6.
The 114-pattern set is closed under every compatible local update.
Its prefix heights at cuts five and six are at least five. Invariance
is promised only for native Catalan states; arbitrary words may match.
"""

from color_floor_profiles import ColorFloorEngine, FloorPlan
from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileLimit


PATTERNS = frozenset((
    (1,3,3,1,3,1),
    (1,3,3,1,3,3),
    (1,3,3,1,3,5),
    (1,3,3,1,5,1),
    (1,3,3,1,5,3),
    (1,3,3,1,5,5),
    (1,3,5,1,0,2),
    (1,3,5,1,0,4),
    (1,3,5,1,0,6),
    (1,5,3,1,1,1),
    (1,5,3,1,1,3),
    (1,5,3,1,1,5),
    (1,5,5,1,0,0),
    (2,3,3,1,3,0),
    (2,3,3,1,3,1),
    (2,3,3,1,3,3),
    (2,3,3,1,3,5),
    (2,3,3,1,5,0),
    (2,3,3,1,5,1),
    (2,3,3,1,5,3),
    (2,3,3,1,5,5),
    (2,3,5,0,0,1),
    (2,3,5,0,0,3),
    (2,3,5,0,0,5),
    (2,5,3,1,1,0),
    (2,5,3,1,1,1),
    (2,5,3,1,1,3),
    (2,5,3,1,1,5),
    (2,5,5,0,0,0),
    (3,3,0,4,0,2),
    (3,3,0,4,0,4),
    (3,3,0,4,0,6),
    (3,3,0,6,0,2),
    (3,3,0,6,0,4),
    (3,3,0,6,0,6),
    (3,3,3,1,0,2),
    (3,3,3,1,0,4),
    (3,3,3,1,0,6),
    (3,3,3,1,3,1),
    (3,3,3,1,3,3),
    (3,3,3,1,3,5),
    (3,3,3,1,5,1),
    (3,3,3,1,5,3),
    (3,3,3,1,5,5),
    (3,5,0,4,0,0),
    (3,5,0,6,0,0),
    (3,5,3,1,0,0),
    (3,5,3,1,1,1),
    (3,5,3,1,1,3),
    (3,5,3,1,1,5),
    (4,0,2,1,3,1),
    (4,0,2,1,3,3),
    (4,0,2,1,3,5),
    (4,0,2,1,5,1),
    (4,0,2,1,5,3),
    (4,0,2,1,5,5),
    (4,0,4,1,3,0),
    (4,0,4,1,5,0),
    (4,0,6,1,3,0),
    (4,0,6,1,5,0),
    (4,3,3,0,0,1),
    (4,3,3,0,0,3),
    (4,3,3,0,0,5),
    (4,3,3,1,3,0),
    (4,3,3,1,3,1),
    (4,3,3,1,3,3),
    (4,3,3,1,3,5),
    (4,3,3,1,5,0),
    (4,3,3,1,5,1),
    (4,3,3,1,5,3),
    (4,3,3,1,5,5),
    (4,5,3,0,0,0),
    (4,5,3,1,1,0),
    (4,5,3,1,1,1),
    (4,5,3,1,1,3),
    (4,5,3,1,1,5),
    (5,3,0,2,0,2),
    (5,3,0,2,0,4),
    (5,3,0,2,0,6),
    (5,3,3,1,0,2),
    (5,3,3,1,0,4),
    (5,3,3,1,0,6),
    (5,3,3,1,3,1),
    (5,3,3,1,3,3),
    (5,3,3,1,3,5),
    (5,3,3,1,5,1),
    (5,3,3,1,5,3),
    (5,3,3,1,5,5),
    (5,5,0,2,0,0),
    (5,5,3,1,0,0),
    (5,5,3,1,1,1),
    (5,5,3,1,1,3),
    (5,5,3,1,1,5),
    (6,0,2,1,1,1),
    (6,0,2,1,1,3),
    (6,0,2,1,1,5),
    (6,0,4,1,1,0),
    (6,0,6,1,1,0),
    (6,3,3,0,0,1),
    (6,3,3,0,0,3),
    (6,3,3,0,0,5),
    (6,3,3,1,3,0),
    (6,3,3,1,3,1),
    (6,3,3,1,3,3),
    (6,3,3,1,3,5),
    (6,3,3,1,5,0),
    (6,3,3,1,5,1),
    (6,3,3,1,5,3),
    (6,3,3,1,5,5),
    (6,5,3,0,0,0),
    (6,5,3,1,1,0),
    (6,5,3,1,1,1),
    (6,5,3,1,1,3),
    (6,5,3,1,1,5),
))


def category(value):
    return value if value < 5 else 5 + (value - 5) % 2


def six_cell_color(source):
    """Local predicate; its conserved-bit theorem needs the even-sector promise."""
    return len(source) >= 6 and tuple(category(a) for a in source[:6]) in PATTERNS


class SixCellFloorEngine(ColorFloorEngine):
    def __init__(self, **options):
        super().__init__(**options)
        self.six_cell_table_paid = False

    def _plan(self, source):
        base = super()._plan(source)
        if base is None or base.kappa != 3 or len(source) < 12:
            return base
        if not self.six_cell_table_paid:
            self.charge('six_cell_table_entries', len(PATTERNS))
            self.charge('six_cell_table_coordinates', 6 * len(PATTERNS))
            self.six_cell_table_paid = True
        self.charge('six_cell_key_coordinates', 6)
        self.charge('six_cell_lookups')
        if not six_cell_color(source):
            return base
        self.charge('six_cell_matches')
        self.charge('six_cell_height_coordinates', len(source))
        height, target, cuts = 0, 4, []
        for k, value in enumerate(source, 1):
            height += value - 1
            if k >= 6 and height == target:
                assert value == 0
                cuts.append(k)
                target -= 1
                if target < 0:
                    break
        assert len(cuts) == 5
        plan = FloorPlan(5, tuple(cuts))
        assert plan.shield == base.shield
        assert sum(plan.widths(len(source))) == len(source)
        return plan


def count_with_six_cell_floor(width, **options):
    natural(width, 'width', 1)
    engine = SixCellFloorEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, Profile)
            state, clock, visits = part.state, clock + part.clock, visits + part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return dict(status='complete', width=width, period=clock,
                            terminal_visits=visits, epsilon=epsilon,
                            pulses=(1 + epsilon) * clock - width + 1,
                            work=dict(engine.work))
    except ProfileLimit as error:
        return dict(status=str(error), width=width, completed_elapsed=clock,
                    last_completed_state=state, work=dict(engine.work))

