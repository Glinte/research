"""Linear recognition and exact powers for cap-four even-sector cycles.

The all-width period theorem is certified by sector_four_certificate.py.
The recognizer pays at most twelve physical sweeps, with no orbit atlas.
"""

from dataclasses import dataclass

from local_score_obstruction import sector
from sixteen_section import is_catalan
from snaperz import sweep


@dataclass(frozen=True, slots=True)
class SectorFourOrbit:
    states: tuple

    @property
    def period(self):
        return len(self.states)

    def advance(self, duration):
        if type(duration) is not int or duration < 0:
            raise ValueError('a nonnegative integer duration is required')
        laps, remainder = divmod(duration, self.period)
        visits = laps*sum(state[-1] for state in self.states)
        visits += sum(state[-1] for state in self.states[:remainder])
        return dict(endpoint=self.states[remainder], elapsed=duration,
                    terminal_visits=visits, terminal_parity=visits % 2,
                    primitive_period=self.period)


def recognize(state, work=None):
    """Return its short primitive orbit, or None if the promise fails.

    Invalid Catalan input is an error. Being outside the even sector or
    ever exceeding four is rejection. The latter is decided using the
    all-width theorem, rather than an unbounded future simulation.
    """
    root = tuple(state)
    if not is_catalan(root):
        raise ValueError('a nonempty Catalan state is required')
    if work is not None:
        work['input_cells'] = work.get('input_cells', 0)+len(root)
    if sector(root) is None or max(root) > 4:
        return None
    current, orbit = root, [root]
    for elapsed in range(1, 13):
        current = sweep(current)
        if work is not None:
            work['sweeps'] = work.get('sweeps', 0)+1
            work['gates'] = work.get('gates', 0)+len(root)-1
        if max(current) > 4:
            return None
        if current == root:
            if 12 % elapsed:
                raise AssertionError('the certified even-sector period bound failed')
            return SectorFourOrbit(tuple(orbit))
        orbit.append(current)
    return None


def advance(state, duration):
    work = {}
    form = recognize(state, work)
    if form is None:
        raise ValueError('state is not on a cap-four even-sector cycle')
    return dict(**form.advance(duration), construction=work)


def dyck_background(path):
    """Inject a nonempty Dyck path into native primitive four-cycles.

    An up step inserts two surplus-one period-four buffers at successive
    phases; a down step inserts two zero cells. A size-m path has width
    12m, and different paths lie on different primitive cycles.
    """
    up = (1, 3, 1, 1, 0, 4, 0, 2, 0, 0)
    path, height, result = tuple(path), 0, []
    if not path:
        raise ValueError('a nonempty Dyck path is required')
    for step in path:
        if type(step) is not int or step not in (-1, 1):
            raise ValueError('Dyck steps must be integers +1 or -1')
        height += step
        if height < 0:
            raise ValueError('a Dyck path cannot pass below zero')
        result.extend(up if step == 1 else (0, 0))
    if height:
        raise ValueError('a Dyck path must end at zero')
    return tuple(result)
