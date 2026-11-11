"""Exact surplus-one cuts inside native color-one whole barriers.

The prefix is not balanced. Append a zero to make it a smaller Catalan
power problem, and remove the source's final zero from the other factor.
All recognition, including misses, is charged by the profile engine.
"""

from color_one_barrier import color_one
from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileEngine, ProfileLimit
from local_score_obstruction import sector


def surplus_cut(source, charge=lambda *args: None):
    """Recognize a proper surplus split of a promised Catalan input.

    Return the cut m in x=q||y||0, or None. q||0 and y are nonempty,
    strictly smaller Catalan words. None does not imply irreducibility
    under other transformations.
    """
    n = len(source)
    charge('surplus_recognition_calls')
    if n < 8 or n % 2:
        return None
    charge('surplus_color_coordinates', 3)
    if not color_one(source):
        return None
    charge('surplus_sector_coordinates', n)
    if sector(source) not in (0, 1):
        return None
    charge('surplus_height_coordinates', n)
    height, cut = 0, None
    for k, value in enumerate(source, 1):
        height += value - 1
        if k >= 2 and height == 0 and k < n:
            return None  # This transformation uses the whole-barrier promise.
        if k >= 2 and height == 1 and cut is None:
            cut = k
    if cut is None or cut == n - 1:
        return None
    assert cut % 2 == 1 and 5 <= cut < n - 1 and source[cut - 1] == source[-1] == 0
    return cut


class SurplusProfileEngine(ProfileEngine):
    def _power(self, source, steps):
        if not steps or not source:
            return super()._power(source, steps)
        key = (source, steps)
        if self.power_cache:
            self.charge('surplus_cache_guard_coordinates', len(source) + 1)
            if key in self.powers:
                return super()._power(source, steps)
        cut = surplus_cut(source, self.charge)
        if cut is None:
            return super()._power(source, steps)
        self.charge('power_calls')
        if self.power_cache:
            assert self.lookup(self.powers, key, len(source) + 1, 'power') is None
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        try:
            self.charge('surplus_split_answers')
            self.charge('surplus_factor_coordinates', len(source))
            left = self._power(source[:cut] + (0,), steps)
            right = self._power(source[cut:-1], steps)
            assert left.state[-1] == 0 and left.visits == 0
            events = {0: (), len(source): ()}
            if source[0] == 1:
                events[1] = (1,)
            self.charge('surplus_endpoint_coordinates', len(source))
            result = self.profile(source, left.state[:-1] + right.state + (0,),
                                  steps, 0, events)
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            self.work['surplus_split_clock'] += steps
            return result
        finally:
            self.depth -= 1


def count_with_surplus_profiles(width, **options):
    natural(width, 'width', 1)
    engine = SurplusProfileEngine(**options)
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
