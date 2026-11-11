"""Exact inverse counting by silent balanced prefixes and small suffix cycles.

All recursive work and memoized elapsed time are charged. Decomposition
alone conserves elapsed clock: literal sweeps plus reused cached clock
equal the root lap and midpoint replay. This is not a subexponential bound.
"""

from bisect import bisect_right
from collections import Counter
import time

from arithmetic_return_family import inverse_sweep
from scalar_counter import _advance


class WorkLimit(Exception):
    pass


class InverseSilenceCounter:
    def __init__(self, block_limit=4, memoize=True, sweep_limit=2000000):
        if type(block_limit) is not int or block_limit < 1:
            raise ValueError('positive integer block limit required')
        if type(sweep_limit) is not int or sweep_limit < 1:
            raise ValueError('positive integer sweep budget required')
        self.block_limit = block_limit
        self.memoize = memoize
        self.sweep_limit = sweep_limit
        self.events = {}
        self.cycles = {}
        self.work = Counter()

    def _step(self, state, kind):
        if self.work['inverse_sweeps'] >= self.sweep_limit:
            raise WorkLimit
        self.work['inverse_sweeps'] += 1
        self.work[kind+'_sweeps'] += 1
        self.work[kind+'_gates'] += len(state)-1
        return inverse_sweep(state)

    def _cycle(self, state):
        if state not in self.cycles:
            orbit, current = [], state
            while not orbit or current != state:
                orbit.append(current)
                current = self._step(current, 'catalogue')
            section = [i for i, x in enumerate(orbit) if x[-1] == 1]
            for i, x in enumerate(orbit):
                self.cycles[x] = (orbit, i, section)
            self.work['catalogue_coordinates_retained'] += len(state)*len(orbit)
        return self.cycles[state]

    def _jump(self, state, remaining=None, stop_at_event=False):
        self.work['jump_calls'] += 1
        mass, cut = 0, None
        # Choose the largest available suffix within the explicit catalogue cap.
        for width in range(1, min(self.block_limit, len(state)-1)+1):
            self.work['cut_candidates_checked'] += 1
            mass += state[-width]
            if mass == width and state[-width-1] == 0:
                cut = len(state)-width
        if cut is None:
            return 1, self._step(state, 'literal')
        orbit, phase, section = self._cycle(state[cut:])
        bound = remaining
        if stop_at_event and section:
            j = bisect_right(section, phase)
            wait = section[j]-phase if j < len(section) else section[0]+len(orbit)-phase
            bound = wait if bound is None else min(bound, wait)
        elapsed, prefix, _ = self.event(state[:cut], bound)
        assert elapsed > 0
        result = prefix+orbit[(phase+elapsed) % len(orbit)]
        self.work['block_jumps'] += 1
        self.work['block_elapsed_nested'] += elapsed
        self.work['jump_coordinates_copied'] += len(result)
        return elapsed, result

    def event(self, state, limit=None):
        """Next positive inverse terminal-one event, or a bounded prefix of it.

        Inputs are Catalan. An unlimited query must have a finite event;
        the work budget still bounds failure. Internal canonical-prefix
        queries are erodible by balanced-prefix monotonicity.
        """
        state = tuple(state)
        if not state or (limit is not None and (type(limit) is not int or limit < 0)):
            raise ValueError('nonempty state and optional nonnegative integer limit required')
        self.work['event_calls'] += 1
        if self.memoize and state in self.events:
            elapsed, result = self.events[state]
            if limit is None or elapsed <= limit:
                self.work['event_cache_hits'] += 1
                self.work['cache_reused_clock'] += elapsed
                return elapsed, result, True
        initial, elapsed = state, 0
        while limit is None or elapsed < limit:
            steps, state = self._jump(state, None if limit is None else limit-elapsed, True)
            elapsed += steps
            if state[-1] == 1:
                if self.memoize:
                    if initial not in self.events:
                        self.work['event_coordinates_retained'] += 2*len(initial)
                    self.events[initial] = (elapsed, state)
                return elapsed, state, True
        return elapsed, state, False

    def count(self, width):
        if type(width) is not int or width < 1:
            raise ValueError('positive integer width required')
        if self.work:
            raise ValueError('use a fresh counter so all construction and cache work is charged')
        started = time.monotonic()
        root = (width,)+(0,)*(width-1)
        state, period, actions = root, 0, 0
        replay, replay_actions = 0, 0
        try:
            while True:
                steps, state = self._jump(state)
                period += steps
                actions += 1
                if state == root:
                    break
            epsilon = 0
            if period % 2 == 0:
                state = root
                while replay < period//2:
                    steps, state = self._jump(state, period//2-replay)
                    replay += steps
                    replay_actions += 1
                epsilon = state[-1]
            assert (self.work['literal_sweeps']+self.work['cache_reused_clock']
                    == period+replay)
            result = {'status': 'verified', 'period': period, 'epsilon': epsilon,
                      'pulses': (1+epsilon)*period-width+1,
                      'root_actions': actions, 'midpoint_actions': replay_actions,
                      'required_elapsed_clock': period+replay}
        except WorkLimit:
            result = {'status': 'sweep_limit'}
        result.update({'width': width, 'block_limit': self.block_limit,
                       'memoize': self.memoize, 'work': dict(self.work),
                       'event_cache_entries': len(self.events),
                       'catalogue_states': len(self.cycles),
                       'elapsed_seconds': time.monotonic()-started})
        return result


def easy_fibre_clock(target):
    """Return the minimum possible clock, or None when the clock is larger.

    For a maximal trailing run L>=2, every section target has q>=2L-2.
    The prefix test is necessary and sufficient for equality. None does
    not compute the larger clock; see scalar-fibre-polynomial.md.
    """
    target = tuple(target)
    if not target or target[-1] != 1:
        raise ValueError('a nonempty terminal-one section target is required')
    if len(target) == 1:
        return 1, {'trailing_ones': 1, 'inverse_sweeps': 0, 'inverse_gates': 0}
    trailing = 0
    for value in reversed(target):
        if value != 1:
            break
        trailing += 1
    work = {'trailing_ones': trailing, 'inverse_sweeps': 0, 'inverse_gates': 0}
    if trailing == 1:
        return 1, work
    prefix = target[:-trailing]
    if prefix:
        for _ in range(trailing-2):
            work['inverse_sweeps'] += 1
            work['inverse_gates'] += len(prefix)-1
            prefix = inverse_sweep(prefix)
            if prefix[-1] == 1:
                return None, work
    return 2*trailing-2, work


def canonical_fibre_coverage(width, sweep_limit=2000000):
    """Measure both query frequency and clock mass, using a charged full lap."""
    if type(width) is not int or width < 1 or type(sweep_limit) is not int or sweep_limit < 1:
        raise ValueError('positive integer width and sweep budget required')
    initial = (1,)*width
    state, last_section = list(initial), 0
    counts, work, exceptions = Counter(), Counter(), []
    for elapsed in range(1, sweep_limit+1):
        _advance(state)
        work['physical_sweeps'] += 1
        work['physical_gates'] += width-1
        if state[-1] == 1:
            gap = elapsed-last_section
            last_section = elapsed
            predicted, cost = easy_fibre_clock(state)
            work['feature_inverse_sweeps'] += cost['inverse_sweeps']
            work['feature_inverse_gates'] += cost['inverse_gates']
            counts['section_queries'] += 1
            counts['total_clock'] += gap
            if predicted is not None:
                assert predicted == gap
                counts['proved_queries'] += 1
                counts['proved_clock'] += gap
            else:
                counts['exception_queries'] += 1
                counts['exception_clock'] += gap
                exceptions.append({'clock': gap, 'trailing_ones': cost['trailing_ones'],
                                   'target': list(state), 'phase_from_ones': elapsed})
        if tuple(state) == initial:
            return {'status': 'complete', 'width': width, 'period': elapsed,
                    'counts': dict(counts), 'work': dict(work),
                    'largest_exceptions': sorted(exceptions, key=lambda x: x['clock'],
                                                 reverse=True)[:3]}
    return {'status': 'sweep_limit', 'width': width, 'work': dict(work)}
