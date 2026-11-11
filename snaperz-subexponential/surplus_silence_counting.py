"""Exact inverse event recursion through unbalanced zero boundaries.

Small suffix cycles may have deficient or surplus mass. Prefix queries
stop at positive terminal occupancy, or at overflow when a zero-headed
suffix permits the fixed boundary (1,0). Full counting uses the all-one
section marker so an unbalanced jump cannot skip its return.
"""

from bisect import bisect_right
from collections import Counter
import time

from arithmetic_return_family import inverse_sweep


class WorkLimit(Exception):
    pass


class SurplusSilenceCounter:
    def __init__(self, block_limit=4, mass_limit=None, memoize=True,
                 sweep_limit=2000000, call_limit=5000000, allow_unit_boundary=True):
        if mass_limit is None:
            mass_limit = block_limit
        if any(type(v) is not int or v < 1
               for v in (block_limit, mass_limit, sweep_limit, call_limit)):
            raise ValueError('positive integer limits required')
        self.block_limit, self.mass_limit = block_limit, mass_limit
        self.memoize, self.sweep_limit, self.call_limit = memoize, sweep_limit, call_limit
        self.allow_unit_boundary = allow_unit_boundary
        self.events, self.cycles, self.work = {}, {}, Counter()
        self.cache_hit_clocks = Counter()
        self.largest_reuse = None

    def _step(self, state, kind):
        if self.work['inverse_sweeps'] >= self.sweep_limit:
            raise WorkLimit('inverse-sweep budget exhausted')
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
            sections = {threshold: [i for i, x in enumerate(orbit) if x[-1] >= threshold]
                        for threshold in (1, 2)}
            for i, x in enumerate(orbit):
                self.cycles[x] = (orbit, i, sections)
            self.work['catalogue_coordinates_retained'] += len(state)*len(orbit)
            self.work['catalogue_cycles'] += 1
        return self.cycles[state]

    def _jump(self, state, remaining=None, stop_at_event=False, threshold=1):
        self.work['jump_calls'] += 1
        mass, cut, prefix_threshold = 0, None, None
        for width in range(1, min(self.block_limit, len(state)-1)+1):
            self.work['cut_candidates_checked'] += 1
            mass += state[-width]
            quiet_limit = 1+int(self.allow_unit_boundary and state[-width] == 0)
            if mass <= self.mass_limit and state[-width-1] < quiet_limit:
                cut = len(state)-width
                prefix_threshold = quiet_limit
        if cut is None:
            return 1, self._step(state, 'literal')
        orbit, phase, sections = self._cycle(state[cut:])
        section = sections[threshold]
        bound = remaining
        if stop_at_event and section:
            j = bisect_right(section, phase)
            wait = section[j]-phase if j < len(section) else section[0]+len(orbit)-phase
            bound = wait if bound is None else min(bound, wait)
        elapsed, prefix, _ = self.event(state[:cut], bound, prefix_threshold)
        result = prefix+orbit[(phase+elapsed) % len(orbit)]
        self.work['block_jumps'] += 1
        self.work['block_elapsed_nested'] += elapsed
        self.work['jump_coordinates_copied'] += len(result)
        self.work['balance_coordinates_inspected'] += cut
        if prefix_threshold == 2:
            self.work['overflow_boundary_jumps'] += 1
            self.work['overflow_boundary_elapsed_nested'] += elapsed
        if sum(state[:cut]) != cut:
            self.work['unbalanced_jumps'] += 1
            self.work['unbalanced_elapsed_nested'] += elapsed
        return elapsed, result

    def event(self, state, limit=None, threshold=1):
        """First strictly positive-time inverse state with last >=threshold.

        A finite limit returns the exact endpoint when no event occurs.
        An unlimited query is only promised to terminate when an event
        exists; work limits still bound unsuccessful searches.
        """
        state = tuple(state)
        if (not state or any(type(v) is not int or v < 0 for v in state)
                or type(threshold) is not int or threshold not in (1, 2)
                or (limit is not None and (type(limit) is not int or limit < 0))):
            raise ValueError('nonnegative nonempty state, threshold 1 or 2, and optional nonnegative limit required')
        if self.work['event_calls'] >= self.call_limit:
            raise WorkLimit('event-call budget exhausted')
        self.work['event_calls'] += 1
        self.work['event_input_coordinates_checked'] += len(state)
        key = state, threshold
        if self.memoize and key in self.events:
            elapsed, result = self.events[key]
            if limit is None or elapsed <= limit:
                self.work['event_cache_hits'] += 1
                self.work['cache_reused_clock'] += elapsed
                self.work['cache_hit_coordinates'] += len(state)
                self.cache_hit_clocks[elapsed] += 1
                if self.largest_reuse is None or elapsed > self.largest_reuse['clock']:
                    self.largest_reuse = {'clock': elapsed, 'width': len(state),
                                          'mass': sum(state), 'threshold': threshold,
                                          'input': state, 'output': result}
                return elapsed, result, True
        initial, elapsed = state, 0
        while limit is None or elapsed < limit:
            steps, state = self._jump(state, None if limit is None else limit-elapsed, True, threshold)
            elapsed += steps
            if state[-1] >= threshold:
                if self.memoize:
                    if key not in self.events:
                        self.work['event_coordinates_retained'] += 2*len(initial)
                    self.events[key] = (elapsed, state)
                return elapsed, state, True
        return elapsed, state, False

    def statistics(self):
        return {'work': dict(self.work), 'event_cache_entries': len(self.events),
                'catalogue_states': len(self.cycles),
                'cache_hit_clock_histogram': dict(sorted(self.cache_hit_clocks.items())),
                'largest_reused_event': self.largest_reuse}

    def count(self, width):
        if type(width) is not int or width < 1:
            raise ValueError('positive integer width required')
        if self.work:
            raise ValueError('use a fresh counter for a charged complete count')
        started = time.monotonic()
        marker = (1,)*width
        state, period, actions, replay = marker, 0, 0, 0
        try:
            while True:
                steps, state, hit = self.event(state)
                assert hit
                period += steps
                actions += 1
                if state == marker:
                    break
            epsilon = 0
            midpoint_phase = None
            if period % 2 == 0:
                midpoint_phase = (width-1+period//2) % period
                state = marker
                while replay < midpoint_phase:
                    steps, state = self._jump(state, midpoint_phase-replay)
                    replay += steps
                epsilon = state[-1]
            assert self.work['literal_sweeps']+self.work['cache_reused_clock'] == period+replay
            result = {'status': 'verified', 'period': period, 'epsilon': epsilon,
                      'pulses': (1+epsilon)*period-width+1,
                      'section_actions': actions, 'midpoint_inverse_phase_from_ones': midpoint_phase,
                      'required_elapsed_clock': period+replay}
        except WorkLimit as error:
            result = {'status': 'work_limit', 'reason': str(error)}
        result.update({'width': width, 'block_limit': self.block_limit,
                       'mass_limit': self.mass_limit, 'memoize': self.memoize,
                       'allow_unit_boundary': self.allow_unit_boundary,
                       **self.statistics(), 'elapsed_seconds': time.monotonic()-started})
        return result
