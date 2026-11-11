"""Exact forward jumps through proper-prefix erasure completions.

Code construction and suffix assembly have separate work ledgers and one
shared literal-sweep cap. Cached event arrays are shared by checkpoint
views; no unseen erasure trajectory or suffix period is supplied for free.
"""

from completion_from_code import catalan, weighted_power
from erasure_marginal_clock import natural
from snaperz import sweep


class SweepLimit(Exception):
    pass


class PrefixJumps:
    def __init__(self, sweep_cap, cache_mode='checkpoints', cut_rule='largest'):
        natural(sweep_cap, 'sweep_cap')
        if cache_mode not in ('none', 'queries', 'checkpoints'):
            raise ValueError('unknown code-cache mode')
        if cut_rule not in ('largest', 'balanced'):
            raise ValueError('unknown balanced-cut rule')
        self.sweep_cap = sweep_cap
        self.cache_mode, self.cut_rule = cache_mode, cut_rule
        self.codes = {}
        self.work = {key: 0 for key in (
            'scalar_sweeps', 'scalar_gates', 'code_sweeps', 'code_gates',
            'code_reused_clock', 'code_queries', 'code_lookups',
            'code_lookup_coordinates', 'returned_event_coordinates',
            'stored_code_records', 'stored_key_coordinates',
            'stored_code_arrays', 'stored_event_coordinates',
            'peak_pending_records', 'peak_pending_key_coordinates',
            'power_calls', 'power_sweeps', 'power_gates', 'cycle_skipped_sweeps',
            'arrival_sweeps', 'arrival_gates', 'prefix_jumps',
            'prefix_scan_coordinates', 'checkpoint_coordinate_checks')}

    def remaining(self):
        w = self.work
        return self.sweep_cap - sum(w[key] for key in
                                   ('scalar_sweeps', 'code_sweeps',
                                    'power_sweeps', 'arrival_sweeps'))

    def literal(self, state, kind):
        if self.remaining() <= 0:
            raise SweepLimit(kind)
        self.work[kind + '_sweeps'] += 1
        self.work[kind + '_gates'] += len(state) - 1
        return sweep(state)

    def proper_cuts(self, state):
        mass = 0
        cuts = []
        for length, value in enumerate(state[:-1], 1):
            self.work['prefix_scan_coordinates'] += 1
            mass += value
            if mass == length:
                cuts.append(length)
        return cuts

    def code(self, source):
        source = catalan(source)
        self.work['code_queries'] += 1
        current, elapsed, events = source, 0, []
        pending = []
        pending_coordinates = 0
        after_deletion = False
        while current:
            lookup = self.cache_mode == 'checkpoints' or (
                self.cache_mode == 'queries' and elapsed == 0)
            if lookup:
                self.work['code_lookups'] += 1
                self.work['code_lookup_coordinates'] += len(current)
                known = self.codes.get(current)
                if known is not None:
                    stored, offset, index = known
                    self.work['code_reused_clock'] += stored[-1] - offset
                    events.extend(elapsed + event - offset for event in stored[index:])
                    break
            checkpoint = False
            if self.cache_mode == 'checkpoints':
                checkpoint = elapsed == 0 or after_deletion
                if not checkpoint and len(current) >= 17:
                    self.work['checkpoint_coordinate_checks'] += 1
                    if current[0] >= 17:
                        # Charge all inspected positions; do not hide the
                        # sampling predicate behind the equality cache.
                        checkpoint = True
                        for value in current[1:17]:
                            self.work['checkpoint_coordinate_checks'] += 1
                            if value:
                                checkpoint = False
                                break
            if self.cache_mode != 'none' and (elapsed == 0 or
                    self.cache_mode == 'checkpoints' and checkpoint):
                pending.append((current, elapsed, len(events)))
                pending_coordinates += len(current)
                self.work['peak_pending_records'] = max(
                    self.work['peak_pending_records'], len(pending))
                self.work['peak_pending_key_coordinates'] = max(
                    self.work['peak_pending_key_coordinates'], pending_coordinates)
            current = self.literal(current, 'code')
            elapsed += 1
            after_deletion = current[-1] == 1
            if after_deletion:
                current = current[:-1]
                events.append(elapsed)
        result = tuple(events)
        self.work['returned_event_coordinates'] += len(result)
        assert len(result) == len(source)
        if pending:
            self.work['stored_code_arrays'] += 1
            self.work['stored_event_coordinates'] += len(result)
            for state, offset, index in pending:
                assert state not in self.codes
                self.codes[state] = result, offset, index
                self.work['stored_code_records'] += 1
                self.work['stored_key_coordinates'] += len(state)
        return result

    def assemble(self, code, suffix):
        code = tuple(code)
        suffix = catalan(suffix)
        previous = visits = 0
        for event in code:
            natural(event, 'arrival time', 1)
            if event <= previous:
                raise ValueError('strictly increasing arrival times are required')
            power = weighted_power(suffix, event - previous - 1, self.remaining())
            self.work['power_calls'] += 1
            self.work['power_sweeps'] += power['work']['sweeps']
            self.work['power_gates'] += power['work']['gates']
            self.work['cycle_skipped_sweeps'] += power['work']['cycle_skipped_sweeps']
            if power['status'] != 'complete':
                raise SweepLimit('suffix power')
            visits += power['terminal_visits']
            suffix = self.literal((1,) + power['state'], 'arrival')
            visits += suffix[-1]
            previous = event
        return suffix, previous, visits

    def step(self, state):
        cuts = self.proper_cuts(state)
        if not cuts:
            after = self.literal(state, 'scalar')
            return after, 1, after[-1], None
        cut = (cuts[-1] if self.cut_rule == 'largest' else
               min(cuts, key=lambda k: abs(len(state) - 2 * k)))
        code = self.code(state[:cut])
        after, elapsed, visits = self.assemble(code, state[cut:])
        self.work['prefix_jumps'] += 1
        return after, elapsed, visits, cut


def run_from_prime(source, sweep_cap=2_000_000, cache_mode='checkpoints',
                   cut_rule='largest', first_prime=False, retain_jumps=False):
    source = catalan(source)
    if type(first_prime) is not bool or type(retain_jumps) is not bool:
        raise ValueError('Boolean return and chart options required')
    engine = PrefixJumps(sweep_cap, cache_mode, cut_rule)
    if engine.proper_cuts(source):
        raise ValueError('a prime Catalan source is required')
    current = source
    elapsed = visits = 0
    jumps = []
    try:
        while True:
            before = dict(engine.work)
            after, duration, observed, cut = engine.step(current)
            if retain_jumps and cut is not None:
                jumps.append({'source': current, 'prefix_width': cut,
                              'clock': duration, 'terminal_visits': observed,
                              'new_code_sweeps': engine.work['code_sweeps'] - before['code_sweeps'],
                              'reused_code_clock': engine.work['code_reused_clock'] - before['code_reused_clock']})
            current = after
            elapsed += duration
            visits += observed
            if (not engine.proper_cuts(current) if first_prime else current == source):
                break
    except SweepLimit as error:
        result = {'status': 'sweep_cap', 'unfinished_stage': str(error),
                  'source': source, 'last_completed_state': current,
                  'completed_elapsed': elapsed, 'work': dict(engine.work)}
    else:
        w = engine.work
        assert w['scalar_sweeps'] + w['code_sweeps'] + w['code_reused_clock'] == elapsed
        assert (w['power_sweeps'] + w['arrival_sweeps'] + w['cycle_skipped_sweeps']
                == elapsed - w['scalar_sweeps'])
        result = {'status': 'complete', 'source': source, 'state': current,
                  'clock': elapsed, 'terminal_visits': visits, 'work': dict(w)}
        if not first_prime:
            result['period'] = elapsed
    if retain_jumps:
        result['jumps'] = jumps
    return result


def count_prefix_jumps(width, **kwargs):
    natural(width, 'width', 1)
    if kwargs.get('first_prime'):
        raise ValueError('the canonical counter requires a full root return')
    root = (width,) + (0,) * (width - 1)
    result = run_from_prime(root, **kwargs)
    result['width'] = width
    if result['status'] == 'complete':
        epsilon = result['terminal_visits'] % 2 if width >= 2 else 0
        result.update(epsilon=epsilon,
                      pulses=(1 + epsilon) * result['period'] - width + 1)
    return result
