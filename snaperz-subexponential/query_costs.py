"""Observe recursive profile costs without changing the underlying schedule.

Engine and observer ledgers are separate. Exclusive query costs subtract
direct children's inclusive costs, so they partition the engine's work.
Literal overlap is diagnostic only: no recorded state is used as an answer.
"""

from collections import Counter

from erasure_profiles import Code, Profile, ProfileEngine
from erasure_marginal_clock import natural


METRICS = ('literal_sweeps', 'literal_gates', 'selected_operations',
           'cycle_skipped_clock')


class ObserverLimit(Exception):
    pass


def horizon_group(horizon):
    if horizon is None:
        return 'all'
    for bound, label in ((0, '0'), (1, '1'), (10, '2..10'), (100, '11..100')):
        if horizon <= bound:
            return label
    return '>100'


class QueryCostEngine(ProfileEngine):
    def __init__(self, observer_record_cap=1_000_000,
                 observer_operation_cap=100_000_000, **options):
        super().__init__(**options)
        natural(observer_record_cap, 'observer_record_cap')
        natural(observer_operation_cap, 'observer_operation_cap')
        self.observer_record_cap = observer_record_cap
        self.observer_operation_cap = observer_operation_cap
        self.observer = Counter()
        self.queries, self.origins, self.literal_owners = {}, Counter(), {}
        self.frames, self.jump_contexts = [], []
        self.overlap = Counter()

    def observe(self, kind, amount=1):
        self.observer[kind] += amount
        self.observer['selected_operations'] += amount
        if self.observer['selected_operations'] > self.observer_operation_cap:
            raise ObserverLimit('observer_operation_cap')

    def retain(self, kind, key, mapping, value):
        if key in mapping:
            return
        total = len(self.queries) + len(self.origins) + len(self.literal_owners)
        if total >= self.observer_record_cap:
            raise ObserverLimit('observer_record_cap')
        self.observe(kind)
        mapping[key] = value
        self.observer['peak_retained_records'] = max(
            self.observer['peak_retained_records'], total + 1)

    def invoke(self, kind, source, horizon, action):
        key = (kind, source, horizon)
        self.observe('query_key_coordinates', len(source) + 2)
        self.retain('query_records', key, self.queries,
                    dict(calls=0, inclusive=[0] * 4, exclusive=[0] * 4))
        record = self.queries[key]
        record['calls'] += 1
        before = tuple(self.work[k] for k in METRICS)
        children = [0] * 4
        self.frames.append((key, children))
        self.observer['maximum_frame_depth'] = max(
            self.observer['maximum_frame_depth'], len(self.frames))
        try:
            return action()
        finally:
            self.frames.pop()
            delta = [self.work[k] - value for k, value in zip(METRICS, before)]
            for i, value in enumerate(delta):
                record['inclusive'][i] += value
                record['exclusive'][i] += value - children[i]
                if self.frames:
                    self.frames[-1][1][i] += value
            # Finalization cannot raise and hide the engine's original cap.
            self.observer['finalized_frames'] += 1

    def _code(self, source):
        method = super()._code
        return self.invoke('code', source, None, lambda: method(source))

    def _power(self, source, steps):
        if steps > 100 and self.jump_contexts:
            depth, prefix, events, clock = self.jump_contexts[-1]
            if depth == len(self.frames):
                origin = (len(source), steps, prefix, events, clock)
                self.observe('origin_key_coordinates', len(prefix) + len(events) + 3)
                self.retain('origin_records', origin, self.origins, 0)
                self.origins[origin] += 1
        method = super()._power
        return self.invoke('power', source, steps, lambda: method(source, steps))

    def jump(self, state, cut, code, clock):
        self.observe('jump_prefix_coordinates', cut)
        self.jump_contexts.append((len(self.frames), state[:cut],
                                   code.events[cut], clock))
        try:
            return super().jump(state, cut, code, clock)
        finally:
            self.jump_contexts.pop()

    def literal(self, state, kind='scalar'):
        after = super().literal(state, kind)
        if self.frames:
            owner = self.frames[-1][0]
            if owner[0] == 'power' and owner[2] > 100:
                self.observe('literal_key_coordinates', len(state))
                group = (len(state), owner[2], kind)
                self.overlap[group + ('calls',)] += 1
                previous = self.literal_owners.get(state)
                if previous is not None:
                    self.overlap[group + ('repeat',)] += 1
                    self.observe('owner_comparison_coordinates', len(owner[1]) + 2)
                    if previous != owner:
                        self.overlap[group + ('different_first_owner',)] += 1
                else:
                    self.retain('literal_records', state, self.literal_owners, owner)
        return after

    def assert_partition(self):
        assert not self.frames and not self.jump_contexts
        for i, metric in enumerate(METRICS):
            assert sum(row['exclusive'][i] for row in self.queries.values()) == self.work[metric]
        assert all(min(row['exclusive']) >= 0 for row in self.queries.values())

    def report(self, top=20):
        """Build an output report after computation; serialization is separate."""
        self.assert_partition()
        groups, overlap = {}, Counter()
        for (kind, source, horizon), row in self.queries.items():
            group = groups.setdefault(kind + '/' + horizon_group(horizon), Counter())
            group['queries'] += 1
            group['calls'] += row['calls']
            for metric, value in zip(METRICS, row['exclusive']):
                group[metric] += value
        for (width, horizon, kind, metric), value in self.overlap.items():
            overlap[metric + '_sweeps'] += value
            overlap[metric + '_gates'] += max(0, width - 1) * value

        def query_row(item):
            (kind, source, horizon), row = item
            answer = (self.codes.get(source) if kind == 'code' else
                      self.powers.get((source, horizon)))
            result = dict(kind=kind, source=source, width=len(source),
                          horizon=horizon, **row)
            if isinstance(answer, (Code, Profile)):
                result.update(clock=answer.clock, full_events=answer.events[len(source)])
            if isinstance(answer, Profile):
                result.update(endpoint=answer.state, visits=answer.visits)
            return result

        ranked = sorted(self.queries.items(), key=lambda item: item[1]['exclusive'][1],
                        reverse=True)
        return dict(work=dict(self.work), observer=dict(self.observer),
                    query_count=len(self.queries), groups=groups,
                    overlap=dict(overlap),
                    overlap_groups=[dict(width=w, horizon=h, kind=k, metric=m, value=v)
                                    for (w, h, k, m), v in sorted(self.overlap.items())],
                    top_queries=[query_row(item) for item in ranked[:top]],
                    top_origins=[dict(width=w, horizon=h, prefix=p, events=e,
                                      jump_clock=c, calls=v)
                                 for (w, h, p, e, c), v in self.origins.most_common(top)])
