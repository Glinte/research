"""Independent complete-graph and compressed-history checks of sweep surgery."""

from collections import Counter
from pathlib import Path
import hashlib
import json

from snaperz import states,sweep,catalan_number
from payload_record_audit import physical_step,project,rightmost
from payload_surgery import (split_retraction,split_pair,split_label,
                             inverse_sweep,history,History,construct_return,CycleCache)


def audit_width(m):
    n = m+1
    work,verification = Counter(),Counter()
    larger = tuple(states(m+2))
    ordinary = {a:sweep(a) for a in larger}
    verification['ordinary_gates'] += len(larger)*(m+1)
    physical = {a:physical_step(a,verification) for a in larger}
    indegree = Counter(physical.values())
    pairs = {z:split_pair(z) for z in states(m)}
    labels = {inverse_sweep(b):z for z,(b,g) in pairs.items()}
    assert len(labels) == catalan_number(m)
    changed = set()
    for a in larger:
        b = ordinary[a]
        assert physical[a] == split_retraction(b)
        assert split_retraction(split_retraction(a)) == split_retraction(a)
        x,j = project(a)
        y = sweep(x)
        verification['trigger_base_gates'] += m
        trigger = j == rightmost(x) and rightmost(y) == j+1
        assert (ordinary[a] != physical[a]) == trigger == (a in labels)
        if split_retraction(a) != a:
            changed.add(a)
    assert changed == {b for b,g in pairs.values()}
    for z,(b,g) in pairs.items():
        assert split_label(b) == z
        assert split_retraction(b) == g and split_retraction(g) == g
        assert indegree[b] == 0 and indegree[g] == 2
    root = (m+2,)+(0,)*(m+1)
    assert labels[root] == (m,)+(0,)*(m-1)

    # Whole ordinary cycles independently give the first returns and counts.
    expected,remaining,covered,untouched = {},set(larger),0,0
    canonical = None
    while remaining:
        orbit,a = [],min(remaining)
        while True:
            remaining.remove(a)
            orbit.append(a)
            a = ordinary[a]
            if a == orbit[0]:
                break
        marks = [i for i,a in enumerate(orbit) if a in labels]
        if not marks:
            untouched += 1
            continue
        covered += len(orbit)
        prefix = [0]
        for a in orbit:
            prefix.append(prefix[-1]+a[-1])
        for i,j in zip(marks,marks[1:]+marks[:1]):
            clock = (j-i) % len(orbit) or len(orbit)
            visits = prefix[j]-prefix[i] if j > i else prefix[-1]-prefix[i]+prefix[j]
            expected[labels[orbit[i]]] = (labels[orbit[j]],clock,visits)
        if root in orbit:
            canonical = dict(period=len(orbit),terminal_visits=prefix[-1],
                             section_returns=len(marks),
                             maximum_gap=max((j-i)%len(orbit) or len(orbit)
                                             for i,j in zip(marks,marks[1:]+marks[:1])))
    records = []
    canonical_work = Counter()
    canonical_labels = set()
    z = (m,)+(0,)*(m-1)
    while z not in canonical_labels:
        canonical_labels.add(z)
        z = expected[z][0]
    assert z == (m,)+(0,)*(m-1)
    for z in pairs:
        local = Counter()
        row = construct_return(z,local)
        assert (row['target'],row['clock'],row['terminal_visits']) == expected[z]
        assert row['endpoint'] == inverse_sweep(pairs[row['target']][0])
        work.update(local)
        if z in canonical_labels:
            canonical_work.update(local)
        records.append((z,row['target'],row['clock'],row['terminal_visits'],row['base_period']))
    assert len({r[1] for r in records}) == len(pairs)
    assert sum(r[2] for r in records) == covered
    canonical['constructor_work'] = dict(canonical_work)
    canonical['direct_source_gates'] = canonical['period']*(m+1)
    return dict(label_width=m,source_width=m+2,labels=len(pairs),source_states=len(larger),
                covered_source_states=covered,untouched_source_cycles=untouched,
                maximum_clock=max(r[2] for r in records),canonical=canonical,
                return_table_sha256=hashlib.sha256(json.dumps(records).encode()).hexdigest(),
                construction_work=dict(work),verification_work=dict(verification))


def huge_controls():
    count = 10**100+1
    work = Counter()
    # An actual width-four silent base cycle, with an isolated final payload.
    a = (1,2,1,0)
    orbit = [a,sweep(a),sweep(sweep(a))]
    assert sweep(orbit[-1]) == a
    heights = [rightmost(x) for x in orbit]
    increments = [b-a for a,b in zip(heights,heights[1:]+heights[:1])]
    real = history(increments,work).repeated(count,work)
    prefix = real.safe_prefix(4,2,4,work)
    assert prefix.length == 3*count
    assert prefix.payload_at(4,2,4) == 4
    assert prefix.physical_terminal_visits(4,2,4) == 3*count
    real_work = dict(work)

    # Geometrically legal abstract height history, not an asserted base orbit.
    work = Counter()
    abstract = History.step(1,work).repeated(count,work).then(
        History.step(-1,work).repeated(count,work),work).repeated(3,work)
    prefix = abstract.safe_prefix(count+1,0,count+1,work)
    assert prefix.length == 2*count
    assert prefix.payload_at(count+1,0,count+1) == 0
    assert prefix.physical_terminal_visits(count+1,0,count+1) == count
    return dict(repetitions=count,actual_silent_cycle=dict(elapsed=3*count,work=real_work),
                abstract_height_walk=dict(first_exception=2*count,work=dict(work)))


def audit_canonical(n,base_budget=500000,rebuild=True):
    root = (n,)+(0,)*(n-1)
    a,period,visits = root,0,0
    expected = []
    projections = set()
    while True:
        projections.add(project(a)[0])
        ordinary = sweep(a)
        if split_retraction(ordinary) != ordinary:
            expected.append((split_label(ordinary),period,visits))
        visits += a[-1]
        period += 1
        a = ordinary
        if a == root:
            break
        if period >= 1000000:
            raise RuntimeError('canonical verification exceeded its explicit sweep cap')
    work,cached_work,clocks,base_periods = Counter(),Counter(),[],[]
    cache = CycleCache()
    for i,(z,time,count) in enumerate(expected):
        remaining = base_budget-cached_work['base_sweeps']
        if remaining < 1:
            raise RuntimeError('cached return construction exhausted its base budget')
        row = construct_return(z,cached_work,base_limit=remaining,cache=cache)
        if rebuild:
            remaining = base_budget-work['base_sweeps']
            if remaining < 1:
                raise RuntimeError('canonical return construction exhausted its base budget')
            assert row == construct_return(z,work,base_limit=remaining)
        next_z,next_time,next_count = expected[(i+1)%len(expected)]
        if i+1 == len(expected):
            next_time,next_count = period,visits
        assert row['target'] == next_z
        assert row['clock'] == next_time-time
        assert row['terminal_visits'] == next_count-count
        clocks.append(row['clock'])
        base_periods.append(row['base_period'])
    assert projections <= cache.owners.keys()
    assert all(any(x in projections for x in orbit) for orbit,_ in cache.cycles)
    assert len(projections)*n >= period
    if n % 2 == 0:
        assert len(projections) == period-1
    return dict(width=n,period=period,terminal_visits=visits,
                section_returns=len(expected),maximum_gap=max(clocks),
                distinct_projected_states=len(projections),cache_union_identity=True,
                distinct_base_periods=sorted(set(base_periods)),
                construction_work=dict(work),cached_work=dict(cached_work),
                direct_source_gates=period*(n-1),
                verification_sweep_cap=1000000,construction_base_sweep_cap=base_budget)


def main():
    rows = []
    for m in range(1,9):
        row = audit_width(m)
        rows.append(row)
        c = row['canonical']
        print(m+2,c['period'],c['section_returns'],c['maximum_gap'],flush=True)
    canonical = []
    for n in range(11,25):
        row = audit_canonical(n,rebuild=n<=20)
        canonical.append(row)
        print('canonical',n,row['period'],row['section_returns'],
              row['cached_work']['base_sweeps'],row['cached_work']['base_cycles_built'],flush=True)
    result = dict(widths=rows,canonical=canonical,large=huge_controls())
    files = ('payload_surgery.py','payload_surgery_audit.py','test_payload_surgery.py',
             'payload_records.py','payload_record_audit.py','snaperz.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/payload-sweep-surgery.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
