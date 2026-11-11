"""Independent physical-occupancy audit of payload summaries and graph ranks."""

from collections import Counter,deque
from dataclasses import asdict
from pathlib import Path
import hashlib
import json

from snaperz import states,sweep,catalan_number
from payload_records import WalkSummary,summarize,describe_cycle


def physical_step(state,work=None):
    """Direct occupancy rule; no payload deletion or position table is used."""
    a = list(state)
    for i in range(len(a)-1):
        if work is not None:
            work['physical_gate_slots'] += 1
        if a[i] == 0:
            continue
        if work is not None:
            work['terminal_scan_coordinate_budget'] += len(a)-i-1
        last = not any(a[i+1:])
        if a[i] == 1:
            if not last:
                a[i],a[i+1] = a[i+1]+1,0
        else:
            pushed = min(2,a[i]-1) if last else 1
            a[i] -= pushed
            a[i+1] += pushed
    if work is not None:
        work['physical_sweeps'] += 1
    return tuple(a)


def project(state):
    j = max(i for i,a in enumerate(state) if a)
    x = list(state)
    x[j] -= 1
    assert x[-1] == 0
    return tuple(x[:-1]),j


def lift(x,j):
    a = list(x)+( [0] )
    a[j] += 1
    return tuple(a)


def rightmost(x):
    return max(i for i,a in enumerate(x) if a)


def audit_width(n):
    work = Counter()
    base = tuple(states(n))
    successor = {x:sweep(x) for x in base}
    work['base_sweeps'] += len(base)
    work['base_gates'] += len(base)*(n-1)
    position = {x:rightmost(x) for x in base}
    cycles,owner,remaining = [],{},set(base)
    while remaining:
        root = min(remaining)
        orbit,x = [],root
        while True:
            remaining.remove(x)
            owner[x] = len(cycles)
            orbit.append(x)
            x = successor[x]
            if x == root:
                break
        heights = [position[x] for x in orbit]
        differences = [b-a for a,b in zip(heights,heights[1:]+heights[:1])]
        summary = summarize(differences,work)
        expected = describe_cycle(summary,heights[0],n)
        cycles.append(dict(orbit=orbit,heights=heights,summary=summary,expected=expected))

    physical = tuple(states(n+1))
    physical_set = set(physical)
    images = {a:physical_step(a,work) for a in physical}
    indegree = Counter(images.values())
    assert set(images.values()) <= physical_set
    for a,b in images.items():
        x,j = project(a)
        y,k = project(b)
        assert y == successor[x]
        step = WalkSummary.step(position[y]-position[x])
        assert k == step.payload_at(j,position[x],n)
        work['projection_and_local_map_checks'] += 1

    # Functional-graph peeling independently finds every physical transient.
    residual = {a:indegree[a] for a in physical}
    queue = deque(a for a in physical if residual[a] == 0)
    peeled = []
    while queue:
        a = queue.popleft()
        peeled.append(a)
        b = images[a]
        residual[b] -= 1
        if residual[b] == 0:
            queue.append(b)
    depth = {a:0 for a in physical if residual[a]}
    for a in reversed(peeled):
        depth[a] = 1+depth[images[a]]
    histograms = [Counter() for _ in cycles]
    seen = set()
    for root in physical:
        if not residual[root] or root in seen:
            continue
        a,length = root,0
        while True:
            seen.add(a)
            length += 1
            a = images[a]
            if a == root:
                break
        histograms[owner[project(root)[0]]][length] += 1
    total,recurrent,maxdepth = Counter(),Counter(),Counter()
    for a in physical:
        key = owner[project(a)[0]]
        total[key] += 1
        recurrent[key] += depth[a] == 0
        maxdepth[key] = max(maxdepth[key],depth[a])
    for key,cycle in enumerate(cycles):
        predicted = cycle['expected']
        assert histograms[key] == Counter(predicted['physical_cycles'])
        assert recurrent[key] == predicted['recurrent_states']
        assert total[key]-recurrent[key] == predicted['transient_states']
        assert maxdepth[key] == predicted['maximum_transient_depth']

    branch_count = catalan_number(n-1) if n >= 2 else 0
    distribution = Counter(indegree[a] for a in physical)
    assert distribution[0] == distribution[2] == branch_count
    assert set(distribution) <= {0,1,2}
    assert sum(position[y] > position[x] for x,y in successor.items()) == branch_count

    # Independently compose the physical successor table for selected times.
    times = sorted(set((0,1,2,3,5,8,13,max(depth.values()))))
    powers = [images]
    counts = [{a:a[-1] for a in physical}]
    while (1 << len(powers)) <= max(times):
        previous = powers[-1]
        counts.append({a:counts[-1][a]+counts[-1][previous[a]] for a in physical})
        powers.append({a:previous[previous[a]] for a in physical})
        work['physical_table_lookups'] += 2*len(physical)
        work['physical_count_additions'] += len(physical)
    ranks = []
    for time in times:
        full_map,full_count = {},{}
        for a in physical:
            b,t,bit,count = a,time,0,0
            while t:
                if t & 1:
                    count += counts[bit][b]
                    work['physical_count_additions'] += 1
                    b = powers[bit][b]
                    work['physical_table_lookups'] += 1
                t >>= 1
                bit += 1
            full_map[a] = b
            full_count[a] = count
        rank = len(set(full_map.values()))
        predicted = 0
        for cycle in cycles:
            orbit,heights = cycle['orbit'],cycle['heights']
            p = len(orbit)
            for phase,x in enumerate(orbit):
                if time >= p:
                    turns,remainder = divmod(time,p)
                    rotated = heights[phase:]+heights[:phase]
                    increments = [b-a for a,b in zip(rotated,rotated[1:]+rotated[:1])]
                    lap = summarize(increments,work)
                    summary = lap.repeated(turns,work).then(summarize(increments[:remainder],work),work)
                else:
                    trace = [heights[(phase+j)%p] for j in range(time+1)]
                    summary = summarize([b-a for a,b in zip(trace,trace[1:])],work)
                predicted += summary.fibre_rank(position[x],n)
                for j in range(position[x],n+1):
                    target = full_map[lift(x,j)]
                    y,k = project(target)
                    assert y == orbit[(phase+time)%p]
                    assert k == summary.payload_at(j,position[x],n)
                    assert full_count[lift(x,j)] == summary.physical_terminal_visits(j,position[x],n)
                    work['full_history_payload_checks'] += 1
        assert rank == predicted
        ranks.append(dict(time=time,image_size=rank))
    return dict(width=n,base_states=len(base),physical_states=len(physical),
                base_cycles=len(cycles),physical_cycles=sum(sum(h.values()) for h in histograms),
                recurrent_states=sum(recurrent.values()),transient_states=len(peeled),
                maximum_transient_depth=max(depth.values()),indegrees=dict(sorted(distribution.items())),
                selected_ranks=ranks,work=dict(work))


def huge_control():
    work = Counter()
    count = 10**100+1
    lap = WalkSummary.step(1).then(WalkSummary.step(-1),work)
    result = lap.repeated(count,work)
    assert result.length == 2*count
    assert result.terminal_visits(0,2) == count
    assert [result.payload_at(j,0,2) for j in range(3)] == [2,2,0]
    assert result.fibre_rank(0,2) == 2
    assert result.minimum_visits == result.maximum_visits == count
    return dict(scope='Actual width-two blockless cycle repeated a supplied number of times',
                repetitions=count,summary=asdict(result),work=dict(work))


def main():
    rows = []
    for n in range(1,10):
        row = audit_width(n)
        rows.append(row)
        print(n,row['physical_cycles'],row['transient_states'],row['maximum_transient_depth'],flush=True)
    result = dict(widths=rows,large=huge_control())
    files = ('payload_records.py','payload_record_audit.py','test_payload_records.py','snaperz.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/payload-record-maxima.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
