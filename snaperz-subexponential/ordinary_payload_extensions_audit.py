"""Independent ordinary-graph audit of compatible cycle extensions."""

from collections import Counter
from pathlib import Path
from math import lcm
import hashlib
import json

from snaperz import states,sweep
from payload_record_audit import project,rightmost
from ordinary_payload_extensions import compatible_extensions,PersistentExtension,descendant_counts
from bounded_four_wave import consecutive_family
from bounded_three import shield_block


def cycles(successor):
    remaining = set(successor)
    while remaining:
        x = min(remaining)
        orbit = []
        while True:
            remaining.remove(x)
            orbit.append(x)
            x = successor[x]
            if x == orbit[0]:
                break
        yield tuple(orbit)


def audit_width(n):
    work = Counter()
    base = {x:sweep(x) for x in states(n)}
    larger = {x:sweep(x) for x in states(n+1)}
    work['base_graph_sweeps'] = len(base)
    work['base_graph_gates'] = len(base)*(n-1)
    work['larger_graph_sweeps'] = len(larger)
    work['larger_graph_gates'] = len(larger)*n
    for x,y in base.items():
        if rightmost(y) == rightmost(x)-1:
            assert rightmost(base[y]) != rightmost(y)
        work['fall_constraint_checks'] += 1
    predicted,observed,owners,profiles = {},{}, {},[]
    categories = Counter()
    for orbit in cycles(base):
        key = min(orbit)
        for x in orbit:
            owners[x] = key
        result = compatible_extensions(orbit,work)
        profile = result['profile']
        category = 'constant' if profile['constant'] else 'persistent' if profile['persistent'] else str(profile['active_steps'])
        categories[category] += 1
        for kind in ('isolated','active'):
            for extension in result[kind]:
                assert all(larger[a] == b for a,b in zip(extension,extension[1:]+extension[:1]))
                assert len(set(extension)) == len(extension)
                predicted[min(extension)] = (key,kind,len(extension))
        profiles.append((key,result['maximum_word'],profile['active_steps']))
    for orbit in cycles(larger):
        projections = [project(x)[0] for x in orbit]
        compatible = all(base[x] == y for x,y in zip(projections,projections[1:]+projections[:1]))
        work['independent_projection_checks'] += len(orbit)
        if not compatible:
            continue
        keys = {owners[x] for x in projections}
        assert len(keys) == 1
        key = next(iter(keys))
        base_cycle_maximum = max(rightmost(x) for x in projections)
        kind = 'isolated' if project(orbit[0])[1] >= base_cycle_maximum+2 else 'active'
        observed[min(orbit)] = (key,kind,len(orbit))
    assert predicted == observed
    return dict(base_width=n,base_states=len(base),larger_states=len(larger),
                base_cycles=len(profiles),categories=dict(categories),
                compatible_cycles=len(observed),compatible_states=sum(v[2] for v in observed.values()),
                isolated_cycles=sum(v[1]=='isolated' for v in observed.values()),
                active_cycles=sum(v[1]=='active' for v in observed.values()),
                profile_sha256=hashlib.sha256(json.dumps(profiles).encode()).hexdigest(),work=dict(work))


def extension_controls():
    # A genuine period-39 base: an independent silent wave of period 13
    # followed by the three-phase shield. Its maximum word is 110.
    from bounded_four_wave import wave_state
    work = Counter()
    base_orbit = tuple(wave_state(7,t)+shield_block(4,t+1) for t in range(39))
    assert all(sweep(a)==b for a,b in zip(base_orbit,base_orbit[1:]+base_orbit[:1]))
    assert len(set(base_orbit)) == 39
    work['base_oracle_verification_gates'] += 39*10
    maximum = 9
    for count in (0,1,2,3,4,17,10004):
        extended = [PersistentExtension(a,maximum,t%3,count).materialize(work=work)
                    for t,a in enumerate(base_orbit)]
        assert len(set(extended)) == 39
        for a,b in zip(extended,extended[1:]+extended[:1]):
            assert sweep(a) == b
            work['extended_verification_gates'] += len(a)-1
        assert all(a[-1] == 0 for a in extended)

    # A very large-period supplied product needs no orbit discovery.
    product = consecutive_family(100)
    base = product.state_at(0)+shield_block(4,1)
    maximum = len(base)-2
    count,time = 10**100+7,10**120+11
    initial = PersistentExtension(base,maximum,0,count)
    endpoint_base = product.state_at(time)+shield_block(4,time+1)
    endpoint = PersistentExtension(endpoint_base,maximum,time%3,count)
    indices = sorted(set((0,1,maximum-1,maximum,maximum+1,maximum+2,
                          maximum+count-2,maximum+count-1,maximum+count,endpoint.width-1)))
    sampled = {i:endpoint.coordinate(i) for i in indices}
    work['symbolic_base_output_coordinates'] += 2*len(base)
    work['symbolic_coordinate_queries'] += len(indices)
    assert endpoint.terminal_visits(time) == initial.terminal_visits(time) == 0
    assert endpoint.last_position == maximum+count-int(count%3 == (time%3+1)%3)
    return dict(explicit_base_period=39,explicit_extension_counts=[0,1,2,3,4,17,10004],
                work=dict(work),symbolic=dict(base_width=len(base),extensions=count,
                width=endpoint.width,duration=time,primitive_period=lcm(3,product.period),
                endpoint_coordinate_samples=sampled,terminal_visits=0,
                primitive_period_lcm_inputs=len(product.blocks)+1,
                source_cycle_sweeps=0,scope='Supplied wave product and persistent extension, not a canonical orbit'))


def descendant_audit(max_seed_width=8):
    work = Counter()
    seeds,levels,descendants = 0,0,0
    for n in range(1,max_seed_width+1):
        for seed in cycles({x:sweep(x) for x in states(n)}):
            seeds += 1
            first = compatible_extensions(seed,work)
            profile = first['profile']
            kind = 'constant' if profile['constant'] else 'persistent' if profile['persistent'] else profile['active_steps']
            generation = [seed]
            for added in range(max(2*first['gap']+4,7)):
                expected = descendant_counts(first['gap'],len(seed),kind,added,work)
                histogram = Counter(len(orbit) for orbit in generation)
                assert set(histogram) <= {len(seed),2*len(seed)}
                assert histogram[len(seed)] == expected['same_period_cycles']
                assert histogram[2*len(seed)] == expected['doubled_period_cycles']
                assert sum(len(orbit) for orbit in generation) == expected['total_states']
                assert len({min(orbit) for orbit in generation}) == len(generation)
                if first['maximum_extension_steps'] is not None:
                    assert bool(generation) == (added <= first['maximum_extension_steps'])
                levels += 1
                descendants += len(generation)
                following = []
                for orbit in generation:
                    result = compatible_extensions(orbit,work)
                    following.extend(result['active'])
                    following.extend(result['isolated'])
                generation = following
    # This coefficient query supplies only a seed type and period. It is
    # an arithmetic check, not a claim that these parameters have a seed.
    large = descendant_counts(100,39,'persistent',10**100,work)
    assert large['same_period_cycles'] == 2**100
    assert large['doubled_period_cycles'] == (4**100-2**100)//2
    assert large['total_states'] == 39*4**100
    return dict(max_seed_width=max_seed_width,seeds=seeds,generation_checks=levels,
                descendant_cycles_checked=descendants,work=dict(work),
                symbolic_coefficient_query=large,
                symbolic_query_scope='Supplied classification parameters, with no seed-realization claim')


def main():
    rows = []
    for n in range(1,11):
        row = audit_width(n)
        rows.append(row)
        print(n,row['base_cycles'],row['compatible_cycles'],row['categories'],flush=True)
    result = dict(widths=rows,controls=extension_controls(),descendants=descendant_audit())
    files = ('ordinary_payload_extensions.py','ordinary_payload_extensions_audit.py',
             'test_ordinary_payload_extensions.py','payload_surgery.py','payload_record_audit.py',
             'snaperz.py','bounded_four_wave.py','bounded_three.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/ordinary-payload-extensions.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
