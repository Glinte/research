"""Independent finite replays and charged binary-time boundary reductions."""

from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from binary_mass_retiming import retiming_word_fast
from four_cell_dynamics import FourCellOrbit, period_census
from mass_shell_reflections import reversible_cycle_count
from quadratic_five_cell import QuadraticFiveOrbit, advance, macro_summary, orbit_shift
from snaperz import sweep
from test_rotation_chamber import compositions


def integer_record(value):
    raw=value.to_bytes(max(1,(value.bit_length()+7)//8),'big')
    return dict(bits=value.bit_length(),sha256=sha256(raw).hexdigest())


def four_cells():
    checks,work,reflection_work,rows=Counter(),Counter(),Counter(),[]
    for width in range(1,5):
        for mass in range(37):
            unseen=set(compositions(width,mass))
            periods,preserved=Counter(),0
            while unseen:
                start=x=min(unseen)
                states=[]
                while not states or x!=start:
                    states.append(x)
                    unseen.remove(x)
                    x=sweep(x)
                    checks['reference_sweeps']+=1
                    checks['reference_gates']+=width-1
                periods[len(states)]+=1
                preserved+=retiming_word_fast(start,reflection_work) in states
                orbit=FourCellOrbit(start,work)
                assert orbit.period==len(states)
                for t,x in enumerate(states):
                    assert orbit.state_at(orbit.phase+t)==x
                    located=FourCellOrbit(x,work)
                    assert (located.key,located.phase)==(orbit.key,(orbit.phase+t)%orbit.period)
                    checks['address_checks']+=1
                assert orbit.terminal_visits(orbit.phase,orbit.period)==sum(x[-1]==1 for x in states)
            assert dict(periods)==period_census(width,mass)
            assert sum(p*c for p,c in periods.items())==comb(mass+width-1,width-1)
            assert preserved==reversible_cycle_count(width,mass)
            checks['cycles']+=sum(periods.values())
            rows.append(dict(width=width,mass=mass,period_counts=dict(periods),preserved_cycles=preserved))
    return dict(rows=rows,checks=dict(checks),constructor_work=dict(work),reflection_work=dict(reflection_work))


def five_cell_macros():
    checks,digest,examples=Counter(),sha256(),[]
    for a in range(2,81):
        for b in range(81):
            x=(1,1,a,1,b)
            clock=visits=returns=0
            while True:
                visits+=x[-1]==1
                x=sweep(x)
                clock+=1
                returns+=x[0]==1
                if x[0]==x[1]==x[3]==1 and x[2]>=2:
                    break
            row=macro_summary(a,b)
            assert (x,clock,visits,returns)==(row['endpoint'],row['elapsed'],row['terminal_visits'],row['head_one_returns'])
            checks['cases']+=1
            checks['reference_sweeps']+=clock
            checks['reference_gates']+=4*clock
            checks[f'branch_{returns}_returns']+=1
            digest.update(repr((a,b,x,clock,visits,returns)).encode())
            if (a,b) in ((2,0),(2,1),(3,0),(3,1),(2,2),(7,11),(80,80)):
                examples.append(dict(a=a,b=b,**row))
    return dict(checks=dict(checks),all_rows_sha256=digest.hexdigest(),examples=examples)


def five_cell_cycles():
    checks,work,rows=Counter(),Counter(),[]
    small_sets={}
    for mass in range(5,101):
        union=set() if mass<=16 else None
        total=0
        for a in ((2,) if mass%2 else (2,3)):
            b=mass-3-a
            orbit=QuadraticFiveOrbit(a,b,work)
            x=(1,1,a,1,b)
            states=[]
            while not states or x!=states[0]:
                states.append(x)
                x=sweep(x)
                checks['reference_sweeps']+=1
                checks['reference_gates']+=4
            if union is not None:
                union.update(states)
            assert len(states)==orbit.period
            bits=[int(x[-1]==1) for x in states]
            assert sum(bits)==orbit.visits_per_period
            total+=len(states)
            phases=range(len(states)) if mass<=40 else sorted({0,1,mass,len(states)//2,len(states)-1})
            for t in phases:
                assert orbit.state_at(t)==states[t]
                found=QuadraticFiveOrbit.locate(states[t],work)
                assert (found.key,found.phase)==(orbit.key,t)
                checks['address_checks']+=1
            for t in (0,len(states)//2,len(states)-1):
                duration=2*len(states)+mass
                expected=sum(bits[(t+j)%len(states)] for j in range(duration))
                assert orbit.terminal_visits(t,duration)==expected
                checks['partial_count_queries']+=1
            rows.append(dict(mass=mass,a=a,b=b,period=orbit.period,
                             macro_period=orbit.length,terminal_visits=orbit.visits_per_period))
        assert total==mass*mass+mass-19
        if union is not None:
            small_sets[mass]=union
    for mass,expected in small_sets.items():
        accepted=set()
        for x in compositions(5,mass):
            try:
                orbit=QuadraticFiveOrbit.locate(x,work)
            except ValueError:
                checks['membership_rejections']+=1
                continue
            assert orbit.state_at(orbit.phase)==x
            accepted.add(x)
            checks['membership_acceptances']+=1
        assert accepted==expected
    return dict(rows=rows,checks=dict(checks),constructor_work=dict(work))


def binary_controls():
    big,horizon=1<<1000,1<<5000
    work,rows=Counter(),[]
    for a,b in ((2,big),(2,big+1),(3,big)):
        orbit=QuadraticFiveOrbit(a,b,work)
        source=orbit.state_at(horizon//3)
        result=advance(source,horizon,work)
        assert orbit_shift(source,result['endpoint'],work)==horizon%orbit.period
        assert sweep(result['endpoint'])==orbit.state_at(horizon//3+horizon+1)
        y,visits=source,0
        for _ in range(1000):
            visits+=y[-1]==1
            y=sweep(y)
        reference=advance(source,1000,work)
        assert (reference['endpoint'],reference['terminal_visits'])==(y,visits)
        rows.append(dict(a=a,b=integer_record(b),mass=integer_record(orbit.mass),
                         period=integer_record(orbit.period),macro_period=integer_record(orbit.length),
                         duration=integer_record(horizon),terminal_visits=integer_record(result['terminal_visits']),
                         endpoint_sha256=sha256(repr(result['endpoint']).encode()).hexdigest(),
                         reference_sweeps=1000,reference_gates=4000))
    four_rows=[]
    for x in ((big,0,0,0),(1,0,big,7),(1,big,1,2),(1,1,big,3),(0,big,5,1)):
        orbit=FourCellOrbit(x,work)
        y=orbit.state_at(orbit.phase+horizon)
        assert sweep(y)==orbit.state_at(orbit.phase+horizon+1)
        located=FourCellOrbit(y,work)
        assert located.key==orbit.key
        four_rows.append(dict(source_sha256=sha256(repr(x).encode()).hexdigest(),
                              period=integer_record(orbit.period),mode=orbit.mode,
                              stored_section_states=len(getattr(orbit,'tails',()))))
    for mass in (big,big+1,big+2):
        census=period_census(4,mass)
        assert sum(p*c for p,c in census.items())==comb(mass+3,3)
    return dict(five_cell_rows=rows,four_cell_rows=four_rows,constructor_work=dict(work),
                scope='No binary-mass orbit or mass-sized return table is traversed.')


def main():
    here=Path(__file__).resolve().parent
    result=dict(four=four_cells(),macros=five_cell_macros(),five=five_cell_cycles(),binary=binary_controls())
    sources=('four_cell_dynamics.py','quadratic_five_cell.py','boundary_rotation_audit.py',
             'test_four_cell_dynamics.py','test_quadratic_five_cell.py',
             'binary_mass_retiming.py','rotation_chamber.py','mass_shell_reflections.py',
             'snaperz.py','test_rotation_chamber.py')
    result['source_sha256']={name:sha256((here/name).read_bytes()).hexdigest() for name in sources}
    path=here/'results'/'boundary-rotation.json'
    path.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(dict(output=str(path),four=result['four']['checks'],
                          macros=result['macros']['checks'],five=result['five']['checks'],
                          binary_gates=result['binary']['constructor_work']['local_gates'],
                          binary_clock_queries=result['binary']['constructor_work']['clock_queries'])))


if __name__=='__main__':
    main()
