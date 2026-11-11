"""Independent scalar validation of the terminal-cap bound and evaluator.

The silent census examines the complete factorial box, over all masses.
The separate weak-composition audit includes states outside that box.
Exploratory searches are not included in these fresh work totals.
"""

from array import array
from collections import Counter
from itertools import product
from math import factorial
from pathlib import Path
import hashlib
import json

from scalar_counter import _advance
from sector_cap_five_witnesses import ROOTS
from terminal_cap_blocks import Evaluator, WordProgram


def compositions(mass, width):
    if width == 1:
        yield (mass,)
    else:
        for head in range(mass+1):
            for tail in compositions(mass-head, width-1):
                yield (head,)+tail


def scalar_step(state, work, prefix='reference'):
    _advance(state)
    work[prefix+'_sweeps'] += 1
    work[prefix+'_gates'] += len(state)-1


def silent_census(width):
    size = factorial(width)
    weights = [factorial(width-1-i) for i in range(width)]
    limits = [range(width-i) for i in range(width)]
    successors = array('i', [-1])*size
    indegree, colors, work = bytearray(size), bytearray(size), Counter()
    for rank, root in enumerate(product(*limits)):
        state = list(root)
        scalar_step(state, work, 'candidate')
        work['box_coordinate_checks'] += width
        assert all(a < width-i for i, a in enumerate(state[:-1]))
        if state[-1] == 0:
            target = sum(a*b for a, b in zip(state, weights))
            work['rank_terms'] += width
            assert indegree[target] == 0, 'restricted sweep must be injective'
            indegree[target] = 1
            successors[rank] = target

    def decode(rank):
        state = []
        for weight in weights:
            a, rank = divmod(rank, weight)
            state.append(a)
        return tuple(state)

    cycles, phases = Counter(), Counter()
    maximum_mass = maximum_period = -1
    mass_witness = period_witness = None
    for root in range(size):
        if colors[root]:
            continue
        trail, current = [], root
        while current >= 0 and colors[current] == 0:
            trail.append(current)
            colors[current] = 1
            current = successors[current]
            work['graph_steps'] += 1
        if current >= 0 and colors[current] == 1:
            assert current == root, 'a partial injection cannot enter a different cycle'
            state, period = decode(root), len(trail)
            mass = sum(state)
            cycles[mass] += 1
            phases[period] += period
            if mass > maximum_mass:
                maximum_mass, mass_witness = mass, dict(root=state, period=period)
            if period > maximum_period:
                maximum_period, period_witness = period, dict(root=state, mass=mass)
        for rank in trail:
            colors[rank] = 2
    assert work['graph_steps'] == size
    return dict(width=width, box_size=size, cycles=sum(cycles.values()),
                cyclic_states=sum(phases.values()), maximum_mass=maximum_mass,
                maximum_period=maximum_period, mass_witness=mass_witness,
                period_witness=period_witness, cycles_by_mass=dict(sorted(cycles.items())),
                cyclic_states_by_period=dict(sorted(phases.items())), work=dict(work))


def all_mass_audit(width, largest_mass=12):
    work, cycles, phases, rejected = Counter(), 0, 0, 0
    construction = Counter()
    program = WordProgram()
    node = program.letter(0)
    for mass in range(largest_mass+1):
        remaining = set(compositions(mass, width))
        while remaining:
            root = next(iter(remaining))
            state, orbit = list(root), []
            while not orbit or tuple(state) != root:
                current = tuple(state)
                remaining.remove(current)
                orbit.append(current)
                scalar_step(state, work)
            maxima = tuple(map(max, zip(*orbit)))
            assert all(a <= b+1 for a, b in zip(maxima, maxima[1:]))
            assert mass <= width*maxima[-1]+width*(width-1)//2
            if width >= 2:
                assert mass <= 1+(width-1)*maxima[-1]+(width-1)*(width-2)//2
            work['maximum_coordinate_checks'] += width
            evaluator = Evaluator(program, width, maxima[-1])
            found = evaluator.recurrent(node, root)
            assert found is not None and found.joint_period == len(orbit)
            assert found.reward_prefix[-1] == sum(x[-1] for x in orbit)
            construction.update(evaluator.work)
            if maxima[-1]:
                evaluator = Evaluator(program, width, maxima[-1]-1)
                assert evaluator.recurrent(node, root) is None
                construction.update(evaluator.work)
                rejected += 1
            phases += len(orbit)
            cycles += 1
    return dict(width=width, masses=[0, largest_mass], ordinary_states=phases,
                ordinary_cycles=cycles, exact_cap_acceptances=cycles,
                one_lower_cap_rejections=rejected, reference_work=dict(work),
                construction_work=dict(construction))


def module_audit():
    work, source, orbit = Counter(), list(ROOTS[18]), []
    for _ in range(18):
        orbit.append(tuple(source))
        scalar_step(source, work, 'native')
    assert tuple(source) == ROOTS[18] and len(set(orbit)) == 18
    orbit = orbit[5:]+orbit[:5]
    root = orbit[0][3:15]
    word = (1, 1, 0, 0, 0, -2)
    state, outgoing = list(root), []
    for time in range(18):
        assert tuple(state) == orbit[time][3:15]
        following = orbit[(time+1) % 18]
        assert sum(orbit[time][:3])-sum(following[:3]) == word[time % 6]
        assert all(a == 0 for a in orbit[time][15:])
        incoming, previous = word[time % 6], sum(state[:10])
        if incoming < 0:
            assert state[0] == -incoming
        state[0] += incoming
        scalar_step(state, work, 'driven')
        flux = incoming+previous-sum(state[:10])
        if flux:
            outgoing.append([time, flux])
        assert state[-1] <= 1
    assert tuple(state) == root and outgoing == [[10, 1], [11, 1], [15, -2]]

    program = WordProgram()
    node = program.word(word)
    evaluator = Evaluator(program, len(root), 1)
    cycle = evaluator.recurrent(node, root)
    assert cycle.joint_period == 18 and cycle.reward_prefix[-1] == 2
    duration = 10**100+7
    result = cycle.advance(duration)
    laps, phase = divmod(duration, 18)
    assert result['endpoint'] == orbit[phase][3:15]
    assert result['terminal_sum'] == 2*laps+sum(x[14] for x in orbit[:phase])
    return dict(root=root, width=len(root), mass=sum(root), input=word,
                physical_period=18, terminal_visits=2, outgoing_after_ten=outgoing,
                large_power=result, circuit_nodes=len(program.nodes),
                construction_work=dict(evaluator.work), reference_work=dict(work))


def padding_audit(period):
    root = (0, 4, 0, 0, 1, 3, 3, 5, 0, 0, 0, 0)
    word = (1, 1, 0, 0, 0, -2)+(0,)*(period-6)
    state, work, first_cap_violation = list(root), Counter(), None
    for time in range(1000):
        if state[-1] > 1 and first_cap_violation is None:
            first_cap_violation = time
        incoming = word[time % period]
        if incoming < 0 and state[0] != -incoming:
            break
        state[0] += incoming
        scalar_step(state, work)
    else:
        raise AssertionError('finite padding audit cap expired')
    assert (time, state[0]) == ({12: 29, 18: 131}[period], 4)
    program = WordProgram()
    node = program.word(word)
    evaluator = Evaluator(program, len(root), 1)
    assert evaluator.recurrent(node, root) is None
    return dict(input_period=period, demanded_drain_failure_time=time,
                actual_head=state[0], required_head=2,
                first_terminal_cap_violation=first_cap_violation,
                failure_state=state, reference_work=dict(work),
                construction_work=dict(evaluator.work))


def long_driver_audit():
    idle, program = 10**100, WordProgram()
    node = program.concat(program.letter(1), program.repeat(program.letter(0), idle))
    node = program.concat(node, program.concat(program.letter(-1), program.letter(0)))
    evaluator = Evaluator(program, 1, 1)
    cycle = evaluator.recurrent(node, (0,))
    construction = dict(evaluator.work)
    assert cycle.joint_period == idle+3 and cycle.rewards == (idle+1,)
    controls = []
    for duration in (0, 1, idle, idle+1, idle+2, idle+3, 10**210+17):
        result = cycle.advance(duration)
        laps, phase = divmod(duration, idle+3)
        assert result['endpoint'] == (int(1 <= phase <= idle+1),)
        assert result['terminal_sum'] == laps*(idle+1)+max(0, min(phase-1, idle+1))
        controls.append(result)
    assert construction['leaf_sweeps'] == 4
    assert construction['summary_entries'] == 443
    return dict(idle_length=idle, primitive_flux_period=idle+3,
                physical_period=cycle.joint_period, terminal_visits=cycle.rewards[0],
                circuit_nodes=len(program.nodes), construction_work=construction,
                work_after_queries=dict(evaluator.work), powers=controls,
                independent_reference='Closed one-cell trajectory: 0, then H+1 ones, then 0; no long literal replay.')


def main():
    silent = [silent_census(width) for width in range(1, 10)]
    ordinary = [all_mass_audit(width) for width in range(1, 7)]
    assert all(row['maximum_mass'] == row['width']**2//4 for row in silent)
    here = Path(__file__).parent
    sources = ('terminal_cap_blocks.py', 'terminal_cap_audit.py',
               'test_terminal_cap_blocks.py', 'terminal-cap-maximum.md',
               'scalar_counter.py', 'sector_cap_five_witnesses.py', 'snaperz.py')
    result = dict(scope='Mass-independent terminal-cap theorem and exact supplied-driver evaluation; no canonical boundary constructor',
                  silent_census=silent, all_mass_audit=ordinary, module=module_audit(),
                  padding_controls=[padding_audit(p) for p in (12, 18)],
                  astronomical_driver=long_driver_audit(),
                  discovery='Preliminary cap-box censuses, pulse padding experiments, and rejected maximum-mass templates informed the result. Their search costs are excluded from this fresh validation.',
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    (here/'results'/'terminal-cap-maximum.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(silent_census=[{k: r[k] for k in ('width', 'box_size', 'cycles', 'cyclic_states', 'maximum_mass', 'maximum_period')} for r in silent],
                         ordinary_states=sum(r['ordinary_states'] for r in ordinary),
                         ordinary_cycles=sum(r['ordinary_cycles'] for r in ordinary),
                         module_construction=result['module']['construction_work'],
                         long_driver_construction=result['astronomical_driver']['construction_work']), indent=2))


if __name__ == '__main__':
    main()
