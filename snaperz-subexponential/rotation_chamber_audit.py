"""Literal cycle audit and charged large-binary rotation-chamber controls."""

from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from binary_mass_retiming import retiming_word_fast
from mass_shell_reflections import reversible_cycle_count
from rotation_chamber import RotationChamber, advance, chamber_census, orbit_shift
from snaperz import sweep
from test_rotation_chamber import compositions, section


def integer_record(value):
    raw = value.to_bytes(max(1, (value.bit_length()+7)//8), 'big')
    return dict(bits=value.bit_length(), sha256=sha256(raw).hexdigest())


def chamber_domains():
    work, reflection_work, checks, rows = Counter(), Counter(), Counter(), []
    for r in range(1,9):
        for surplus in range(7):
            seen, periods, preserved = set(), Counter(), 0
            for u in compositions(r, surplus):
                start = section(u)
                checks['section_words'] += 1
                if start in seen:
                    continue
                states, x = [], start
                while not states or x != start:
                    states.append(x)
                    x = sweep(x)
                    checks['reference_sweeps'] += 1
                    checks['reference_gates'] += r
                seen.update(states)
                periods[len(states)] += 1
                preserved += retiming_word_fast(start, reflection_work) in states
                orbit, phase = RotationChamber.locate(start, work)
                assert orbit.period == len(states)
                for t, x in enumerate(states):
                    assert orbit.state_at(phase+t) == x
                    other, index = RotationChamber.locate(x, work)
                    assert other.word == orbit.word and index == (phase+t) % orbit.period
                    if r >= 4:
                        assert max(states[(t+j) % len(states)][-1] for j in range(3)) >= 2
                        checks['three_state_boundary_checks'] += 1
                bits = [int(x[-1] == 1) for x in states]
                assert orbit.terminal_visits_per_period == sum(bits)
                for t in {0, len(states)//2, len(states)-1}:
                    duration = 2*len(states)+r+3
                    expected = sum(bits[(t+j) % len(states)] for j in range(duration))
                    assert orbit.terminal_visits(phase+t, duration) == expected
                    checks['partial_count_queries'] += 1
                checks['located_states'] += len(states)
            mass = surplus+1+(r-1)**2
            census = chamber_census(r+1, mass)
            assert census['states'] == len(seen)
            assert census['period_counts'] == dict(periods)
            assert census['reversible_cycles'] == preserved
            rows.append(dict(width=r+1, mass=mass, **census))
    return dict(rows=rows, checks=dict(checks), constructor_work=dict(work),
                reference_reflection_work=dict(reflection_work))


def full_shells():
    checks, work, reflection_work, rows = Counter(), Counter(), Counter(), []
    for width in range(2,6):
        for mass in range(1,17):
            unseen = set(compositions(width, mass))
            all_states = len(unseen)
            cycles, preserved, chamber_states, chamber_cycles = 0, 0, 0, 0
            lengths = Counter()
            while unseen:
                start = x = min(unseen)
                states = []
                while not states or x != start:
                    states.append(x)
                    x = sweep(x)
                    checks['reference_sweeps'] += 1
                    checks['reference_gates'] += width-1
                unseen.difference_update(states)
                cycles += 1
                preserved += retiming_word_fast(start, reflection_work) in states
                try:
                    orbit, phase = RotationChamber.locate(start, work)
                except ValueError:
                    continue
                assert orbit.period == len(states) and orbit.state_at(phase) == start
                chamber_states += len(states)
                chamber_cycles += 1
                lengths[len(states)] += 1
            census = chamber_census(width, mass)
            assert census['states'] == chamber_states and census['cycles'] == chamber_cycles
            assert census['period_counts'] == dict(lengths)
            assert preserved == reversible_cycle_count(width, mass)
            if width == 3:
                assert cycles == mass//2+3
            checks['cycles'] += cycles
            rows.append(dict(width=width, mass=mass, all_states=all_states,
                             all_cycles=cycles, all_preserved_cycles=preserved,
                             chamber_states=chamber_states, chamber_cycles=chamber_cycles))
    return dict(rows=rows, checks=dict(checks), constructor_work=dict(work),
                reference_reflection_work=dict(reflection_work))


def binary_controls():
    work, rows = Counter(), []
    for r in (8,32,64):
        u = tuple((1 << 1000)+i*i for i in range(r))
        orbit = RotationChamber(u, work)
        assert orbit.section_period == r
        t, duration = 10**1000, 10**1200
        x = orbit.state_at(t)
        result = advance(x, duration, work)
        assert result['endpoint'] == orbit.state_at(t+duration)
        assert orbit_shift(x, result['endpoint'], work) == duration % orbit.period
        # Independently replay a bounded interval from this huge-mass phase.
        z, count = x, 0
        for _ in range(1000):
            count += z[-1] == 1
            z = sweep(z)
        reference = advance(x, 1000, work)
        assert reference['endpoint'] == z and reference['terminal_visits'] == count
        rows.append(dict(width=r+1, mass=integer_record(orbit.mass),
                         period=integer_record(orbit.period), duration=integer_record(duration),
                         terminal_visits=integer_record(result['terminal_visits']),
                         section_records=orbit.section_period,
                         endpoint_sha256=sha256(repr(result['endpoint']).encode()).hexdigest(),
                         reference_sweeps=1000, reference_gates=1000*r))
    density_rows = []
    for width in (4,8,16,32):
        for mass in (width*width, 10*width*width, 1000*width*width, 10**100):
            census = chamber_census(width, mass)
            all_states = comb(mass+width-1, width-1)
            common_period = mass+2*width-4
            common_states = common_period*census['period_counts'].get(common_period, 0)
            density_rows.append(dict(width=width, mass=mass,
                                     all_states=integer_record(all_states),
                                     chamber_states=integer_record(census['states']),
                                     chamber_cycles=integer_record(census['cycles']),
                                     chamber_fraction=census['states']/all_states,
                                     common_period_state_fraction=common_states/all_states))
    return dict(orbit_rows=rows, constructor_work=dict(work), density_rows=density_rows,
                scope='Fixed width, large mass; canonical widths >=4 are outside this chamber.')


def main():
    here = Path(__file__).resolve().parent
    result = dict(chambers=chamber_domains(), full_shells=full_shells(), binary=binary_controls())
    sources = ('rotation_chamber.py', 'rotation_chamber_audit.py', 'test_rotation_chamber.py',
               'binary_mass_retiming.py', 'mass_shell_reflections.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((here/name).read_bytes()).hexdigest() for name in sources}
    path = here/'results'/'rotation-chamber.json'
    path.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps(dict(output=str(path), chambers=result['chambers']['checks'],
                          full_shells=result['full_shells']['checks'],
                          binary_work=result['binary']['constructor_work'])))


if __name__ == '__main__':
    main()
