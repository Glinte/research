"""Scalar checks of the insertion identity and finite capacity certificate."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from bounded_three import _chi
from cubic_boolean_invariants import second_color
from delay_cell_families import (CAPACITY_RECEIVER, DelayFamily,
                                capacity_family, delay_value, input_flux, normalize_value)
from scalar_counter import _advance
from sector_cap_five_witnesses import HEAD
from short_cycle_count import transfer_graph


def scalar_step(state, work, prefix):
    _advance(state)
    work[prefix+'_sweeps'] += 1
    work[prefix+'_gates'] += len(state)-1


def local_identity():
    work = Counter()
    for amplitude in range(1, 101):
        for phase in range(amplitude+2):
            right = delay_value(amplitude, phase-1)
            state = [delay_value(amplitude, phase)+input_flux(amplitude, phase), right]
            scalar_step(state, work, 'local')
            assert state[0] == delay_value(amplitude, phase+1)
            assert state[1]-right == input_flux(amplitude, phase-1)
            prefix = (amplitude+2-phase, 0 if phase == 0 else amplitude+1,
                      delay_value(amplitude, phase))
            assert _chi(*prefix) == 1
            work['leading_color_checks'] += 1
    return dict(amplitudes=[1, 100], work=dict(work))


def family_audit():
    construction, work = {}, Counter()
    family = capacity_family(work=construction)
    # Independent receiver replay, followed by direct initial-state
    # assembly from the period-nine spatial pattern.
    receiver, source = [], list(CAPACITY_RECEIVER)
    for phase in range(9):
        receiver.append(tuple(source))
        source[0] += (-7 if phase == 0 else int(phase <= 7))
        scalar_step(source, work, 'receiver_reference')
    assert tuple(source) == CAPACITY_RECEIVER
    pattern = (7,)+(8,)*7+(0,)
    rows, counter_orbit = [], None
    for cells in range(129):
        root = (9, 0)+tuple(pattern[j % 9] for j in range(cells))+receiver[-cells % 9]
        assert family.state(cells) == root
        state, orbit = list(root), []
        for time in range(9):
            orbit.append(tuple(state))
            assert tuple(state) == family.state(cells, time)
            assert sum(state) == 22+7*cells and state[-1] == 0
            scalar_step(state, work, 'source_reference')
        assert tuple(state) == root and len(set(orbit)) == 9
        rows.append(dict(width=len(root), mass=sum(root), period=9))
        if cells == 3:
            counter_orbit = orbit
    assert sum(counter_orbit[0]) == 43 and len(counter_orbit[0]) == 13

    cells, time = 10**100+7, 10**150+11
    small_cells = cells % 9+9
    small_root = (9, 0)+tuple(pattern[j % 9] for j in range(small_cells))+receiver[-small_cells % 9]
    small = list(small_root)
    for _ in range(time % 9):
        scalar_step(small, work, 'large_query_reference')
    queries = []
    for position in (0, 1, 2, cells//2, cells+1, cells+2, cells+9):
        reduced = (position if position < 2 else
                   2+(position-2) % 9 if position < cells+2 else
                   2+small_cells+(position-cells-2))
        value = family.coordinate(cells, time, position)
        assert value == small[reduced]
        queries.append(dict(position=position, value=value))
    assert family.terminal_visits(cells, time, 10**200) == 0
    return dict(receiver=receiver, controls=rows, counterexample_orbit=counter_orbit,
                compact_control=dict(inserted_cells=cells, time=time,
                                     width=family.width(cells), mass=family.mass(cells),
                                     primitive_period=9, queries=queries),
                construction_work=construction, reference_work=dict(work))


def normalization_audit():
    work = Counter()
    for amplitude in range(1, 21):
        for idle in range(1, 21):
            period, dense = amplitude+idle+1, amplitude+idle-1
            for phase in range(period):
                incoming = -amplitude if phase == 0 else int(phase <= amplitude)
                right = delay_value(dense, phase-1)
                source = [normalize_value(amplitude, idle, phase)+incoming, right]
                scalar_step(source, work, 'normalizer')
                assert source[0] == normalize_value(amplitude, idle, phase+1)
                assert source[1]-right == input_flux(dense, phase-1)
    prefixes = [head+(normalize_value(2, 3, phase-4),) for phase, head in enumerate(HEAD)]
    assert all(second_color(prefix) == 1 for prefix in prefixes)
    return dict(amplitudes=[1, 20], idle_lengths=[1, 20],
                six_step_head_prefixes=prefixes, all_prefixes_have_eta=1, work=dict(work))


def observation_audit():
    construction, work, rows = Counter(), Counter(), []
    for amplitude in range(1, 13):
        charge = {}
        family = DelayFamily.compile(amplitude, (amplitude,), work=charge)
        construction.update(charge)
        for cells in range(8):
            source, observed = list(family.state(cells)), []
            for _ in range(family.period):
                observed.append(int(source[-1] == 1))
                scalar_step(source, work, 'observation_reference')
            assert tuple(source) == family.state(cells)
            start, duration = 10**80+3, 10**100+7
            laps, tail = divmod(duration, family.period)
            expected = laps*sum(observed)+sum(observed[(start+j) % family.period] for j in range(tail))
            actual = family.terminal_visits(cells, start, duration)
            assert actual == expected
            rows.append(dict(amplitude=amplitude, inserted_cells=cells,
                             visits_per_period=sum(observed), large_count=actual))
    return dict(controls=rows, construction_work=dict(construction), reference_work=dict(work))


def discovery_reproduction():
    # Reuse the established graph exactly; this is a finite discovery
    # reproduction, not part of the supplied-receiver constructor.
    rows, accepting, _ = transfer_graph(9)
    current, work = {0: (0, ())}, Counter()
    for _ in range(12):
        following = {}
        for source, (mass, word) in current.items():
            for target, increment, _ in rows[source]:
                work['maximum_relaxations'] += 1
                value = mass+increment+1
                if target not in following or value > following[target][0]:
                    following[target] = value, word+(increment+1,)
        current = following
    mass, prefix = max(current[j] for j in accepting if j in current)
    root = prefix+(0,)
    assert mass == sum(root) == 43 and len(root) == 13
    state = list(root)
    for _ in range(9):
        assert state[-1] == 0
        scalar_step(state, work, 'witness_reference')
    assert tuple(state) == root
    return dict(period_divisor=9, width=13, maximum_mass_at_this_period=mass,
                witness=root, frontiers=len(rows), edges=sum(map(len, rows)),
                work=dict(work),
                accounting='Graph size and maximum-relaxation work are reported. Failed temporal walks during the existing graph generator are not instrumented; no search-runtime bound is inferred from these counters.')


def main():
    here = Path(__file__).parent
    sources = ('delay_cell_families.py', 'delay_cell_audit.py',
               'test_delay_cell_families.py', 'delay-cell-families.md',
               'scalar_counter.py', 'short_cycle_count.py', 'snaperz.py',
               'bounded_three.py', 'cubic_boolean_invariants.py', 'sector_cap_five_witnesses.py')
    result = dict(scope='Exact delay-cell insertion and a finite counterexample to square silent capacity; complete constructed cycles are noncanonical',
                  local_identity=local_identity(), pulse_normalization=normalization_audit(), family=family_audit(),
                  terminal_observations=observation_audit(),
                  discovery_reproduction=discovery_reproduction(),
                  discovery='Prior exploratory maximum-weight transfers at periods one through eleven, unsuccessful extrapolated tail templates, and a canonical leading-prefix scan at widths 16,20,30,35,39,50 informed the result. That scan found no matches; the color proof supersedes it. These exploratory costs are excluded from the fresh checks.',
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    (here/'results'/'delay-cell-families.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(local=result['local_identity'],
                         family_controls=len(result['family']['controls']),
                         construction_work=result['family']['construction_work'],
                         reference_work=result['family']['reference_work'],
                         observation_controls=len(result['terminal_observations']['controls']),
                         discovery=result['discovery_reproduction']), indent=2))


if __name__ == '__main__':
    main()
