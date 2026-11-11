"""Independent finite checks of the sharp terminal barrier and lift bound."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from contact_lattice import ContactLattice, contact_row
from contact_observer import primitive_period
from contact_lattice_audit import pack_state
from ordinary_payload_extensions import compatible_extensions
from particle_pump_audit import scalar_orbit
from period21_normal_form import catalogue
from scalar_counter import _advance
from snaperz import states
from terminal_three_barrier import (THREE_WORDS, erodible_extension_chain, matching_length,
                                    sharp_witnesses, terminal_prefix)


def erasure_core(source, work):
    current, seen = list(source), set()
    for elapsed in range(1000000):
        key = tuple(current)
        if not current or key in seen:
            return len(current), elapsed
        seen.add(key)
        work['erasure_sweeps'] += 1
        work['erasure_gates'] += len(current) - 1
        _advance(current)
        if current[-1]:
            assert current[-1] == 1
            current.pop()
    raise RuntimeError('erasure reference cap')


def audit():
    work, extension_work, complete = Counter(), Counter(), []
    for n in range(1, 11):
        seen, counts = set(), Counter()
        for source in states(n):
            code = pack_state(source)
            work['enumerated_states'] += 1
            if code in seen:
                continue
            orbit = scalar_orbit(source, work)
            rows = [contact_row(state) for state in orbit]
            contacts = 0
            for row in rows:
                contacts |= row
            core, _ = erasure_core(source, work)
            assert (core == 0) == (contacts == (1 << n) - 1)
            bits = tuple(state[-1] for state in orbit)
            terminal_period = primitive_period(bits, work)
            assert terminal_period != 3
            if terminal_period == 1:
                assert core == n - bits[0]
                counts['constant_terminal_cycles'] += 1
            if terminal_period == 2:
                assert core == n - 2
                counts['alternating_terminal_cycles'] += 1
            for t, state in enumerate(orbit):
                seen.add(pack_state(state))
                old, new = rows[t - 1], rows[t]
                for k in range(1, n):
                    before, after = (old >> (k - 1)) & 1, (new >> (k - 1)) & 1
                    left = 1 if k == 1 else (new >> (k - 2)) & 1
                    if before or after or k == n - 1:
                        assert left == before ^ after
                    work['local_contact_checks'] += 1
                window = tuple(bits[(t + s) % len(bits)] for s in range(n + 2))
                for word in THREE_WORDS:
                    length = matching_length(window, word)
                    assert length <= n + 1
                    work['pattern_comparisons'] += min(length + 1, len(window))
            profile = compatible_extensions(orbit, extension_work)
            if profile['profile']['persistent']:
                assert profile['gap'] >= 1 and all(bit == 0 for bit in bits)
                counts['silent_persistent_cycles'] += 1
            if core == 0:
                chain = erodible_extension_chain(orbit, extension_work)
                assert len(chain) <= 2
                counts['erodible_cycles'] += 1
                counts['erodible_depth_' + str(len(chain))] += 1
                for child in chain:
                    child_core, _ = erasure_core(child[0], work)
                    assert child_core == 0
            counts['cycles'] += 1
        counts['states'] = len(seen)
        complete.append(dict(width=n, **counts))

    construction, transient_work, witnesses, erasure_clocks = Counter(), Counter(), [], []
    for n, source in enumerate(sharp_witnesses(200, construction), 1):
        bits = terminal_prefix(source, n + 2, transient_work)
        pattern = tuple(int((t + n) % 3 != 0) for t in range(3))
        assert matching_length(bits, pattern) == n + 1
        if n >= 4 and n % 3 == 1:
            assert source[-3:] == (0, 0, 1)
        elif n >= 5 and n % 3 == 2:
            assert source[-3:] == (0, 1, 1)
        elif n % 3 == 0:
            assert source[-3:] == (2, 1, 0)
        if n <= 50:
            core, elapsed = erasure_core(source, work)
            assert core == 0
            erasure_clocks.append(elapsed)
        else:
            elapsed = None
        if n <= 14 or n in (23, 47, 50, 100, 200):
            witnesses.append(dict(width=n, source=source, pattern=pattern,
                                  matching_observations=n + 1, first_failure_time=n + 1,
                                  erasure_reference_clock=elapsed))

    # The original append-one transport probe: all 42 children lose torsion.
    cat, append_controls, append_work = catalogue(), [], Counter()
    for family in (1, 90):
        for phase in range(21):
            source = cat.materialize(cat.point('pump', family, 0, phase)) + (1,)
            current, lattice = list(source), ContactLattice(18)
            for time in range(10000):
                lattice.add(contact_row(current))
                append_work['contact_coordinates'] += 18
                if lattice.is_full_integer_lattice:
                    append_controls.append(dict(family=family, phase=phase,
                                                sweeps_to_integer_basis=time))
                    break
                _advance(current)
                append_work['sweeps'] += 1
                append_work['gates'] += 17
            else:
                raise RuntimeError('append-one lattice certificate cap')
    return dict(status='verified', complete_domains=complete,
                independent_work=dict(work), extension_work=dict(extension_work),
                witness_construction_work=dict(construction), transient_work=dict(transient_work),
                sharp_witness_checks=200, literal_erasure_checks_of_witnesses=50,
                witness_erasure_clocks_through_width_50=erasure_clocks,
                witnesses=witnesses, append_one_controls=append_controls, append_work=dict(append_work),
                limitations=['terminal observations include the starting state',
                             'only projected-ordinary-history-preserving extensions have depth at most two',
                             'sharp witnesses prove erodibility by closure; large full periods are not computed',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    sources = ('terminal_three_barrier.py', 'terminal_three_audit.py', 'test_terminal_three_barrier.py',
               'ordinary_payload_extensions.py', 'payload_surgery.py', 'contact_observer.py',
               'contact_lattice.py', 'contact_lattice_audit.py', 'particle_pump_audit.py',
               'scalar_counter.py', 'snaperz.py', 'arithmetic_return_family.py',
               'period21_normal_form.py', 'particle_pump_completion.py',
               'results/period21-normal-form-certificate.json')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    (here / 'results/terminal-three-barrier.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in
                     ('status', 'complete_domains', 'independent_work', 'witness_construction_work', 'append_work')}))
