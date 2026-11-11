"""Audit the contact conjecture, separating complete cycles from samples."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from arithmetic_return_family import inverse_sweep
from contact_lattice import ContactLattice, contact_row
from scalar_counter import _advance
from snaperz import states


def pack_state(state):
    """Injective fixed-mass/width Dyck-word encoding, used only for `seen`."""
    result = 0
    for value in state:
        result = ((result << value) | ((1 << value) - 1)) << 1
    return result


def classify_by_erasure(source, work):
    """Independent literal G trajectory, with an explicit per-query cap."""
    current = list(source)
    seen = set()
    for elapsed in range(1_000_000):
        if not current:
            return True
        key = tuple(current)
        if key in seen:
            return False
        seen.add(key)
        work['erasure_sweeps'] += 1
        work['erasure_gates'] += max(0, len(current) - 1)
        work['erasure_state_coordinates'] += len(current)
        work['peak_erasure_stored_states'] = max(
            work['peak_erasure_stored_states'], len(seen))
        _advance(current)
        if current[-1]:
            assert current[-1] == 1
            current.pop()
    raise RuntimeError('independent erasure reference exhausted its cap')


def complete_domains(max_width=14):
    rows = []
    work = Counter()
    lattice_work = Counter()
    for width in range(1, max_width + 1):
        seen = set()
        counts = Counter()
        for source in states(width):
            work['enumerated_states'] += 1
            work['packed_coordinates'] += width
            if pack_state(source) in seen:
                continue
            counts['cycles'] += 1
            current = list(source)
            lattice = ContactLattice(width)
            contacts = 0
            minima = width
            selected = {}
            previous_b = None
            first_b = None
            for phase in range(1_000_000):
                if phase and tuple(current) == source:
                    break
                code = pack_state(current)
                work['packed_coordinates'] += width
                assert code not in seen
                seen.add(code)
                row = contact_row(current)
                work['contact_scan_coordinates'] += width
                contacts |= row
                b = (row & ((1 << (width - 1)) - 1)).bit_length()
                minima = min(minima, b)
                selected.setdefault(b, (phase, row))
                if previous_b is not None:
                    assert b >= previous_b - 1
                else:
                    first_b = b
                previous_b = b
                lattice.add(row)
                work['ordinary_sweeps'] += 1
                work['ordinary_gates'] += width - 1
                _advance(current)
            else:
                raise RuntimeError('complete-domain cycle cap exhausted')
            period = phase
            assert first_b >= previous_b - 1
            counts['maximum_period'] = max(counts['maximum_period'], period)
            erodible = classify_by_erasure(source, work)
            assert erodible == (contacts == (1 << width) - 1)
            assert lattice.is_full_integer_lattice == erodible, (
                'contact-conjecture counterexample', source, period,
                lattice.summary())
            if erodible:
                counts['erodible_cycles'] += 1
                counts['erodible_states'] += period
                counts['maximum_erodible_period'] = max(
                    counts['maximum_erodible_period'], period)
                assert period >= width
                if minima == 0:
                    counts['prime_erodible_cycles'] += 1
                    assert len(selected) == width
                    for j, (_, mask) in selected.items():
                        assert (mask & ((1 << (width - 1)) - 1)).bit_length() == j
                else:
                    counts['nonprime_erodible_cycles'] += 1
                    counts['nonprime_erodible_states'] += period
            else:
                assert lattice.rank < width
            for key, value in lattice.work.items():
                if key == 'peak_integer_bits':
                    lattice_work[key] = max(lattice_work[key], value)
                else:
                    lattice_work[key] += value
        counts['states'] = len(seen)
        work['peak_stored_cycle_states'] = max(
            work['peak_stored_cycle_states'], len(seen))
        rows.append({'width': width, **dict(counts)})
        print('Complete contact domain', width, dict(counts), flush=True)
    return {'max_width': max_width, 'rows': rows,
            'work': dict(work), 'lattice_work': dict(lattice_work)}


def enlarged_erodible_samples():
    """Known erodible extensions; certify a basis or report an exact cap.

    Appending terminal ones and inverse sweeps preserve erodibility.
    A sampled basis proves the whole orbit's lattice is Z^n without
    determining that orbit's period or its entire contact history.
    """
    random = Random(20261109)
    rows = []
    work = Counter()
    seed = (1, 1, 2, 0, 1)
    for rounds in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32):
        for sample in range(6):
            bits = [random.randrange(2) for _ in range(rounds)]
            source = seed
            for bit in bits:
                source += (1, 1)
                work['constructed_coordinates'] += len(source)
                if bit:
                    source = inverse_sweep(source)
                    work['inverse_sweeps'] += 1
                    work['inverse_gates'] += len(source) - 1
            lattice = ContactLattice(len(source))
            current = list(source)
            smallest_b = len(source)
            closed_period = None
            status = 'sweep_cap'
            for phase in range(5001):
                if phase and tuple(current) == source:
                    closed_period = phase
                    status = 'closed_cycle'
                    break
                mask = contact_row(current)
                work['contact_scan_coordinates'] += len(source)
                smallest_b = min(smallest_b,
                    (mask & ((1 << (len(source) - 1)) - 1)).bit_length())
                lattice.add(mask)
                if lattice.is_full_integer_lattice:
                    status = 'basis_certified'
                    break
                if phase == 5000:
                    break
                work['sample_sweeps'] += 1
                work['sample_gates'] += len(source) - 1
                _advance(current)
            if closed_period is not None:
                assert lattice.is_full_integer_lattice, (
                    'contact-conjecture counterexample', source, closed_period,
                    lattice.summary())
            rows.append({'rounds': rounds, 'sample': sample,
                         'bits': bits, 'source': source, 'width': len(source),
                         'status': status, 'literal_sweeps': phase,
                         'closed_period': closed_period,
                         'smallest_observed_proper_contact_maximum': smallest_b,
                         'lattice': lattice.summary()})
        print('Enlarged width', len(source),
              dict(Counter(row['status'] for row in rows[-6:])), flush=True)
    print('Enlarged samples', dict(Counter(row['status'] for row in rows)),
          flush=True)
    return {'seed': seed, 'sweep_cap': 5000, 'rows': rows, 'work': dict(work)}


def audit(max_width=14, output=None):
    here = Path(__file__).resolve().parent
    names = ('contact_lattice.py', 'contact_lattice_audit.py',
             'test_contact_lattice.py', 'scalar_counter.py', 'snaperz.py',
             'arithmetic_return_family.py')
    hashes = {name: sha256((here / name).read_bytes()).hexdigest()
              for name in names}
    result = {'source_hashes': hashes,
              'complete_domains': complete_domains(max_width),
              'status': 'complete_domains_only', 'scope': [
                'The integer spanning theorem is proved for prime erodible cycles.',
                'The all-erodible integer spanning statement remains a conjecture.',
                'Complete domains include paid cycle discovery and literal erasure checks.',
                'A sampled full basis certifies the entire orbit lattice, not its period.',
                'Capped samples are inconclusive, not counterexamples.',
                'No subexponential counting algorithm follows from these checks.']}
    if output is not None:
        Path(output).write_text(json.dumps(result, indent=2) + '\n')
    result['enlarged_samples'] = enlarged_erodible_samples()
    result['status'] = 'complete'
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--max-width', type=int, default=14)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_width, args.output),
                                          indent=2) + '\n')
