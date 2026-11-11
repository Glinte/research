"""Independently replay every channel branch across boundary/residue controls."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_cell_channel import enter_channel, first_return_channel, in_target_section
from seven_channel_certificate import verify_certificate


def audit():
    certificate = verify_certificate()
    work, cases = Counter(), Counter()

    def check(kind, source, steps, target, clock, visits):
        state, elapsed, count, returns = source, 0, 0, 0
        while returns < steps:
            require(in_target_section(state) == (kind == 'entry' and elapsed == 0),
                    'branch interior section membership')
            count += state[-1] == 1
            state = reference_sweep(state, work)
            elapsed += 1
            returns += state[0] == 1
            require(elapsed < 10000, 'bounded reference replay cap')
        require((state, elapsed, count) == (target, clock, visits),
                'literal branch endpoint/clock/readout')
        require(in_target_section(state) == (kind == 'exit'), 'branch endpoint section')
        cases[kind] += 1

    for b in range(6, 13):
        for d in range(4, 21):
            if b + d < 22:
                continue
            for a in (14, 19, 24):
                for c in (7, 8, 13):
                    source = (1, 1, b, 3, d, a, c)
                    check('normal', source, 8, (1, 1, b - 4, 3, d + 4, a, c),
                          sum(source) + 12, 5)
    for d in range(20, 29):
        for a in (19, 20, 23, 27):
            for c in (7, 8, 13):
                source = (1, 1, 2, 3, d, a, c)
                check('wrap', source, 10, (1, 1, d - 2, 3, 4, a - 5, c + 5),
                      sum(source) + 17, 5)
        for a in range(14, 19):
            for c in (7, 8, 13):
                source = (1, 1, 2, 3, d, a, c)
                check('exit', source, 8, (1, 1, c + 10, d, 3, 4, a - 12),
                      d + a + 11, 4)
        for a in range(19, 29):
            source = (1, 2, 0, 2, d, a, 4)
            check('entry', source, 9, (1, 1, d - 2, 3, 4, a - 5, 7),
                  sum(source) + 15, 5)

    r = 2**1000 + 7
    entrance, returned = enter_channel(r, 5 * r + 14, 7), first_return_channel(r, 5 * r + 14)
    require(entrance['elapsed'] == 9 * r**3 + 40 * r**2 + 9 * r + 25, 'binary entrance formula')
    require(returned['elapsed'] == 9 * r**3 + 35 * r**2 + 9 * r + 23, 'binary return formula')
    require(returned['terminal_visits'] == 5 * r**2 + 4, 'binary return observation')
    require(returned['endpoint'] == (1, 1, 5 * r + 12, 4 * r, 3, 4, 2), 'binary return endpoint')

    files = ('seven_cell_channel.py', 'seven_channel_certificate.py', 'seven_channel_audit.py',
             'test_seven_cell_channel.py', 'six_return_certificate.py', 'five_cell_certificate.py',
             'five_cell_audit.py', 'four_cell_dynamics.py', 'binary_mass_retiming.py')
    base = Path(__file__).resolve().parent
    return dict(certificate=certificate, literal_branch_cases=dict(cases),
                literal_reference_work=dict(work),
                binary_control=dict(parameter_bits=r.bit_length(), entrance=entrance,
                                    first_return=returned,
                                    limitation='Binary answers use the proved identities, not huge literal replay.'),
                source_sha256={f: hashlib.sha256((base / f).read_bytes()).hexdigest() for f in files})


if __name__ == '__main__':
    report = audit()
    path = Path('results/seven-cell-nested-channel.json')
    path.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(cases=report['literal_branch_cases'],
                          reference_work=report['literal_reference_work'], output=str(path)), indent=2))
