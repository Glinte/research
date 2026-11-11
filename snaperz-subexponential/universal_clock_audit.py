"""Independent ordinary-cycle checks of the universal clock witnesses."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from packet_return_counter import count_packet_cycle
from snaperz import sweep
from universal_clock import embed_permutation, modulus_witness
from wave_suffix_return import PacketState


def audit_cycle(witness, checks, digest):
    source = state = witness.materialize()
    assert len(source) == witness.width and sum(source) == witness.width
    height = 0
    for value in source:
        height += value - 1
        assert height >= 0
    assert witness.period % witness.modulus == 0
    maximum = 0
    for time in range(witness.period):
        assert time == 0 or state != source
        maximum = max(maximum, max(state, default=0))
        assert maximum <= 5 and not (state and state[-1])
        digest.update(repr(state).encode())
        state = sweep(state)
        checks['reference_sweeps'] += 1
        checks['reference_gates'] += max(0, witness.width - 1)
    assert state == source
    checks['cycles'] += 1
    checks['materialized_cells'] += witness.width
    checks['maximum_occupancy'] = max(checks['maximum_occupancy'], maximum)
    return dict(modulus=witness.modulus, width=witness.width,
                period=witness.period, maximum_occupancy=maximum)


def main():
    checks, digest = Counter(), sha256()
    moduli = []
    for modulus in range(1, 257):
        witness = modulus_witness(modulus)
        assert witness.width <= 4 * modulus
        moduli.append(audit_cycle(witness, checks, digest))
    three_powers = []
    for exponent in range(3, 8):
        witness = modulus_witness(3 ** exponent)
        assert witness.period == 3 ** exponent
        three_powers.append(audit_cycle(witness, checks, digest))
    permutations = []
    for lengths in ((2, 3, 4, 5), (7, 27), (9, 9), (16, 25, 27)):
        witness = embed_permutation(lengths)
        assert witness.width <= 4 * sum(lengths)
        permutations.append(dict(cycle_lengths=lengths,
                                 **audit_cycle(witness, checks, digest)))
    large = []
    for exponent, other in ((10, 1), (100, 2 ** 1001 + 1),
                            (1000, 2 ** 3000 - 1)):
        modulus = 3 ** exponent * other
        witness = modulus_witness(modulus)
        assert witness.width <= 4 * modulus and witness.period % modulus == 0
        packet = next(block for block in witness.blocks if block.kind == 'packet')
        result = count_packet_cycle(PacketState(packet.size, 1, (1, 0)))
        assert result['status'] == 'complete'
        assert result['period'] == packet.period
        assert result['terminal_visits'] == 0 and result['returns'] == 2
        assert result['source_sweeps'] == 0 and result['tail_work']['sweeps'] <= 7
        large.append(dict(modulus_bits=modulus.bit_length(),
                          physical_width_bits=witness.width.bit_length(),
                          period_bits=witness.period.bit_length(),
                          blocks=len(witness.blocks), source_cells_materialized=0,
                          packet_reference_work=result['tail_work']))
    sources = ('universal_clock.py', 'universal_clock_audit.py',
               'test_universal_clock.py', 'bounded_four_wave.py',
               'bounded_three.py', 'wave_suffix_return.py',
               'packet_return_counter.py', 'snaperz.py')
    hashes = {name: sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
              for name in sources}
    report = dict(scope='finite cyclic factors; not canonical periods',
                  construction_source_sweeps=0, checks=dict(checks),
                  moduli=moduli, exact_three_powers=three_powers,
                  permutations=permutations, binary_controls=large,
                  trajectory_sha256=digest.hexdigest(), source_sha256=hashes)
    destination = Path(__file__).with_name('results') / 'universal-odometer.json'
    destination.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(checks=report['checks'], binary_controls=large,
                          source_hashes=len(hashes), result=str(destination))))


if __name__ == '__main__':
    main()
