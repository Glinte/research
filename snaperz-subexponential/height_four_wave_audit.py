"""Independent gate replay and binary queries for the closed wave collision."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path

from height_three_collision import build_certificate as exit_certificate, first_exit
from height_four_wave import build_certificate, packet_query, primitive_period, query
from packet_return_counter import count_packet_cycle
from wave_suffix_return import PacketState


def inverse_gates(x, work):
    """Independent ordinary inverse; no height rule or phase formula used."""
    out = list(x)
    for i in range(len(out)-2, -1, -1):
        if out[i] != 0:
            if out[i+1] == 0:
                out[i], out[i+1] = 1, out[i]-1
            else:
                out[i] += 1
                out[i+1] -= 1
    work['reference_sweeps'] += 1
    work['reference_gates'] += len(out)-1
    return tuple(out)


def forward_gates(x, work):
    out = list(x)
    for i in range(len(out)-1):
        if out[i] == 1:
            out[i], out[i+1] = out[i+1]+1, 0
        elif out[i] > 1:
            out[i] -= 1
            out[i+1] += 1
    work['forward_bridge_sweeps'] += 1
    work['forward_bridge_gates'] += len(out)-1
    return tuple(out)


def main():
    work, query_work, digest = Counter(), Counter(), sha256()
    certificates = dict(first_exit=exit_certificate(), cycle=build_certificate())
    controls = []
    for k in range(2, 65):
        root = x = query(k, 0).materialize(query_work)
        expected, exit_time, t, marked = primitive_period(k), None, 0, []
        checkpoints = {0, 6*k-6, 6*k-1, 6*k, 9*k-6, 9*k,
                       15*k-12, 15*k-6, expected-3, expected-1}
        while True:
            h = tuple(accumulate(a-1 for a in x))
            work['reference_height_coordinates'] += len(x)
            assert min(h) == 0 and max(h) <= 4 and h[-2:] == (1, 0)
            if max(h) == 4 and exit_time is None:
                exit_time = t
            if h[:3] == (3, 2, 2):
                marked.append(t)
            if k <= 16 or t in checkpoints or t % 97 == 0:
                assert query(k, t).materialize(query_work) == x
                # Three-copy inverse gates independently implement the ring.
                n = len(x)
                ring = inverse_gates(x*3, work)[n:2*n]
                assert ring == query(k, t+1).materialize(query_work)
                work['phase_controls'] += 1
            x = inverse_gates(x, work)
            t += 1
            digest.update(repr(x).encode())
            if x == root:
                break
            assert t <= 2*expected, 'explicit independent replay cap exceeded'
        assert t == expected and exit_time == first_exit(k) and marked == [0]
        controls.append(dict(k=k, width=len(x), primitive_period=t,
                             first_height_four=exit_time, initial_markers=len(marked)))

    bridge, old_tail_work = Counter(), Counter()
    for k in range(2, 65):
        initial = query(k, 0).materialize(query_work)
        packet = PacketState(3*k, 1, (1, 0))
        assert packet_query(3*k, 0).materialize(query_work) == packet.materialize()
        old = count_packet_cycle(packet)
        assert old['status'] == 'complete' and old['returns'] == 2
        assert old['period'] == primitive_period(k) and old['terminal_visits'] == 0
        old_tail_work.update(old['tail_work'])
        bridge['existing_period_controls'] += 1
        for extra in range(min(6, 3*k-4)+1):
            raised = (initial[0]+extra,) + initial[1:] + (0,)*extra
            target = PacketState(3*k, extra+1, (1,)+(0,)*(extra+1))
            assert forward_gates(raised, bridge) == target.materialize()
            bridge['raised_source_controls'] += 1

    binary = []
    for k in (10**20+3, 2**1000+37, 10**1000+19):
        n, p = 3*k+2, primitive_period(k)
        times = (0, 6*k-7, 6*k-6, 6*k-1, 6*k, 9*k-7, 9*k-6,
                 9*k-1, 9*k, 15*k-13, 15*k-12, 15*k-7, 15*k-6,
                 p-4, p-3, p-1, 10**2000+123)
        local = Counter()
        for t in times:
            a, b = query(k, t), query(k, t+1)
            assert a.width == n and query(k, t+p) == a
            for i in (0, 1, 2, n//2, n-6, n-5, n-3, n-2, n-1):
                left, here, right = (a.height(i+j, local) for j in (-1, 0, 1))
                expected = here if left == here+1 else left if here == right+1 else here+1
                assert b.height(i, local) == expected
            assert a.height(n-2, local) == 1 and a.height(n-1, local) == 0
        binary.append(dict(width_bits=n.bit_length(), period_bits=p.bit_length(),
                           time_bits=max(times).bit_length(), local_work=dict(local),
                           source_sweeps=0))

    root = Path(__file__).parent
    names = ('height_three_collision.py', 'height_four_wave.py',
             'height_four_wave_audit.py', 'test_height_four_wave.py',
             'height_two_certificate.py', 'height-three-delayed-exit.md',
             'height-four-wave-cycle.md', 'wave-packet-identification.md',
             'packet_return_counter.py', 'wave_suffix_return.py', 'bounded_three.py')
    report = dict(scope='noncanonical interacting waves; canonical counting remains open',
                  certificates=certificates, controls=controls, reference_work=dict(work),
                  materialized_query_work=dict(query_work), binary_controls=binary,
                  packet_identification=dict(bridge=bridge, old_tail_work=old_tail_work),
                  reference_sha256=digest.hexdigest(),
                  discovery_scope='Prior bounded probes are exploratory, not the local proof. '
                  'They included height-three censuses through width 13, an 18-depth graph '
                  'probe, and single-defect tests through width 50. The work totals here '
                  'cover this reproducible audit, not those earlier exploratory runs.',
                  source_sha256={name: sha256((root/name).read_bytes()).hexdigest()
                                 for name in names})
    path = root/'results/height-four-wave-cycle.json'
    path.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(result=str(path), complete_cycles=len(controls),
                          reference_work=dict(work), binary_controls=len(binary),
                          packet_identification=dict(bridge),
                          source_hashes=len(names))))


if __name__ == '__main__':
    main()
