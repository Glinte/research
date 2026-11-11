"""Finite return-map discovery, with explicit replay costs and caps.

This is a charged experiment, not a subexponential counter. The exact
local certificates are checked separately from full orbit discovery.
"""

from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import json

from scalar_counter import _advance
from snaperz import sweep
from oscillator_chain_returns import MACROS, decode, encode, local_return, phase_prefix


def scalar_section(state):
    """Independent recognition using the three explicit five-cell patterns."""
    if state[0] != 3 or state[-1] != 0:
        return None
    patterns = ((2,2,0,1,0),(1,2,2,0,0),(3,0,1,1,0))
    phases = []
    for i in range(0,len(state)-1,5):
        block = list(state[i:i+5])
        if i == 0:
            block[0] -= 1
        try:
            phases.append(patterns.index(tuple(block)))
        except ValueError:
            return None
    differences = [(b-a) % 3 for a,b in zip(phases,phases[1:])]
    if 1 in differences:
        raise AssertionError('scalar reference found a nonbinary phase return')
    return tuple(d//2 for d in differences)


def local_certificates():
    certificates, work = [], Counter()
    for macro in MACROS:
        root = phase_prefix(macro['phases'])
        state, trajectory = root, [root]
        for _ in range(macro['clock']):
            state = sweep(state)
            work['constructor_sweeps'] += 1
            work['constructor_gates'] += len(root)-1
            trajectory.append(state)
        assert state == phase_prefix(macro['next_phases'])
        # The final block's phase is exactly its unforced phase at this time.
        assert macro['next_phases'][-1] == (macro['phases'][-1]+macro['clock']) % 3
        for t,(before,after) in enumerate(zip(trajectory,trajectory[1:]),1):
            independent = list(before)
            _advance(independent)
            work['verifier_sweeps'] += 1
            work['verifier_gates'] += len(root)-1
            assert tuple(independent) == after
            assert after[-1] == 0, 'outgoing gate must be inactive for every suffix'
            # Earlier returns to the whole section would return this prefix.
            recognized = decode(after+(0,))
            assert (recognized is not None) == (t == macro['clock'])
        certificates.append(dict(**macro, trajectory=trajectory))
    return dict(certificates=certificates, work=dict(work))


def complete_level(blocks, max_sweeps=2000000):
    """Discover all binary-coded cycles, stopping on any unsupported outcome."""
    remaining = set(product((0,1),repeat=blocks-1))
    cycles, mapping, work = [], {}, Counter()
    while remaining:
        initial_bits = min(remaining)
        root = encode(initial_bits)
        state, visits, hits = root, 0, []
        for clock in range(max_sweeps):
            work['section_tests'] += 1
            found = decode(state)
            if found is not None:
                _, differences = found
                if 1 in differences:
                    raise AssertionError(('binary section escape',blocks,clock,differences))
                bits = tuple(a//2 for a in differences)
                hits.append((clock,bits,visits))
            visits += state[-1]
            state = sweep(state)
            work['discovery_sweeps'] += 1
            work['discovery_gates'] += len(root)-1
            if state == root:
                period = clock+1
                break
        else:
            raise RuntimeError(('explicit orbit budget exhausted',blocks,initial_bits,max_sweeps))
        edges = []
        for (start,bits,v0),(end,target,v1) in zip(hits,hits[1:]+[(period,initial_bits,visits)]):
            if bits in mapping:
                raise AssertionError('the full permutation cycle repeats a section state')
            edge = dict(source=bits,target=target,clock=end-start,terminal_visits=v1-v0)
            mapping[bits] = edge
            remaining.remove(bits)
            edges.append(edge)
            local = local_return(bits)
            if local is not None:
                assert (local['endpoint'],local['elapsed'],local['terminal_visits']) == (target,end-start,v1-v0)
        # Independently replay every step, stopping at the recorded section clocks.
        scalar = list(root)
        checks = {t:(bits,v) for t,bits,v in hits}
        scalar_visits = 0
        for t in range(period):
            reference_bits = scalar_section(scalar)
            work['reference_section_tests'] += 1
            assert (reference_bits is not None) == (t in checks)
            if t in checks:
                bits,v = checks[t]
                assert reference_bits == bits
                assert tuple(scalar) == encode(bits) and scalar_visits == v
            scalar_visits += scalar[-1]
            _advance(scalar)
            work['reference_sweeps'] += 1
            work['reference_gates'] += len(root)-1
            assert tuple(scalar) != root or t+1 == period
        assert tuple(scalar) == root and scalar_visits == visits
        covered = sum(e['clock'] for e in edges if local_return(e['source']) is not None)
        cycles.append(dict(initial_bits=initial_bits,period=period,section_visits=len(hits),
                           terminal_visits=visits,local_macro_clock=covered,
                           unresolved_clock=period-covered,edges=edges))
    return dict(blocks=blocks,width=5*blocks+1,section_states=len(mapping),
                cycles=cycles,work=dict(work)),mapping


def main():
    result = dict(local=local_certificates(),levels=[])
    previous = None
    for blocks in range(1,8):
        level,mapping = complete_level(blocks)
        if previous is not None:
            assert all(e['target'][:-1] == previous[source[:-1]]['target']
                       for source,e in mapping.items())
            guards = []
            for parent in sorted(previous):
                flip0 = mapping[parent+(0,)]['target'][-1]
                flip1 = mapping[parent+(1,)]['target'][-1] ^ 1
                assert flip0 == flip1
                if flip0:
                    guards.append(parent)
            level['new_bit_flip_guards'] = guards
        level['projection_verified'] = True
        result['levels'].append(level)
        previous = mapping
        print(blocks,[(c['period'],c['section_visits'],c['unresolved_clock']) for c in level['cycles']],flush=True)
    files = ('oscillator_chain_returns.py','oscillator_chain_audit.py',
             'test_oscillator_chain_returns.py','bounded_three.py','snaperz.py','scalar_counter.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/oscillator-chain-returns.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
