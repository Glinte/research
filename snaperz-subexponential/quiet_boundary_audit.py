"""Charged scalar checks of bounded-input locality and compressed evaluation.

These are fresh finite controls, not a census used to infer the theorem.
Exploratory pulse searches are not included in these work counters.
"""

from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import json

from scalar_counter import _advance
from snaperz import states
from quiet_boundary import evaluate_quiet, in_domain, input_extrema, is_quiet
from terminal_cap_blocks import WordProgram


def step(state, work):
    _advance(state)
    work['scalar_sweeps'] += 1
    work['scalar_gates'] += len(state)-1


def barrier_audit():
    work, domains, transitions = Counter(), 0, 0
    tails = ((), (0,), (3,), (2,0,3), (0,4,1,0))
    for width in range(1,9):
        for encoded in states(width+1):
            u = encoded[1:]
            assert in_domain(u)
            domains += 1
            for flux in range(-u[0], width-sum(u)+1):
                prefix = list(u)
                prefix[0] += flux
                step(prefix, work)
                assert in_domain(prefix)
                for tail in tails:
                    right = list(tail)
                    if right:
                        step(right, work)
                    whole = list(u+(0,)+tail)
                    whole[0] += flux
                    step(whole, work)
                    assert whole == prefix+[0]+right
                    transitions += 1
    return dict(domain_states=domains, factorizations=transitions, work=dict(work))


def supplied_word_audit():
    alphabet = ((-2,2), (-1,1), (0,None), (0,0), (1,None))
    roots = [q+(0,1,0,0,7) for q in product((0,1),repeat=8)
             if q[0] == 0 and is_quiet(q)]
    construction, reference = Counter(), Counter()
    valid = invalid = words = 0
    for length in range(6):
        for letters in product(alphabet, repeat=length):
            p, node = WordProgram(), 0
            total = low = high = 0
            for flux, required in letters:
                node = p.concat(node,p.letter(flux,required))
                total += flux
                low, high = min(low,total), max(high,total)
            assert input_extrema(p,node) == (low,high)
            words += 1
            for root in roots:
                result = evaluate_quiet(p,node,root,work=construction)
                source = list(root)
                legal, visits = True, 0
                # Compute the barrier independently from its defining count.
                cut = [i for i,a in enumerate(root) if a == 0][high]
                prefix_visits = 0
                for flux, required in letters:
                    reference['input_checks'] += 1
                    if required is not None and source[0] != required:
                        legal = False
                        break
                    visits += int(source[-1] == 1)
                    prefix_visits += source[cut-1] if cut else 0
                    source[0] += flux
                    if source[0] < 0:
                        legal = False
                        break
                    step(source,reference)
                    assert tuple(source[cut:]) == root[cut:]
                if legal:
                    valid += 1
                    assert result is not None
                    assert result.endpoint == tuple(source)
                    assert result.elapsed == length
                    assert result.terminal_visits == visits
                    assert result.prefix_terminal_visits == prefix_visits
                else:
                    invalid += 1
                    assert result is None
    return dict(words=words, backgrounds=len(roots), valid=valid, invalid=invalid,
                construction_work=dict(construction), reference_work=dict(reference))


def large_control():
    p = WordProgram()
    idle, repeats = 10**100, 10**100+1
    pulse = p.concat(p.word((1,1,0,0,-2)),p.repeat(p.letter(0),idle))
    node = p.repeat(pulse,repeats)
    root = (0,0,1,0)+(0,1)*5000
    answer = evaluate_quiet(p,node,root)
    assert answer.endpoint == (0,1,0)+root[3:]
    assert answer.elapsed == (idle+5)*repeats
    assert answer.terminal_visits == answer.elapsed
    assert answer.prefix_terminal_visits == 2*repeats+idle*(repeats//2)
    return dict(width=len(root), prefix_width=answer.cut.width,
                domain_state_bound=answer.cut.domain_states,
                quiet_state_bound=answer.cut.quiet_states,
                grammar_nodes=len(p.nodes), idle=idle, repeats=repeats,
                elapsed=answer.elapsed, terminal_visits=answer.terminal_visits,
                prefix_terminal_visits=answer.prefix_terminal_visits,
                work=answer.work)


def main():
    result = dict(barrier=barrier_audit(), words=supplied_word_audit(),
                  large=large_control())
    files = ('quiet_boundary.py','quiet_boundary_audit.py',
             'test_quiet_boundary.py','terminal_cap_blocks.py',
             'scalar_counter.py','snaperz.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in files}
    Path('results/quiet-boundary-locality.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:value for key,value in result.items() if key != 'source_sha256'},indent=2))


if __name__ == '__main__':
    main()
