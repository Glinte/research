"""Independent finite checks of tree contraction and the global sign theorem."""

from collections import Counter
from pathlib import Path
import hashlib
import json

from snaperz import states, sweep, catalan_number
from scalar_counter import _advance
from gate_contraction_sign import (cycle_parities, local_gate_inventory,
                                  sweep_sign, terminal_signed_determinant)


def one_gate(x,i):
    y = list(x)
    if y[i] == 1:
        y[i],y[i+1] = y[i+1]+1,0
    elif y[i] >= 2:
        y[i] -= 1
        y[i+1] += 1
    return tuple(y)


def gate_audit(n):
    domain = set(states(n))
    lower = set(states(n-1)) if n > 1 else set()
    inventory, zero, work = Counter(),0,Counter()
    for i in range(n-1):
        unseen, contracted = set(domain),set()
        while unseen:
            root = next(iter(unseen))
            x, length = root,0
            while True:
                unseen.remove(x)
                work['local_gate_evaluations'] += 1
                x = one_gate(x,i)
                length += 1
                if x == root:
                    break
            if root[i] == 0:
                assert length == 1
                zero += 1
            else:
                y = root[:i]+(root[i]+root[i+1]-1,)+root[i+2:]
                assert y in lower and y not in contracted
                assert length == y[i]+1
                contracted.add(y)
                inventory[length] += 1
        assert contracted == lower
    expected = local_gate_inventory(n)
    assert zero == expected['zero_left_fixed']
    assert inventory == Counter(expected['positive_cycles'])
    assert zero+sum(length*count for length,count in inventory.items()) == expected['gate_state_pairs']
    return dict(width=n,zero_left_fixed=zero,positive_cycles=dict(sorted(inventory.items())),work=dict(work))


def sweep_audit(n):
    unseen = set(states(n))
    cycles, even, odd_visits, visits_sum = 0,0,0,0
    lengths, work = Counter(),Counter()
    while unseen:
        root = next(iter(unseen))
        x, length, visits = root,0,0
        while True:
            unseen.remove(x)
            length += 1
            visits += x[-1]
            following = list(x)
            _advance(following)
            assert tuple(following) == sweep(x)
            work['scalar_sweeps'] += 1
            work['scalar_gates'] += n-1
            work['comparison_sweeps'] += 1
            work['comparison_gates'] += n-1
            x = tuple(following)
            if x == root:
                break
        cycles += 1
        even += length % 2 == 0
        odd_visits += visits % 2
        visits_sum += visits
        lengths[length] += 1
    expected = cycle_parities(n)
    assert cycles % 2 == expected['all_cycles']
    assert even % 2 == expected['even_length_cycles']
    assert odd_visits % 2 == expected['odd_terminal_count_cycles']
    assert (-1)**even == sweep_sign(n)
    assert (-1)**(even+visits_sum) == terminal_signed_determinant(n)
    assert visits_sum == catalan_number(n-1)
    return dict(width=n,states=catalan_number(n),cycles=cycles,
                even_length_cycles=even,odd_terminal_count_cycles=odd_visits,
                terminal_visits=visits_sum,sign=sweep_sign(n),
                terminal_signed_determinant=terminal_signed_determinant(n),
                lengths=dict(sorted(lengths.items())),work=dict(work))


def main():
    result = dict(gates=[gate_audit(n) for n in range(1,11)],
                  sweeps=[sweep_audit(n) for n in range(1,13)])
    files = ('gate_contraction_sign.py','gate_contraction_audit.py',
             'test_gate_contraction_sign.py','snaperz.py','scalar_counter.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/gate-contraction-sign.json').write_text(json.dumps(result,indent=2)+'\n')
    print([(r['width'],r['cycles'],r['sign']) for r in result['sweeps']])


if __name__ == '__main__':
    main()
