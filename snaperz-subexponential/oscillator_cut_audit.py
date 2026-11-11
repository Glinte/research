"""Measure, rather than assume, sparse contact in the unresolved 11 branch.

The full simulation and prefix construction are charged separately.
This does not provide a return accelerator or an asymptotic lower bound.
"""

from collections import Counter
from pathlib import Path
import hashlib
import json

from snaperz import sweep
from scalar_counter import _advance
from oscillator_chain_returns import encode,decode


def case(bits,cut=15,limit=2000000):
    x = encode(bits)
    scalar = list(x)
    work, events, unique = Counter(),[],set()
    previous_event = 0
    for t in range(limit):
        unique.add(x[:cut])
        left = sweep(x[:cut])
        work['prefix_sweeps'] += 1
        work['prefix_gates'] += cut-1
        flux = 1 if left[-1] >= 2 else -x[cut] if left[-1] == 1 else 0
        if flux:
            events.append((t+1,flux,t+1-previous_event))
            previous_event = t+1
        following = sweep(x)
        work['full_sweeps'] += 1
        work['full_gates'] += len(x)-1
        _advance(scalar)
        work['scalar_sweeps'] += 1
        work['scalar_gates'] += len(x)-1
        assert following == tuple(scalar)
        assert sum(x[:cut])-sum(following[:cut]) == flux
        x = following
        found = decode(x)
        if found is not None:
            return dict(bits=bits,width=len(x),cut=cut,clock=t+1,
                        endpoint_phases=found[0],endpoint_differences=found[1],
                        nonzero_contacts=len(events),
                        positive_contacts=sum(flux > 0 for _,flux,_ in events),
                        negative_contacts=sum(flux < 0 for _,flux,_ in events),
                        largest_interevent_gap=max((gap for _,_,gap in events),default=t+1),
                        trailing_gap=t+1-previous_event,
                        distinct_prefix_states=len(unique),first_contacts=events[:10],
                        work=dict(work))
    raise RuntimeError('explicit first-return simulation budget exhausted')


def main():
    result = dict(scope='Exact finite controls for a fixed 15-cell split; no asymptotic claim',
                  cases=[case((1,1)+(0,)*j) for j in range(5)])
    files = ('oscillator_cut_audit.py','oscillator_chain_returns.py','scalar_counter.py','snaperz.py')
    result['source_sha256'] = {name:hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in files}
    Path('results/oscillator-hard-cut.json').write_text(json.dumps(result,indent=2)+'\n')
    print([(r['bits'],r['clock'],r['nonzero_contacts'],r['distinct_prefix_states']) for r in result['cases']])


if __name__ == '__main__':
    main()
