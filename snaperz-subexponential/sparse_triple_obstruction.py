"""An infinite shared blind spot for all static augmented-coordinate triples.

The finite certificate is independent of the discovery search. Repeating
the quiet seed and its matching canonical history proves the all-width
claim at n=16q. The witnesses are nonerodible and outside I_16 for q>1.
"""

from itertools import combinations_with_replacement

from cubic_boolean_invariants import root_patterns
from sixteen_section import is_catalan
from snaperz import sweep
from sparse_pair_obstruction import augmented
from window_hull_span import prepare


BASE_WIDTH = 16
HORIZON = 435
PERIOD = 34
SEED = (3,1,0,0,3,1,0,0,3,1,0,2,0,2,0,0)


def triple_hull(positives, node_cap=100000):
    """A capped supplied-history diagnostic, not an orbit-free constructor."""
    positives = prepare(positives)
    if type(node_cap) is not int or node_cap < 1:
        raise ValueError('positive node cap required')
    n = len(positives[0])
    masks = [{} for _ in range(n)]
    for t,state in enumerate(positives):
        for i,label in enumerate(augmented(state)):
            masks[i][label] = masks[i].get(label,0) | (1<<t)
    domains = []
    for table in masks:
        by_mass = {}
        for (value,mass),mask in table.items():
            by_mass.setdefault(mass-value,[]).append((value,mask))
        domains.append(by_mass)
    accepted = []
    work = {'nodes':0,'pair_intersections':0,'triple_intersections':0}

    class Limit(Exception):
        pass

    def visit(word,mass,previous):
        work['nodes'] += 1
        if work['nodes']>node_cap:
            raise Limit
        i = len(word)
        if i==n:
            assert is_catalan(word)
            accepted.append(word)
            return
        for value,mask in domains[i].get(mass,[]):
            valid = True
            for j,left in enumerate(previous):
                work['pair_intersections'] += 1
                if not mask & left:
                    valid = False
                    break
                for right in previous[j+1:]:
                    work['triple_intersections'] += 1
                    if not mask & left & right:
                        valid = False
                        break
                if not valid:
                    break
            if valid:
                visit(word+(value,),mass+value,previous+(mask,))

    status = 'complete'
    try:
        visit((),0,())
    except Limit:
        status = 'incomplete'
    return {'status':status,'states':accepted,'work':work,'node_cap':node_cap,
            'input_cells':n*len(positives),'bitset_width':len(positives)}


def certificate():
    quiet, state = [], SEED
    for _ in range(PERIOD):
        quiet.append(state)
        state = sweep(state)
    assert state==SEED and len(set(quiet))==PERIOD
    assert all(is_catalan(x) and x[-1]==0 and root_patterns(x) for x in quiet)
    assert max(x[0] for x in quiet)==12
    canonical, state = [(1,)*BASE_WIDTH], (1,)*BASE_WIDTH
    for _ in range(HORIZON):
        state = sweep(state)
        canonical.append(state)
    assert all(x[-1]==0 for x in canonical[1:])
    labels, target = list(map(augmented,canonical)), augmented(SEED)
    matches, comparisons = [], 0
    for scope in combinations_with_replacement(range(BASE_WIDTH),3):
        for phase,word in enumerate(labels):
            comparisons += 1
            if all(word[i]==target[i] for i in scope):
                matches.append((*scope,phase))
                break
        else:
            raise AssertionError('an augmented triple has no canonical match')
    return {'base_width':BASE_WIDTH,'seed':SEED,'quiet_cycle':quiet,'quiet_period':PERIOD,
            'canonical_history':canonical,'canonical_history_horizon':HORIZON,
            'triple_matches':matches,'triple_comparisons':comparisons,
            'maximum_matching_phase':max(row[-1] for row in matches),
            'certificate_sweeps':PERIOD+HORIZON,
            'certificate_gate_evaluations':(PERIOD+HORIZON)*(BASE_WIDTH-1),
            'scope':'all sound static tests on at most three (occupancy,prefix-mass) coordinates',
            'limitations':['full Catalan domain; the witnesses are nonerodible',
                           'witnesses miss I_16 for q>1',
                           'no claim for four-coordinate tests, new global features, or joint temporal tests']}


def triple_phase(cert,width,positions):
    base = cert['base_width']
    positions = tuple(positions)
    if (type(width) is not int or width<base or width%base
            or not 1<=len(positions)<=3
            or any(type(i) is not int or not 0<=i<width for i in positions)):
        raise ValueError('a positive base multiple and one to three valid positions are required')
    residues = sorted(i%base for i in positions)
    residues += [residues[-1]]*(3-len(residues))
    return next(t for a,b,c,t in cert['triple_matches'] if [a,b,c]==residues)


if __name__ == '__main__':
    import argparse
    import hashlib
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    result = certificate()
    discovery = triple_hull(result['canonical_history'])
    assert discovery['status']=='complete' and len(discovery['states'])==440
    members = set(result['canonical_history'])
    discovery['state_count'] = len(discovery['states'])
    discovery['outside_supplied_history'] = [x for x in discovery.pop('states') if x not in members]
    assert SEED in discovery['outside_supplied_history']
    result['discovery'] = discovery
    directory = Path(__file__).resolve().parent
    sources = ('sparse_triple_obstruction.py','sparse_pair_obstruction.py','snaperz.py',
               'sixteen_section.py','cubic_boolean_invariants.py','window_hull_span.py')
    result['source_sha256'] = {name:hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
