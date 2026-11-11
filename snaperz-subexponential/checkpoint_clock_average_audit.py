"""Check clock-average identities and charge complete finite reference work."""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from arithmetic_return_family import work_ledger
from checkpoint_clock_average import (
    bounded_template_certificate, clock_defects, extremal_states, first_zero,
    lower_prefix_certificate,
)
from potential_factor import permutation_cycles
from modular_invariant_obstruction import tiled_cycle_seed
from recursive_invariant_obstruction import leading_one_return
from snaperz import states, sweep


def audit(max_width=12, canonical_widths=(17,31,49), return_cap=200000, physical_cap=1000000):
    profiles, work = [],Counter()
    for n in range(2,max_width+1):
        domain = list(states(n))
        index = {x:i for i,x in enumerate(domain)}
        ledger = work_ledger()
        f = [index[leading_one_return(x,ledger)[0]] for x in domain]
        observed_extremal, means = set(),Counter()
        for cycle in permutation_cycles(f):
            count = len(cycle)
            total = sum(domain[i][0]+1 for i in cycle)
            upper = lower = 0
            for i in cycle:
                x,y = domain[i],domain[f[i]]
                d,e = clock_defects(x),clock_defects(y)
                assert d['next_head']==y[0] and first_zero(y)==x[0]
                assert 3*(x[0]+1)==n+7-d['upper_defect']+d['upper_potential']-e['upper_potential']
                upper += d['upper_defect']
                lower += d['lower_defect']
            assert 3*total==(n+7)*count-upper
            assert 2*total==5*count+lower
            mean = Fraction(total,count)
            assert Fraction(5,2)<=mean<=Fraction(n+7,3)
            means[mean] += count
            if not upper:
                observed_extremal.update(domain[i] for i in cycle)
        assert observed_extremal==set(extremal_states(n))
        profiles.append({'width':n,'states':len(domain),'mean_levels':len(means),
                         'minimum_mean':str(min(means)),'minimum_mean_states':means[min(means)],
                         'maximum_mean':str(max(means)),'maximum_mean_states':means[max(means)],
                         'upper_equality_states':len(observed_extremal),'table_work':ledger})
        work['enumerated_states'] += len(domain)
        work['checked_static_cocycle_equations'] += len(domain)
        work['table_gates'] += ledger['gate_evaluations']
    canonical = []
    for n in canonical_widths:
        root = x = (n,)+(0,)*(n-1)
        ledger, digest = work_ledger(),hashlib.sha256()
        total = upper = lower = zeros = count = 0
        while not count or x!=root:
            if count>=return_cap:
                raise RuntimeError('canonical return cap; no complete mean certificate')
            d = clock_defects(x)
            upper += d['upper_defect']
            lower += d['lower_defect']
            zeros += d['upper_defect']==0
            digest.update(bytes(x))
            x,duration = leading_one_return(x,ledger)
            total += duration
            count += 1
        assert 3*total==(n+7)*count-upper and 2*total==5*count+lower
        physical_root = y = (n+1,)+(0,)*n
        elapsed = 0
        while not elapsed or y!=physical_root:
            if elapsed>=physical_cap:
                raise RuntimeError('physical reference cap; no complete comparison')
            y = sweep(y)
            elapsed += 1
        assert elapsed==total
        canonical.append({'lower_width':n,'physical_width':n+1,'return_steps':count,
                          'physical_period':total,'mean_clock':str(Fraction(total,count)),
                          'upper_defect_sum':upper,'lower_defect_sum':lower,
                          'zero_upper_defect_states':zeros,'orbit_sha256':digest.hexdigest(),
                          'return_work':ledger,'reference_sweeps':elapsed,
                          'reference_gates':elapsed*n})
        print(json.dumps(canonical[-1]),flush=True)
    directory = Path(__file__).resolve().parent
    aliases = []
    for m in (6,7,8,13,31,64):
        for tail_period in (3,4):
            prefix = lower_prefix_certificate()['section_prefixes'][0]
            initial = x = prefix+tiled_cycle_seed(m,tail_period)
            orbit,clocks,ledger = [],[],work_ledger()
            for _ in range(2*tail_period):
                assert x not in orbit and clock_defects(x)['lower_defect']==0
                orbit.append(x)
                x,duration = leading_one_return(x,ledger)
                clocks.append(duration)
            assert x==initial and clocks==[2,3]*tail_period
            aliases.append({'width':m+7,'tail_period':tail_period,'input':initial,
                            'return_period':len(orbit),'physical_period':sum(clocks),
                            'clocks':clocks,'return_work':ledger})
    sources = ('checkpoint_clock_average.py','checkpoint_clock_average_audit.py',
               'recursive_invariant_obstruction.py','arithmetic_return_family.py',
               'potential_factor.py','snaperz.py','sixteen_section.py',
               'modular_invariant_obstruction.py')
    return {'finite_domains':profiles,'full_domain_work':dict(work),
            'extremal_certificate':bounded_template_certificate(),
            'lower_prefix_certificate':lower_prefix_certificate(),'canonical_profiles':canonical,
            'minimum_mean_period_aliases':aliases,
            'caps':{'return_steps':return_cap,'physical_sweeps':physical_cap},
            'scope':['uniform inequalities and equality classification have a separate algebraic proof',
                     'the physical period still requires an unknown canonical return count and defect sum',
                     'all finite mean labels and canonical checks pay for full traversals',
                     'these identities do not establish a subexponential algorithm or a counting lower bound'],
            'source_sha256':{name:hashlib.sha256((directory/name).read_bytes()).hexdigest()
                             for name in sources}}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(),indent=2)+'\n')
