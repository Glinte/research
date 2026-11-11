"""Independent first-X-return controls for the certified 102-core branch."""

from collections import Counter
import hashlib
from itertools import product
import json
from math import gcd
from pathlib import Path

from five_cell_audit import reference_sweep,require
from nine_prefix_four_controller import FIELDS,first_core_return,in_bulk,in_core,physical
from nine_prefix_four_return_certificate import certificate,first_return
from nine_prefix_four_subtraction import source


def is_source(point):
    a,b,c,d,e=point
    return (d,e)==(6,13) and a>=38 and b>=35 and c>=37 and a%4==2 and c%4==1


def reference(point,work=None,*,ordinary=False,cap=2000000):
    work=Counter() if work is None else work
    state=physical(point)
    totals=dict.fromkeys(FIELDS+('core_returns',),0)
    for _ in range(cap):
        if ordinary:
            totals['terminal_visits']+=state[-1]==1
            state=reference_sweep(state,work)
            totals['elapsed']+=1
            totals['head_one_returns']+=state[0]==1
            if state[:4]!=(1,)*4:continue
            totals['prefix_returns']+=1
            if not (state[4]>0 and not in_bulk(state[4:]) and in_core(state[4:])):continue
            totals['core_returns']+=1
        else:
            edge=first_core_return(*state[4:],work)
            state=edge['endpoint']
            for field in FIELDS:totals[field]+=edge[field]
            totals['core_returns']+=1
        if is_source(state[4:]):
            return dict(event='return',endpoint=state,**totals)
    raise AssertionError('independent first-X-return control cap exceeded')


def shifted_shear(u,v,b):
    answer=first_return(u,v,b)
    a,new_b,c=answer['endpoint'][4:7]
    target_u,target_v=(a-2)//4,(c-1)//4
    n=sum(source(u,v,b))+4-61
    x,y=4*u,4*(u+v)-2
    new_x,new_y=4*target_u,4*(target_u+target_v)-2
    require((new_x,new_y)==(x,y-x-8),'first-X affine shear')
    require(sum(source(target_u,target_v,new_b))+4-61==n,'fixed modulus')
    require(gcd(n,x+8,y)==gcd(n,new_x+8,new_y),'shifted shear gcd')
    return dict(modulus=n,source_pair=(x,y),target_pair=(new_x,new_y),
                former_gcd=gcd(n,x,y),former_target_gcd=gcd(n,new_x,new_y),shifted_gcd=gcd(n,x+8,y))


def audit():
    proof=certificate()
    ordinary_work,numeric_work,controls=Counter(),Counter(),Counter()
    for U,D,B in product(range(3),repeat=3):
        u=10*U+10;v=u+2*D+11;b=20*B+39
        answer=first_return(u,v,b)
        require(answer==reference(source(u,v,b),ordinary_work,ordinary=True),'ordinary first-X return')
        require(answer['terminal_visits']%2==D%2,'first-X terminal parity')
        shifted_shear(u,v,b)
        controls['ordinary_returns']+=1
    for p in ((100,153,499),(1000,1531,4999),(90,107,39)):
        require(first_return(*p)==reference(source(*p),numeric_work,cap=102),'complete numerical core replay')
        controls['numeric_returns']+=1

    huge=2**1000
    binary=[]
    for U,D,B in ((huge,0,0),(0,huge,0),(0,0,huge),(huge,huge,huge),(huge+1,huge+1,huge+1)):
        u=10*U+10;v=u+2*D+11;b=20*B+39
        answer=first_return(u,v,b)
        require(answer==reference(source(u,v,b),numeric_work,cap=102),'binary first-X core replay')
        require(answer['terminal_visits']%2==D%2,'binary terminal parity')
        binary.append(dict(parameters=(U,D,B),result=answer,
                           evidence='unbounded symbolic certificate and independent 102-core replay; no ordinary long replay'))
    counterexample=shifted_shear(90,107,39)
    require((counterexample['former_gcd'],counterexample['former_target_gcd'])==(6,2),'old-chart gcd is not global')

    directory=Path(__file__).resolve().parent
    dependencies=json.loads((directory/'results/nine-prefix-four-subtraction.json').read_text())['source_sha256']
    for name,digest in dependencies.items():
        require(hashlib.sha256((directory/name).read_bytes()).hexdigest()==digest,'preceding source hash')
    files=set(dependencies)|{'nine_prefix_four_return_certificate.py','nine_prefix_four_return_audit.py',
                             'test_nine_prefix_four_return.py','seven_boundary_symbolic.py'}
    weights=[[(list(monomial),int(coefficient)) for monomial,coefficient in sorted(weight.items())] for weight in proof.weights]
    return dict(source_sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                source=proof.source,endpoint=proof.endpoint,weights=dict(zip(FIELDS,weights)),
                construction=proof.work,trace=proof.trace,controls=dict(controls),ordinary_work=dict(ordinary_work),
                numeric_work=dict(numeric_work),binary_examples=binary,old_chart_gcd_counterexample=counterexample,
                limitations=['One unbounded residue branch of the first return to X, not the complete X return map.',
                             'The branch changes b mod 20 from 19 to 7 and is not closed under iteration.',
                             'No canonical reachability, growing-width reduction, or subexponential counting theorem follows.'])


if __name__=='__main__':
    report=audit()
    Path('results/nine-prefix-four-source-return.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:report[key] for key in ('construction','controls','ordinary_work','old_chart_gcd_counterexample')},indent=2))
