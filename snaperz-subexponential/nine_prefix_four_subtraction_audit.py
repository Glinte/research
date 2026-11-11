"""Audit the exact weighted subtraction passage and its modular coordinates."""

from collections import Counter
import hashlib
from itertools import product
import json
from math import gcd
from pathlib import Path

from five_cell_audit import require
from nine_prefix_four_audit import reference
from nine_prefix_four_controller import first_core_return
from nine_prefix_four_subtraction import certificate, first_return, source, torus_transport


def source_return_probe(u,v,b,cap=1000):
    """Bounded recurrence evidence only; no assertion of a uniform identity."""
    point=source(u,v,b)
    totals=Counter()
    for steps in range(1,cap+1):
        answer=first_core_return(*point)
        point=answer['endpoint'][4:]
        for field in ('elapsed','terminal_visits','prefix_returns'):
            totals[field]+=answer[field]
        if (point[-2:]==(6,13) and point[0]%4==2 and point[2]%4==1
                and point[0]>=38 and point[1]>=35 and point[2]>=37):
            return dict(source=(u,v,b),status='first_source_section_return',core_returns=steps,
                        endpoint_parameters=((point[0]-2)//4,(point[2]-1)//4,point[1]),totals=dict(totals))
    return dict(source=(u,v,b),status='cap_without_source_section_return',core_returns=cap,
                endpoint=point,totals=dict(totals))


def audit():
    proof=certificate()
    work,controls=Counter(),Counter()
    for u,v,b in product(range(9,21),range(9,21),(35,36,51)):
        point=source(u,v,b)
        answer=first_return(u,v,b)
        require(answer==reference(point,work,ordinary=True,positive=True),'ordinary subtraction first return')
        require(answer==first_core_return(*point),'generic first-core agreement')
        require(answer['terminal_visits']%2==int(u>=v),'branch parity')
        torus_transport(u,v,b)
        controls['ordinary_returns']+=1

    # The algebraic folding identity is checked beyond the physical
    # source congruences. This is a coordinate identity, not a claim
    # that all these triples occur on the Snaperz canonical orbit.
    for r,s,t in product(range(1,21),repeat=3):
        if r==s:continue
        target=(r+t,s-r,r) if r<s else (s,r-s,s+t)
        n=r+s+t
        x,y=r,r+s
        sign=-1 if r<s else 1
        pair=target[0],target[0]+target[1]
        require(pair==(sign*(y-x)%n,sign*x%n),'whole positive-triple modular identity')
        require(gcd(r,s,t)==gcd(*target),'unimodular gcd transport')
        require((x*x+x*y-y*y+pair[0]**2+pair[0]*pair[1]-pair[1]**2)%n==0,'quadratic sign change')
        controls['abstract_triple_identities']+=1

    huge=2**1000
    binary=[]
    for u,v,b in ((huge,huge+1,35),(huge+1,huge,35),(huge,huge,35),
                  (huge,3*huge+1,4*huge+35),(3*huge+1,huge,4*huge+35)):
        construction=Counter()
        answer=first_return(u,v,b)
        require(answer==first_core_return(*source(u,v,b),construction),'binary generic-controller comparison')
        transport=torus_transport(u,v,b)
        binary.append(dict(source_parameters=(u,v,b),result=answer,construction=dict(construction),
                           transport=transport,
                           evidence='unbounded entrance/partial-lap certificates and independent generic controller; no long ordinary replay'))

    directory=Path(__file__).resolve().parent
    dependencies=json.loads((directory/'results/nine-prefix-four-controller.json').read_text())['source_sha256']
    for name,digest in dependencies.items():
        require(hashlib.sha256((directory/name).read_bytes()).hexdigest()==digest,'preceding source hash')
    files=set(dependencies)|{'nine_prefix_four_subtraction.py','nine_prefix_four_subtraction_audit.py',
                             'test_nine_prefix_four_subtraction.py'}
    return dict(source_sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                certificate=proof,controls=dict(controls),ordinary_work=dict(work),binary_examples=binary,
                torus_matrix=((-1,1),(1,0)),matrix_square=((2,-1),(-1,1)),
                inverse_cat_matrix=((1,1),(1,2)),
                bounded_source_return_probes=[source_return_probe(*p) for p in ((100,153,499),(100,28,499),(1000,1531,4999))],
                limitations=['One exact first-core passage between different source and target sections.',
                             'No repeated modular iteration, complete nine-cell period, or canonical reachability claim.',
                             'The gcd and quadratic congruence are transported between the specified charts, not asserted global invariants.'])


if __name__=='__main__':
    report=audit()
    Path('results/nine-prefix-four-subtraction.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:report[key] for key in ('controls','ordinary_work','torus_matrix','matrix_square')},indent=2))
