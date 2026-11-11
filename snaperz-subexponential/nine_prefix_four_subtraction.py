"""A certified Euclidean subtraction step inside the nine-cell core map.

X(u,v,b)=(4u+2,b,4v+1,6,13), u,v>=9,b>=35, has an exact positive
first-core return with two branches. After branch-specific affine chart
changes, their free parameters are (u,v-u) and (u-v,v). The target
section has last coordinates (2,14), so this is not an iterated Euclidean
algorithm or a complete period counter.
"""

from functools import lru_cache
from math import gcd

from eight_prefix_four_controller import FIELDS, compose, observations, physical
from five_cell_certificate import equal, match
from nine_prefix_four_controller import BOUND, compiled_rules, program
from seven_channel_certificate import clock_add, normalize_clock
from six_return_certificate import transition


ENTRANCE_BOX = ((37,None),(35,None),(36,None),(6,6),(13,13))


def normalize(box, state):
    return tuple((-1,box[i][0]+offset) if i>=0 and box[i][0]==box[i][1] else (i,offset)
                 for i,offset in state)


def small_coordinates(box, state):
    small=[]
    for j,(i,offset) in enumerate(state):
        low,high=(offset,offset) if i<0 else (box[i][0]+offset,None if box[i][1] is None else box[i][1]+offset)
        if low < 0:
            raise AssertionError('negative symbolic occupancy')
        if low < BOUND:
            if high is None or high >= BOUND:
                raise AssertionError('unresolved small-coordinate predicate')
            small.append(j)
    return tuple(small)


@lru_cache(maxsize=1)
def entrance_certificate():
    box=ENTRANCE_BOX
    state=((-1,1),)*3+tuple((i,0) for i in range(5))
    clock,visits,trace=(0,)*6,0,[]
    for step in range(44):
        if step%4 and match(box,tuple((state[i],1,1) for i in range(3)))[0] is not None:
            raise AssertionError('premature H visit in the entrance')
        pending=[]
        for part,added in observations(box,state):
            for domain,target in transition(part,state):
                pending.append((domain,target,clock_add(clock,state[0]),visits+added))
        if len(pending)!=1 or pending[0][0]!=box:
            raise AssertionError('entrance does not hold on the entire unbounded box')
        _,state,clock,visits=pending[0]
        if step%4==3:
            if not all(equal(x,(-1,1),box) for x in state[:3]):
                raise AssertionError('entrance missed an H return')
            tail=normalize(box,state[3:])
            if len(small_coordinates(box,tail))!=1:
                raise AssertionError('entrance revisited the core early')
            trace.append(tail)
    endpoint=normalize(box,state[3:])
    clock=normalize_clock(clock,box)
    if endpoint!=((-1,26),(-1,2),(0,-1),(1,4),(2,-12)):
        raise AssertionError('false eleven-H entrance endpoint')
    if clock!=(3,3,3,0,0,99) or visits!=16:
        raise AssertionError('false eleven-H entrance observations')
    return dict(source_box=box,endpoint=endpoint,clock=clock,terminal_visits=visits,
                prefix_returns=11,head_one_returns=44,symbolic_pre_states=44,trace=tuple(trace))


def partial_certificate(box, steps):
    rules=compiled_rules()[0]
    phases=program((1,2)).phases[:steps]
    state=tuple((i,0) for i in range(5))
    clock,visits,trace=[0]*6,0,[]
    for number,mode in enumerate(phases,1):
        if small_coordinates(box,state)!=(mode[0],):
            raise AssertionError('partial-lap source left its single-defect domain')
        if not equal(state[mode[0]],(-1,mode[1]),box):
            raise AssertionError('partial lap has the wrong control value')
        rule=rules[mode]
        for j,coefficient in enumerate(rule.clock[:-1]):
            origin,offset=state[j]
            clock[-1]+=coefficient*offset
            if origin>=0:clock[origin]+=coefficient
        clock[-1]+=rule.clock[-1]
        visits+=rule.visits
        state=compose(state,rule.endpoint)
        small=small_coordinates(box,state)
        if (number<steps and len(small)!=1) or (number==steps and len(small)<2):
            raise AssertionError('partial lap does not stop at the first core visit')
        trace.append(normalize(box,state))
    return dict(source_box=box,endpoint=normalize(box,state),clock=normalize_clock(clock,box),
                terminal_visits=visits,prefix_returns=steps,trace=tuple(trace))


@lru_cache(maxsize=1)
def certificate():
    entrance=entrance_certificate()
    lap=program((1,2))
    if (lap.drift!=(4,0,-4,4,-4) or lap.guard!=(26,0,36,35,24)
            or lap.clock!=(3,0,3,3,3,77) or lap.visits!=18 or len(lap.phases)!=12):
        raise AssertionError('wrong competing controller lap')
    left=partial_certificate(((30,None),(2,2),(33,33),(43,None),(25,None)),10)
    right=partial_certificate(((30,None),(2,2),(33,None),(43,None),(21,21)),4)
    if (left['endpoint']!=((3,-2),(4,11),(0,10),(-1,2),(-1,14))
            or left['clock']!=(3,0,0,2,2,159) or left['terminal_visits']!=16):
        raise AssertionError('false u<v partial lap')
    if (right['endpoint']!=((0,7),(2,3),(3,-3),(-1,2),(-1,14))
            or right['clock']!=(1,0,1,1,0,42) or right['terminal_visits']!=7):
        raise AssertionError('false u>=v partial lap')
    return dict(entrance=entrance,left=left,right=right)


def source(u,v,b):
    if any(type(x) is not int for x in (u,v,b)) or min(u,v)<9 or b<35:
        raise ValueError('integer u,v>=9 and b>=35 required')
    return (4*u+2,b,4*v+1,6,13)


def first_return(u,v,b):
    """Exact first K return, including ordinary clock and observations."""
    source(u,v,b)
    certificate()
    mass=4*(u+v)+b+22
    repeats=min(u,v)-8
    elapsed=repeats*(3*mass+71)
    if u<v:
        endpoint=(b+4*u-30,4*(v-u)+32,4*u+4,2,14)
        elapsed+=5*mass+4*u+125
        visits,returns=18*repeats+32,12*repeats+21
    else:
        endpoint=(4*v+1,4*(u-v)+36,b+4*v-31,2,14)
        elapsed+=4*mass+61
        visits,returns=18*repeats+23,12*repeats+15
    return dict(event='return',endpoint=physical(endpoint),elapsed=elapsed,terminal_visits=visits,
                head_one_returns=4*returns,prefix_returns=returns)


def torus_transport(u,v,b):
    """One certified source-to-target coordinate transport, not an orbit iterator."""
    source(u,v,b)
    answer=first_return(u,v,b)
    a,b_out,c=answer['endpoint'][4:7]
    triple=(4*u,4*v-2,b-33)
    target=(a-3,b_out-34,c-4)
    r,s,t=triple
    expected=(r+t,s-r,r) if r<s else (s,r-s,s+t)
    if target!=expected or min(target)<=0 or sum(target)!=sum(triple):
        raise AssertionError('false positive mass-preserving subtraction chart')
    modulus=sum(triple)
    x,y=r,r+s
    actual=target[0],target[0]+target[1]
    sign=-1 if u<v else 1
    expected_pair=(sign*(y-x)%modulus,sign*x%modulus)
    if actual!=expected_pair or not 0<actual[0]<actual[1]<modulus:
        raise AssertionError('false projective torus transport')
    norm=lambda p:(p[0]**2+p[0]*p[1]-p[1]**2)%modulus
    if gcd(*triple)!=gcd(*target) or (norm((x,y))+norm(actual))%modulus:
        raise AssertionError('false gcd or quadratic congruence transport')
    return dict(modulus=modulus,source_triple=triple,target_triple=target,source_pair=(x,y),
                target_pair=actual,sign=sign,gcd=gcd(*triple),source_norm=norm((x,y)),target_norm=norm(actual))
