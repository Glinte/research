"""Unbounded affine-parameter certificate for a return to the X section.

Parameters range independently over nonnegative integers. Native rules
are certified on containing coordinate boxes; all controller choices,
divisions and earliest returns are then checked on the whole parameter
orthant. Unresolved guards fail explicitly rather than sampling a branch.
"""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from math import gcd

from nine_prefix_four_controller import BOUND, CUTS, FIELDS, compile_rule, compiled_rules, program
from seven_boundary_symbolic import add as poly_add, const, evaluate, multiply, scale as poly_scale


DIMENSION=3


def constant(value):
    return (0,)*DIMENSION+(value,)


def add(*expressions):
    return tuple(map(sum,zip(*expressions)))


def scale(expression,factor):
    return tuple(factor*x for x in expression)


def polynomial(expression):
    return poly_add(const(expression[-1]),{(i,):c for i,c in enumerate(expression[:-1]) if c})


def bounds(expression):
    if any(c<0 for c in expression[:-1]):
        raise AssertionError(f'coordinate not bounded below on the orthant: {expression}')
    return expression[-1],None if any(expression[:-1]) else expression[-1]


def nonnegative(expression):
    return all(c>=0 for c in expression)


def small(point):
    result=[]
    for i,x in enumerate(point):
        low,high=bounds(x)
        if low<0:raise AssertionError('negative occupancy')
        if low<BOUND:
            if high is None or high>=BOUND:
                raise AssertionError(f'unresolved core predicate at coordinate {i}: {x}')
            result.append(i)
    return tuple(result)


def assert_exterior(point):
    if not any((high:=bounds(x)[1]) is not None and high<cut for x,cut in zip(point,CUTS)):
        raise AssertionError('source is not uniformly outside the invariant rotation chamber')


def mode(point):
    indices=small(point)
    if len(indices)!=1:raise AssertionError('one-small source required')
    i=indices[0]
    fixed=point[i][-1]
    if not 0<=fixed<CUTS[i] or (i==0 and fixed==0):
        raise AssertionError('source is not an exterior controller mode')
    return i,fixed


def add_weights(first,second):
    return tuple(poly_add(a,b) for a,b in zip(first,second))


def rule_image(point,rule):
    target=tuple(add(point[i] if i>=0 else constant(0),constant(offset)) for i,offset in rule.endpoint)
    clock=add(constant(rule.clock[-1]),*(scale(x,c) for c,x in zip(rule.clock[:-1],point)))
    return target,(polynomial(clock),const(rule.visits),const(4),const(1))


@lru_cache(maxsize=None)
def native_rule(box):
    return compile_rule(box)


def first_core(point,work=None):
    work=Counter() if work is None else work
    if len(small(point))<2:raise AssertionError('core source required')
    assert_exterior(point)
    box=tuple(bounds(x) for x in point)
    rule=native_rule(box)
    work['native_H_rules']+=1
    work['native_symbolic_pre_states']+=rule.pre_states
    point,weights=rule_image(point,rule)
    assert_exterior(point)
    if len(small(point))>=2:
        return point,weights,dict(mode=None,repetitions=constant(0),partial=0)
    entry_mode=mode(point)
    plan=program(entry_mode)
    guards=[add(x,constant(-g)) for x,g in zip(point,plan.guard)]
    if any(not any(x[:-1]) and x[-1]<0 for x in guards):
        repetitions=constant(0)
    else:
        if not all(nonnegative(x) for x in guards):
            raise AssertionError(f'unresolved complete-lap guards: {entry_mode}, {guards}')
        if not any(plan.drift):
            raise AssertionError('core source entered a disjoint zero-drift cycle')
        candidates=[]
        for x,g,d in zip(point,plan.guard,plan.drift):
            if d>=0:continue
            divisor=-d
            if any(c%divisor for c in x[:-1]):
                raise AssertionError(f'varying division residue: {entry_mode}, {x}, {divisor}')
            candidates.append(tuple(c//divisor for c in x[:-1])+(1+(x[-1]-g)//divisor,))
        winners=[candidate for candidate in candidates
                 if all(nonnegative(add(other,scale(candidate,-1))) for other in candidates)]
        if not winners:raise AssertionError(f'unresolved competing exit: {entry_mode}, {candidates}')
        repetitions=winners[0]
        if not nonnegative(repetitions):raise AssertionError('negative lap count')
        clock=add(constant(plan.clock[-1]),*(scale(x,c) for x,c in zip(point,plan.clock[:-1])))
        if sum(c*d for c,d in zip(plan.clock[:-1],plan.drift)):
            raise AssertionError('lap clock varies along the translation')
        r=polynomial(repetitions)
        increment=(multiply(r,polynomial(clock)),poly_scale(r,plan.visits),
                   poly_scale(r,4*len(plan.phases)),poly_scale(r,len(plan.phases)))
        weights=add_weights(weights,increment)
        point=tuple(add(x,scale(repetitions,d)) for x,d in zip(point,plan.drift))
        if mode(point)!=entry_mode:raise AssertionError('complete safe laps entered the core')
        work['symbolic_lap_sums']+=1
    for number,phase in enumerate(plan.phases,1):
        if mode(point)!=phase:raise AssertionError('wrong final partial-lap phase')
        point,increment=rule_image(point,compiled_rules()[0][phase])
        assert_exterior(point)
        weights=add_weights(weights,increment)
        work['explicit_controller_steps']+=1
        if len(small(point))>=2:
            return point,weights,dict(mode=entry_mode,repetitions=repetitions,partial=number)
    raise AssertionError('maximal lap count did not reach the core')


def excludes_equal(expression,value):
    low,high=bounds(expression)
    if low>value or high is not None and high<value:return True
    divisor=gcd(*expression[:-1])
    return bool(divisor and (value-expression[-1])%divisor)


def in_source(point):
    for expression,fixed in zip(point[3:],(6,13)):
        if excludes_equal(expression,fixed):return False
    if point[3:]!=(constant(6),constant(13)):
        raise AssertionError('unresolved fixed-coordinate source-section test')
    for expression,residue in ((point[0],2),(point[2],1)):
        if any(c%4 for c in expression[:-1]):
            raise AssertionError('unresolved source-section congruence')
        if expression[-1]%4!=residue:return False
    for expression,lower in zip(point[:3],(38,35,37)):
        low,high=bounds(expression)
        if high is not None and high<lower:return False
        if low<lower:raise AssertionError('unresolved source-section lower bound')
    return True


@dataclass(frozen=True)
class Certificate:
    source: tuple
    endpoint: tuple
    weights: tuple
    trace: tuple
    work: dict

    def apply(self,parameters):
        if len(parameters)!=DIMENSION or any(type(x) is not int or x<0 for x in parameters):
            raise ValueError('three nonnegative integer parameters required')
        endpoint=tuple(x[-1]+sum(c*t for c,t in zip(x[:-1],parameters)) for x in self.endpoint)
        counts=tuple(evaluate(p,parameters) for p in self.weights)
        return dict(event='return',endpoint=(1,)*4+endpoint,**dict(zip(FIELDS,counts)),core_returns=len(self.trace))


@lru_cache(maxsize=1)
def certificate():
    # u=10U+10, v=u+2D+11, b=20B+39; U,D,B independently >=0.
    source=((40,0,0,42),(0,0,20,39),(40,8,0,85),constant(6),constant(13))
    target=((40,0,0,42),(40,0,20,87),(0,8,0,37),constant(6),constant(13))
    point=source
    weights=tuple({} for _ in FIELDS)
    trace=[]
    work=Counter()
    for step in range(1,103):
        try:
            point,increment,description=first_core(point,work)
        except AssertionError as exc:
            raise AssertionError(f'core return {step}: {exc}') from exc
        weights=add_weights(weights,increment)
        trace.append(dict(endpoint=point,**description))
        if in_source(point)!=(step==102):
            raise AssertionError(f'wrong first source-section return at core step {step}')
    if point!=target:raise AssertionError('false source-section endpoint identity')
    expected_clock={():13220,(0,):13832,(1,):715,(2,):1682,(0,0):3360,
                    (0,1):416,(0,2):1000,(1,1):8,(1,2):36,(2,2):40}
    expected_visits={():358,(0,):240,(1,):5,(2,):10}
    expected_returns={():253,(0,):168,(1,):4,(2,):8}
    expected=(expected_clock,expected_visits,poly_scale(expected_returns,4),expected_returns)
    if weights!=expected:raise AssertionError('false source-return readout polynomials')
    return Certificate(source,point,weights,tuple(trace),dict(work))


def parameters(u,v,b):
    if (any(type(x) is not int for x in (u,v,b)) or u<10 or u%10
            or v-u<11 or (v-u)%2!=1 or b<39 or b%20!=19):
        raise ValueError('u>=10 divisible by 10, odd v-u>=11, and b>=39 congruent to 19 mod 20 required')
    return (u-10)//10,(v-u-11)//2,(b-39)//20


def first_return(u,v,b):
    """First return to the broad X section, on the certified residue branch."""
    return certificate().apply(parameters(u,v,b))
