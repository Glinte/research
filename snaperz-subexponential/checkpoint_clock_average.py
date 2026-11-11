"""Exact static defects and extremal means for the leading-one clock.

F is the leading-one first return EP, with clock c=x[0]+1, not A or
F_(31,435). The formulas are uniform; cycle audits enumerate their domains.
"""

from itertools import product

from recursive_invariant_obstruction import leading_one_return
from sixteen_section import is_catalan
from snaperz import sweep


LOWER_PREFIX = (1,2,0,3,0,1,0)
LOWER_PARTNER = (2,0,3,1,0,1,0)


def first_zero(state):
    """An implicit final zero gives z(1^n)=n."""
    return next((i for i,v in enumerate(state) if v==0),len(state))


def next_head(state):
    if len(state)==1:
        return 1
    second = state[1]
    third = state[2] if len(state)>2 else 0
    return 1 if second==0 else third+2 if second==1 else second


def clock_defects(state):
    state = tuple(state)
    if not is_catalan(state) or len(state)<2:
        raise ValueError('a Catalan state of width at least two is required')
    n,a,z,b = len(state),state[0],first_zero(state),next_head(state)
    lower = a+b-3
    upper = n+4-z-a-b
    assert lower>=0 and upper>=0
    return {'head':a,'next_head':b,'first_zero':z,
            'lower_defect':lower,'upper_defect':upper,
            'upper_potential':a-z}


def template(a,b,c):
    """T(a,b,c)=(a,1,b,1^c,0^(a+b-2))."""
    if (any(type(v) is not int for v in (a,b,c)) or a<1 or b<1 or c<0):
        raise ValueError('positive a,b and nonnegative c required')
    return (a,1,b)+(1,)*c+(0,)*(a+b-2)


def extremal_parameters(state):
    """Recognize the proved upper-equality cycles, without traversing F."""
    state = tuple(state)
    if not is_catalan(state) or len(state)<5:
        return None
    a,b,c = state[0],state[2],first_zero(state)-3
    if (3<=a<=7 and 1<=b<=5 and 0<=c<=4 and state==template(a,b,c)):
        return a-3,b-1,c
    return None


def extremal_states(width):
    if type(width) is not int or width<1:
        raise ValueError('positive width required')
    return [template(u+3,v+1,w) for u,v,w in product(range(5),repeat=3)
            if u+v+w==width-5]


def bounded_template_certificate():
    """Check all 125 members of the all-width extremal classification."""
    rows = []
    for u,v,w in product(range(5),repeat=3):
        x = template(u+3,v+1,w)
        y,duration = leading_one_return(x)
        expected = template(v+3,w+1,u)
        assert y==expected and duration==u+4
        assert clock_defects(x)['upper_defect']==0
        rows.append({'parameters':(u,v,w),'input':x,'output':y,
                     'clock':duration,'width':len(x)})
    return rows


def lower_prefix_certificate():
    """A terminal-zero physical 5-cycle lifts the minimum mean to all tails."""
    initial = state = (1,)+LOWER_PREFIX
    cycle = []
    for _ in range(5):
        cycle.append(state)
        assert is_catalan(state) and state[-1]==0
        state = sweep(state)
    assert state==initial and len(set(cycle))==5
    assert cycle[2]==(1,)+LOWER_PARTNER
    assert [i for i,x in enumerate(cycle) if x[0]==1]==[0,2]
    return {'physical_cycle':cycle,'period':5,'section_phases':[0,2],
            'section_prefixes':[LOWER_PREFIX,LOWER_PARTNER],'return_clocks':[2,3]}
