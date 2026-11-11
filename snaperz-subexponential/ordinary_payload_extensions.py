"""Compatible ordinary cycle extensions and their cyclic maximum words.

Cycle classification takes a supplied primitive orbit and verifies it.
PersistentExtension only verifies its instantaneous phase: a long base
history with the asserted three-phase height pattern is a separate premise.
"""

from dataclasses import dataclass

from snaperz import sweep
from payload_surgery import catalan_tuple,rightmost,charge


def maximum_word_profile(word):
    bits = tuple(word)
    if not bits or any(type(b) is not int or b not in (0,1) for b in bits) or not any(bits):
        raise ValueError('a nonempty binary maximum word containing one is required')
    p = len(bits)
    if all(bits):
        length = p if p % 2 == 0 else 2*p
        return dict(constant=True,persistent=False,active_steps=1,
                    one_runs=(p,),zero_runs=(),next_word=tuple(t%2 for t in range(length)))
    starts = [t for t in range(p) if bits[t] and not bits[t-1]]
    lengths = []
    for start in starts:
        length = 1
        while bits[(start+length)%p]:
            length += 1
        lengths.append(length)
    gaps = [(b-a-length)%p for a,b,length in zip(starts,starts[1:]+starts[:1],lengths)]
    if any(length % 2 for length in lengths):
        return dict(constant=False,persistent=False,active_steps=0,
                    one_runs=tuple(lengths),zero_runs=tuple(gaps),next_word=None)
    next_word = [1]*p
    for start,length in zip(starts,lengths):
        for offset in range(0,length,2):
            next_word[(start+offset)%p] = 0
    persistent = all(length == 2 for length in lengths) and all(gap == 1 for gap in gaps)
    second = all(length == 2 for length in lengths) and all(gap % 2 for gap in gaps)
    return dict(constant=False,persistent=persistent,
                active_steps=None if persistent else 2 if second else 1,
                one_runs=tuple(lengths),zero_runs=tuple(gaps),next_word=tuple(next_word))


def compatible_extensions(orbit,work=None):
    """Return every ordinary lift compatible with a supplied primitive cycle.

    Validation traverses the supplied cycle once. Construction explicitly
    emits every returned state and charges its output coordinates.
    """
    orbit = tuple(catalan_tuple(x) for x in orbit)
    if not orbit or len(set(orbit)) != len(orbit) or len({len(x) for x in orbit}) != 1:
        raise ValueError('a nonempty primitive cycle of one width is required')
    n,p = len(orbit[0]),len(orbit)
    for x,y in zip(orbit,orbit[1:]+orbit[:1]):
        charge(work,'validation_sweeps')
        charge(work,'validation_gates',n-1)
        if sweep(x) != y:
            raise ValueError('the supplied states are not one ordinary cycle')
    heights = tuple(rightmost(x) for x in orbit)
    maximum = max(heights)
    bits = tuple(int(r == maximum) for r in heights)
    profile = maximum_word_profile(bits)

    def lift_cycle(positions):
        result = []
        for t,j in enumerate(positions):
            a = list(orbit[t%p])+[0]
            a[j] += 1
            result.append(tuple(a))
        charge(work,'output_states',len(result))
        charge(work,'output_coordinates',len(result)*(n+1))
        return tuple(result)

    isolated = tuple(lift_cycle((j,)*p) for j in range(maximum+2,n+1))
    if profile['constant']:
        if p % 2:
            active = (lift_cycle(tuple(maximum+t%2 for t in range(2*p))),)
        else:
            active = tuple(lift_cycle(tuple(maximum+(t+phase)%2 for t in range(p))) for phase in (0,1))
    elif profile['active_steps'] != 0:
        active = (lift_cycle(tuple(maximum+b for b in profile['next_word'])),)
    else:
        active = ()
    gap = n-1-maximum
    maximum_steps = None if profile['persistent'] else 2*gap+profile['active_steps']
    return dict(width=n,period=p,maximum=maximum,gap=gap,maximum_word=bits,
                profile=profile,active=active,isolated=isolated,
                maximum_extension_steps=maximum_steps)


def descendant_counts(gap,period,kind,added_width,work=None):
    """Closed counts for a supplied seed classification, not a recognizer.

    kind is 'constant', 'persistent', or the number 0, 1, 2 of successive
    active extensions. Polynomial coefficients use O(gap**2) arithmetic
    operations; added_width is never expanded into a loop bound.
    """
    if any(type(x) is not int for x in (gap,period,added_width)) or gap < 0 or period < 1 or added_width < 0:
        raise ValueError('nonnegative integer gap/width and positive period required')
    if not (kind in ('constant','persistent') or type(kind) is int and kind in (0,1,2)):
        raise ValueError('invalid supplied seed type')
    if kind == 'persistent' and period % 3:
        raise ValueError('a persistent seed period must be divisible by three')
    q,r = [1],[1]
    for _ in range(gap):
        following = [0]*(len(q)+2)
        for i,a in enumerate(q):
            following[i] += a
            following[i+1] += a
            following[i+2] += 2*a
            charge(work,'coefficient_updates',3)
        q = following
        following = [0]*(len(r)+1)
        for i,a in enumerate(r):
            following[i] += a
            following[i+1] += a
            charge(work,'coefficient_updates',2)
        r = following

    def coefficient(poly,index):
        return poly[index] if 0 <= index < len(poly) else 0

    def transformed(poly):
        if kind == 'persistent':
            return sum(poly[:min(added_width+1,len(poly))])
        if kind == 'constant':
            return coefficient(poly,added_width)+2*coefficient(poly,added_width-1)
        return sum(coefficient(poly,added_width-j) for j in range(kind+1))

    weighted = transformed(q)
    if period % 2 == 0:
        same,doubled = weighted,0
    else:
        same = coefficient(r,added_width) if kind == 'constant' else transformed(r)
        assert (weighted-same) % 2 == 0
        doubled = (weighted-same)//2
    return dict(period=period,same_period_cycles=same,doubled_period_cycles=doubled,
                total_cycles=same+doubled,total_states=period*weighted)


@dataclass(frozen=True,slots=True)
class PersistentExtension:
    base: tuple
    maximum: int
    phase: int
    extensions: int

    def __post_init__(self):
        base = catalan_tuple(self.base)
        object.__setattr__(self,'base',base)
        if any(type(x) is not int for x in (self.maximum,self.phase,self.extensions)):
            raise ValueError('integer maximum, phase and extension count are required')
        if not 1 <= self.maximum < len(base) or not 0 <= self.phase < 3 or self.extensions < 0:
            raise ValueError('invalid persistent extension parameters')
        if rightmost(base) != self.maximum-int(self.phase == 2):
            raise ValueError('the state does not have the supplied instantaneous phase')

    @property
    def width(self):
        return len(self.base)+self.extensions

    @property
    def last_position(self):
        return self.maximum+self.extensions-int(self.extensions%3 == (self.phase+1)%3)

    def coordinate(self,index):
        if type(index) is not int or not 0 <= index < self.width:
            raise ValueError('coordinate outside the symbolic extension')
        value = self.base[index] if index < len(self.base) else 0
        i,k = index-self.maximum,self.extensions
        if 1 <= i <= k:
            value += i%3 != (self.phase+1)%3
        if 0 <= i < k:
            value += (i+1)%3 == (self.phase+1)%3
        return value

    def materialize(self,max_width=1000000,work=None):
        if type(max_width) is not int or max_width < 1 or self.width > max_width:
            raise ValueError('symbolic extension exceeds the explicit output limit')
        charge(work,'extension_output_coordinates',self.width)
        return tuple(self.coordinate(i) for i in range(self.width))

    def terminal_visits(self,duration):
        """Conditional on the base retaining its asserted height pattern."""
        if type(duration) is not int or duration < 0:
            raise ValueError('a nonnegative integer duration is required')
        if self.maximum < len(self.base)-1:
            return 0
        offset = (self.extensions-1-self.phase)%3
        zeros = 0 if duration <= offset else 1+(duration-1-offset)//3
        return duration-zeros
