# Reading a missing birth bit at a later discharge

Work in inverse time at even width. Use the [two missing masks](rank-mask-two-holes.md)
setup, with consecutive sites \(A,B,C,D\) starting at l. Observe
\(M_{l-2},M_{l-1},M_l\) and \(Y=M_{l+3}=S_C S_D\).
The first three recover \(S_A\) by a backward scan, with constant
boundary data. Here \(S\) denotes support. For each occupied run
of A write

* d for the **preceding** drop of A, g for birth, f for the
  current drop (the last occupied tick),
* z for the intervening vacancy count \(g-d-1\), a for the number
  of initial ticks before the first hit on \(M_l\), H for the
  pile at g,
* \(s=S_B(g)\) for the bit to recover.

All three times \(d,g,f\) are right ticks of A and C, on which
B is a left member of its pair. Exterior masks are zero.

The previous decoder needs a bit after a run with \(a=0,z\ge3\)
if the next run has positive wait. Pass to that next run and
continue as long as \(a=1\). Each such run passes its s unchanged
to the next. At \(a=0\) the bit is known from the hit. Thus an
unresolved chain has some number of runs with \(a=1\), possibly
none, and ends with a run with \(a\ge3\).

**Theorem.** A chain needs a bit only if **every** run on it,
including the last one, satisfies the following conditions.

1. \(Y=1\) throughout \([d,g+1]\).
2. At the first zero e of Y after \(g+1\), one has \(e+2\le f\)
   and \(Y(e+2)=1\).

In fact \(Y(e+1)=0\). Testing just the tick after e would give
the wrong answer. All these conditions use the same four observed
masks, including when the runs are very long.

## Reading a positive wait

Assume \(a>0\). The previous A drop has B empty. From \(d+1\)
through g, B keeps its support s because A is absent before g.
On the left ticks of C its support is Y. On the right ticks t
of C from \(d+2\) through g, if \(s=1\) then C is occupied
because B is a positive left member. Hence \(Y(t)=S_C(t+1)\).
If \(s=0\), C has constant support from \(d+1\) through \(g+1\).

Write \(y=Y(g+1)\). A different value on a left tick in that
interval forces \(s=1\). If all left values equal y but a right
value differs, then \(s=0\). It remains to examine constant Y
on \([d+1,g+1]\).

### Constant zero

Suppose \(a\ge3\). On the first two updates the A pile becomes
\(1+Hs\) and then \(2+Hs\). Indeed B is positive at \(g+1\)
since A is a positive left member. Now C is empty at \(g+1\),
so B drops there. At \(g+2\) A is still waiting, and at \(g+3\)
B is born with \(1+Hs\) particles. This run of B collides with
A from birth through its drop j, keeping that pile. It must
drop before A can drop. Find j as the first tick in
\(g+3,g+5,\ldots\) with \(Y(j)=0\), since on these ticks
C is a left member. On the drop B sends \(Hs\) to C, whose
support persists a further step because B is now empty. Thus
\[
                            s=Y(j+2).
\]

Suppose \(a=1\) and \(s=1\). Since C was empty at \(g-1\)
and A was absent, B has pile one at g. It keeps this one until
dropping at \(g+1\), giving \(Y(f+1)=0\) since \(f=g+2\).
Consequently \(Y(f+1)=1\) forces \(s=0\). Otherwise if the
bit remains unresolved, the next run starts its observation
interval at \(f+1\) with zero. This cannot lead to a whole
unresolved chain. The last run cannot have constant zero,
and a change to one would have resolved the bit.

### Constant one

Let e be the first zero after \(g+1\). It is a right tick of C,
at which C drops. Indeed B is positive at \(g+1\) and stays
positive while C is present. C cannot drop on a left tick.
B then drops at \(e+1\), and A remains positive at least
through \(e+2\). Hence \(e+2\le f\).

Since B is empty at d, C must already be occupied at d to
be present at \(d+1\). At e its pile is exactly
\[
               x_C(e)=1+x_C(d)S_D(d)+(g-d)(1-s).               \tag{1}
\]
The first term and product come from updating at d. Each tick
from \(d+1\) through g adds \(1-s\), then the pile stays fixed
until the drop. At \(e+1\) C is empty, giving
\[
       S_D(e+2)=S_D(e+1)=[x_C(e)>1]=(1-s)\lor Y(d).
\]
Also \(S_C(e+2)=S_C(e+3)=Y(e+3)\) since B is empty at
\(e+2\) and \(e+3\) is a left tick of C.

When \(s=1\), B was born at \(d+1\) and grew on every tick
through \(g-1\), since A was absent and C present. It therefore
has at least two particles at g, keeps them until dropping at
\(e+1\), and fills C. This gives the following rule.

* If \(Y(e+3)=0\), take \(s=0\).
* Otherwise \(Y(e+2)=(1-s)\lor Y(d)\). When \(Y(d)=0\)
  this determines s. The remaining case requires both
  \(Y(d)=Y(e+2)=1\).

This proves the two conditions. The [implementation](rank_mask_relay.py)
uses only Y and run data for each of the tests.

## Consequence for scores

Let R be the maximum number of complete chains passing both
tests in any factor of one full lap at any one site. One can
also count only chains on which the transmitted bit takes both
values among copies of the given observed factor with the
same boundary data. There is a constant number of chains cut
off by the factor boundaries. Use a constant number of additional
mask ticks and bits for the partial first and last runs, the
boundary passes and the backward support scan. All other runs
are decoded by the tests or by one supplied bit per retained
chain, propagation through the unit waits working in either
direction.

As in [two-mask interpolation](rank-mask-two-holes.md#a-score-consequence),
if F is the maximum joint ordinary mask score at distances three
through eight, the adjacent score is bounded by
\[
                        2^{2R}\operatorname{poly}(F).
\]
Indeed each of the two missing intervals at a graph vertex
costs at most \(O(2^R)\) choices. The two recovery steps require
only constant extra margins. For factors longer than a lap it
suffices to count a lap. The original mark can also be restricted
to the retained chains at their first birth. Neither version
bounds the growth of the remaining information.

## Checks and a local obstruction

The [tests](test_rank_mask_relay.py) check every native cycle
through width twelve at each site with vacancies. On packed
laps the counts below pool all sites, including the two possible
values on the surviving chains. Surviving means the rules leave
a choice, irrespective of how much other context is available.

| Width | Original candidate bits | Remaining zero | Remaining one |
|---:|---:|---:|---:|
| 36 | 4,731 | 0 | 0 |
| 38 | 1,801 | 0 | 0 |
| 40 | 2,941 | 1 | 0 |
| 42 | 29,364 | 12 | 31 |
| 44 | 4,934 | 4 | 2 |
| 46 | 4,466 | 2 | 2 |
| 48 | 18,054 | 11 | 3 |
| 50 | 60,922 | 36 | 50 |

There is genuine local ambiguity on **arbitrary** paired Catalan
starts at width 36. Take a head of 12, ten zero cells, one of
the following sixteen digits as consecutive piles, then nine zeros.

    1135110233001300
    1153110231020202

At \(l=16\) the four readings in the stated order, high bit first,
give the identical hexadecimal word on ticks zero through 21

    fd81751d91067d82312275

The singleton at tick four has pile three or one. The birth at
eight has wait three and s respectively one or zero. Y is one
from four through nine, zero twice, then one. This example
excludes deciding the bit from this observed window on the full
sector. It leaves open a larger window, a bound on ambiguity
over many chains, and a stronger rule on the packed lap.

    python3 -m pytest -q test_rank_mask_relay.py
    python3 rank_mask_relay.py 36 38 40 42 44 46 48 50
