# A complete period counter for the four-one prefix

For every a,c,d>=0, the ordinary orbit of

    H(a,c,d) = (1,1,1,1,a,c,d)

now has an exact primitive-period counter with cost polynomial in
log(M+2), including construction, where M=a+c+d+4. It also counts
terminal-one visits, head-one returns and Q visits. This completely
settles the b=1 part of Q(b,a,c)=(1,1,b,1,a,c,1).

The reduction has two parts. First, the positive return to a four-one
prefix is a finite piecewise affine map on (a,c,d). Second, its interior
consists of cycles of length one or three; the invariant complement has
only 26 interval charts on each fixed-mass shell. Weighted interval
components then sum the whole primitive cycle without tracing it.

The later [all-width adapter](prefix-four-return.md) identifies the
positive return with a conjugate of F_(7,5), including exact observation
transport. Its [eight-cell extension](eight-prefix-four-controller.md)
now computes positive first returns to a smaller core section; complete
period counting on that new section remains open.

```python
from seven_prefix_four_interval import count

assert count(1, 58, 1)['elapsed'] == 815
assert count(49, 10, 1)['elapsed'] == 6646

# Combine this complete family with the existing corner counter.
from seven_boundary_prefix_counter import count as count_Q

assert count_Q(1, 50, 9)['elapsed'] == 6646
```

The combined counter retains every previous answer for b>=2. At mass
64 it completes 1751 of 1830 Q sources: fourteen additional completions,
with all 1737 preceding complete answers retained. The remaining 79
return exact stopped passages. The growing-width canonical counting
problem remains open.

## 1. A bounded first-return construction

Write T for the positive head-one return on a six-coordinate tail.
The ordinary duration of a T step from z is z_0+1. The existing
injection-saturation identity computes this step and its terminal-one
count with bounded symbolic work, even when z_0 is unbounded.

**First-return theorem.** Starting at H(a,c,d), the next visit to H takes
two T steps when a=0 and four T steps when a>=1. No intervening ordinary
state lies in Q.

[seven_prefix_four_return.py](seven_prefix_four_return.py) proves the
theorem on the complete unbounded domain. Begin with the source box

    ((1,1),(1,1),(1,1),(0,infinity),(0,infinity),(0,infinity))

above physical head one. At each positive T endpoint, split off exactly
the states with first three tail coordinates one. On every remaining
box, exclude Q and apply another exact T transition, retaining its clock
and terminal observations. All branches finish by depth four. Every
depth-two branch has a=0, and every other branch has a>=1 and depth four.

There are 311 terminal pieces and 153 symbolic pre-states. Their boxes
are disjoint and have exact geometric mass one on N^3, so this is an
all-parameter certificate. Every endpoint coordinate is a source
coordinate plus a constant, or a constant. Clocks are affine; terminal
counts and head-one counts are constant on each piece.

The first-return claim also holds in ordinary time. Any H or Q visit
has head one, so it occurs among the T endpoints inspected by the
constructor. The ordinary terminal observations inside each T excursion
are counted separately and are not omitted.

Let F denote the resulting first-H return on triples. The ordinary sweep
is a permutation of each finite fixed-mass state space. Therefore F is
a permutation of the triples with a+c+d fixed. Every Q visit on an orbit
meeting H has b=1 and corresponds exactly to an F state with d=1.
Consequently the b=1 Q states form an invariant part of the Q return map;
a Q orbit with b>=2 cannot enter it.

## 2. The closed interior

On

    I = {a>=9, c>=15, d>=2},

the certified formula is

    F(a,c,d) = (c-6, d+13, a-7),
    ordinary clock = a+7,
    terminal-one visits = 1,
    head-one returns = 4.

This formula preserves I. In coordinates

    (u,v,w) = (a,c-6,d+7),

it is simply (u,v,w)->(v,w,u), with u,v,w>=9.

If u=v=w, one F step closes the ordinary orbit: its primitive period is
a+7, terminal count one and head-one count four. Otherwise the primitive
F period is three, and summing its clocks gives

    (a+7)+(c+1)+(d+14) = M+18.

The terminal count is three and the head-one count twelve. There are no
Q visits in either case because all three terminal coordinates are at
least two. An earlier ordinary return would also be an earlier H return,
so these periods are primitive.

Since I is an invariant union of complete F cycles, its complement E is
also invariant. Every Q(1,a,c)=H(a,c,1) belongs to E.

## 3. Twenty-six interval charts

Put S=M-4=a+c+d. Partition E by the first coordinate that fails its
interior inequality:

| Chart type | Fixed coordinate | Other requirements |
| --- | --- | --- |
| First | a=0,...,8 | c,d>=0 |
| Second | c=0,...,14 | a>=9, d>=0 |
| Third | d=0,1 | a>=9, c>=15 |

There are 9+15+2=26 possible charts. Fixing one coordinate leaves two
whose sum is fixed, so each nonempty chart is an integer interval. Its
coordinates have the form t, S-fixed-t and a constant. These charts are
disjoint and cover E. For S>=26 their total number of states is
26S-299; for smaller S it is (S+1)(S+2)/2.

Intersect a chart with the 311 source boxes and split by destination
chart. All tests are affine inequalities in t, hence produce intervals.
The destination parameter has slope -1, 0 or 1. On a nonsingleton source
interval its slope cannot be zero: fixing the target chart and its free
parameter would fix the entire endpoint, contradicting injectivity.
Thus every nonsingleton return piece is an interval translation or
reflection. Singletons can be represented as translations too.

The compiler checks that source intervals and image intervals each
partition the entire ranked model. This also checks mass-shell closure
and injectivity for the supplied binary mass. The all-mass argument
above explains why these checks succeed; no finite census substitutes
for it.

## 4. Exact weights and complexity

Put the elapsed clock, terminal-one count and head-one count on each
source vertex. Split at d=1 to add a Q indicator. Its cycle sum equals
the number of positive Q arrivals. All Q states here have b=1<18, so
the Q count is also the Sigma_18 count. An additional unit weight counts
H returns internally.

The undirected interval component of the query is exactly its F cycle,
because F is a permutation. The existing
[polynomial interval counter](polynomial-interval-orbits.md) sums the
weights on this component. The resulting ordinary clock is primitive:
the H returns are positive first returns and a repeated ordinary source
would repeat the source H state.

Construction iterates over 26 charts, 311 native boxes, 26 destination
charts and at most three pieces for the Q indicator. Thus it has a fixed
upper bound of 26*311*26*3 pieces, independent of M. The observed large
models have 217 pieces, but this smaller number is not needed for the
complexity proof. All endpoints and affine coefficients have O(log(M+2))
bits. The interval engine therefore gives polynomial bit cost in
log(M+2), including cold native construction and model construction.

There is also an unconditional quadratic period bound for this family.
E has at most 26(S+1) states, and each H return contains at most four
head-one excursions, each of duration at most M. Hence

    p(H(a,c,d)) <= 104 M(M-3)

on E. The interior periods obey this bound as well. This is a bound at
fixed width seven with varying mass; it is not a statement about p_n as
the canonical width n grows.

## 5. Validation and remaining work

The [audit](results/seven-prefix-four.json) checks every native rule by
ordinary sweeps and independently by numerical head-one returns with
free coordinates increased by multiples of 2^1000. It checks all 8216 ranked boundary states across suffix
masses zero through 35, then 407 complete ordinary cycles, including all
sixty b=1 Q sources at total mass 64. The ordinary controls use 281340
sweeps and 1688040 local gates.

The combined counter checks all 1830 mass-64 Q sources against the
preceding counter, with independent ordinary cycles for the b=1 branch.
It retains 1737 complete answers and adds fourteen. Outside b=1 the
dispatch is exactly the preceding implementation.

For the separated subfamily H(0,c,1), six binary residue classes agree
with the independent formula lcm(6,c+1). Two formerly unresolved shapes
also have complete binary counts:

| Source | Parameter bits | Period bits | Q visits | Interval rounds |
| --- | ---: | ---: | ---: | ---: |
| H(1,58+360*2^1000,1) | 1009 | 2015 | 1 | 43 |
| H(50+360*2^1000,9,1) | 1009 | 2018 | 9 | 109 |

Each uses 26 charts and 217 pieces. Their evidence is the certified
interval-component calculation plus an independently computed first-H
phase comparison, not an ordinary replay of the enormous orbit.

Forty-two related tests pass. The new result is a complete induced family,
not a new branch cap or a fitted transfer. The next questions are whether
the remaining b>=2 stops admit another such invariant section, and
whether a comparable family of return maps can close as width grows.
Neither question is settled here.

```sh
python seven_prefix_four_audit.py
python -m unittest test_seven_prefix_four test_seven_boundary_separated \
  test_seven_boundary_corner_transfers test_seven_boundary_three_extension \
  test_seven_boundary_three_transfer test_seven_boundary_corner \
  test_seven_boundary_threshold test_seven_boundary_interval -q
```
