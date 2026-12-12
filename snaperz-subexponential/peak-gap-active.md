# A finite test for marker prefixes preserved by every positive append

Use a cut after j>=1 cells. An **active pull** occurs when the
isolated sweep of that prefix u ends in one and the next site
contains a positive pile a. Use the [binary code](peak-gap-code.md)
C(u) on admissible prefixes, those with every cell positive somewhere
on their isolated orbit. If u qualifies for an active pull its code
ends in one. Each code has exactly j ones at this cut.

Take any finite set V of such prefixes, all at the same j. Consider
the language of all admissible words z whose codes start with one
of the C(u), u in V.

**Theorem.** This language is closed under appending every positive
letter to z if and only if the next active pull from any u in V
again has prefix in V for every arriving pile a>=1. For each u,
the latter test needs only

    a = 1,..., length(C(u)) + j + 2.                         (1)

The first-return prefix, its elapsed time and the full schedule of
intermediate pushes are independent of every site after a. They
are eventually affine in a in the sense detailed below.

## 1. Retaining one bit after the cut

Start immediately after the active pull. In the prefix replace
the last entry of A u, which was one, by 1+a. The next site is
now zero. Retain its positivity bit e, initially zero. To advance,
sweep the j cells in isolation and read the resulting last entry c.

* At c>=2 decrease that entry by one and set e=1. Record a push.
* At c=1 and e=1 the current input is the next active pull.
* Otherwise use the isolated output unchanged and retain e.

Indeed an inactive boundary cannot change the positivity on the
right, and the next internal gate preserves head positivity.
These are the [coupled prefix rules](reset-coupling.md) with
zero-payload pulls skipped. To see termination, run the ordinary
width j+1 permutation from (u,a). It returns to its initial input.
No further sites are needed to follow the bit, so the first positive
return to any active pull is finite. If its prefix is v, the number
of recorded pushes is a+mass(u)-mass(v), the new last pile of this
short system.

## 2. Equivalence with positive append closure

In an ordinary trajectory, start a marker on any positive site whose
earlier prefix is admissible. It reaches the head, staying on positive
sites throughout by the [marker property](peak-gap-prefix.md). If
started at or beyond j, its crossing from j to j-1 therefore occurs
on an active pull. The earlier prefix z at the starting time has a
code beginning with C(u) exactly when the crossing prefix is u. The
reverse coding keeps the segment from that crossing through the
last marker step as its initial bits.

Suppose V passes the return test. Start with z in the language and
append a>0, then another positive site to support the second marker.
Use one marker at a and one to its right. Their positions remain
ordered since each site stays or falls by one under the common
effective occupancies. The second crosses the cut at or after the
first. Every active pull from the first crossing onward has prefix
in V. Thus z||a is still in the language.

Conversely start from u itself in V and append a. When the marker
just after a is followed, the first pull empties the site carrying
a and leaves the marker in place. The first subsequent push at the
cut sends a singleton into that empty site. It immediately pulls
the marker left onto site j. From there its next fall is precisely
the next active pull. Thus C(u||a) has the required beginning if
and only if that next active prefix belongs to V.

In particular, on a basin cycle and at a phase with last site at
least j, membership of the row's marker code in this prefix class
is equivalent to the orbit meeting one of the specified active
pulls. Indeed periodicity and closure then put every active pull
on the cycle in V. Distinct disjoint closed sets at a common cut
cannot occur on the same cycle.

## 3. Why finitely many pile sizes suffice

Put t=length(C(u)) and use the short system (u,a) with a>=t+j+1.
Follow the pile beginning at j toward the head under the marker
rules of the [two-sided path count](peak-gap-double.md). It falls
on the initial pull and then moves only toward the left or stays
in place. It loses at most one unit per tick, so it remains large
enough to keep all gate branches fixed for the first t+j ticks.
Increasing a simply increases this one pile by the same amount
throughout that interval. It reaches the head after t ticks.

If another active pull occurs before t+j, its prefix contains this
pile, since the pile left j at the first tick. That prefix therefore
varies by adding a constant multiple of one coordinate vector,
with coefficient one per added unit of a. A finite set V cannot
contain all those results.

Otherwise at time t+j the first j entries are positive and so
is the terminal site. The large head has pushed for j consecutive
ticks. Each push passes through the current positive run, extending
it by at least one whenever a zero remains. Increasing a by one
at this point inserts one further all-positive sweep. It transfers
one unit from the head to the terminal, leaving the same j-cell
prefix and terminal positivity as for the smaller a. The head
before that inserted sweep is at least two. The rest of the bit
computation is unchanged. Thus beyond the threshold each increment
of a leaves the return prefix fixed, adds one tick and inserts one
push at tick t+j, numbered from the starting pull at zero.

The two alternatives are distinguished by comparing the last two
prefixes in (1). Unequal values mean unbounded variation. Equal
values give a constant tail. This proves the test, including the
claim on schedules.

## 4. Examples

The [six all-one code prefixes](peak-gap-prefix.md) are the singleton
sets with C(u) consisting entirely of ones. Other singleton sets occur,
including

    C(u)=1011,       u=(1,2,1),
    C(u)=110111,     u=(1,2,0,2,0),
    C(u)=1111011,    u=(1,3,0,0,2,0).

An unbalanced singleton cannot meet an erodible cycle. The prefix
mass at successive active pulls is constant, and between them it
first increases by a then decreases by the intervening pushes.
Thus a positive initial excess would give permanent surplus at
this cut. The second and third examples are balanced.

There is also a two-element closed set at j=7 containing the
canonical active pull. Put

    X=(1,3,0,0,1,1,1)=U_7,      Y=(1,1,1,1,1,1,1).

From X the next prefix is Y with delay 13+a. From Y it is X with
delay 15+a. In both cases the a pushes are precisely the final
a ticks. For a finite certificate, apply the first section through
the bounds (1), 16 and 18 respectively. In each case t+j is one
after the first push, so the insertion rule proves the formulas
at all larger a.

In particular at width n>=8 the canonical lap starting at I^7 R_n
can be counted on a suffix of width n-7 with initial packed root.
Write P for the ordinary tail sweep in this paragraph only, and
E(a,w)=J^a(0,w) where J adds a head unit then sweeps. The successive
maps alternate

    E P^13,      E P^15,

with weights 13+a and 15+a respectively, a the current suffix head.
The starting pull clears a, the remaining tail evolves independently
until the first push, and the pushes implement the injections.
This gives a two-phase return. The [eight-zero reduction](unimodal-return-kernels.md)
already removes one additional site on the canonical lap.

[peak_gap_active.py](peak_gap_active.py) enumerates 1,1,1,2,1,3,4,7,
13,17,17,24 singleton closed sets by code length through twelve.
It uses literal sweeps inside the finite test. Run
`python -m unittest peak_gap_active_test` to check the short weighted
system, the append criterion, the two-phase example and the kernel
classification controls.
