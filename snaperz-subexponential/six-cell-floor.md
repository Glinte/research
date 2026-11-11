# A six-cell invariant gives an additional exact power factorization

A bounded prefix search on a costly native power query found a stronger
height floor than the two known colors supplied. The mass bound can be
removed entirely. A fixed set of 114 categories of the first six cells
is closed under every compatible boundary update, at arbitrary width
and occupancy. Its membership is a conserved bit on the native even
sectors. Every member satisfies H_5,H_6>=5 throughout its orbit.

This constructs additional permanent cuts and an exact ordinary power
factorization. In particular, a saved 26-cell request that the joint
color floor could not split becomes independent 24-cell and 2-cell
requests. Neither factor is supplied with an endpoint or a period.

## 1. The invariant and its finite description

Write H_k=sum_(i=1..k)(x_i-1), with one-based indices. The native domain
is the even-width Catalan states in S_0 union S_1: S_0 has aligned good
pairs; S_1 has positive even head, terminal zero and staggered good pairs.
A good pair is (0,even) or (odd,odd). One sweep exchanges the sectors.

Normalize an occupancy by

    c(a) = a                    for 0<=a<=4,
           5                    for odd a>=5,
           6                    for even a>=6.

Let P be the 114 six-tuples in `six_cell_floor.PATTERNS`, equivalently
the finite reachable set constructed below from (3,3,3,1,0,2). Define

    rho(x) = [ (c(x_1),...,c(x_6)) belongs to P ],

with rho=0 on shorter words. This is a constant-size local predicate;
validating the promised native/Catalan domain is a separate task.

**Theorem.** For every native Catalan state, rho(Ax)=rho(x). If rho=1,
then chi=eta=1 and, throughout the full orbit,

    (H_1,H_2,H_3,H_4,H_5,H_6) >= (0,2,3,3,5,5).          (1)

The bit carries information beyond chi and eta. At width twelve the
two S_0 states

    (3,3,3,1,0,2,0,0,0,0,0,0),
    (1,3,3,1,0,0,0,0,1,1,1,1)

both have chi=eta=1, but their rho values are one and zero respectively.
The first has primitive period twenty by direct scalar verification.
No native state of width less than twelve has rho=1: (1) already
requires mass at least eleven, and native widths are even.

This does not contradict the earlier low-degree feature search. That
search used a different feature family and the full Catalan domain;
rho distinguishes higher occupancies and its theorem uses the native
promise. In particular, no full-Catalan invariance is asserted here.

## 2. Why the finite certificate covers unbounded occupancies

Only the first seven old occupancies affect the first six new ones.
Just before its own gate, a coordinate is either unchanged from its
old value, incremented by one, or reset to zero by the preceding gate.
The gate branches on zero, one, or at least two. Its output coordinate
is therefore zero, an original occupancy with an offset in {-1,0,1},
or its original right neighbor plus one. It never adds two unbounded
original occupancies. Branch decisions distinguish only the small
values zero and one and the incoming update type.

For each category-5 coordinate, representatives 5 and 7 cover every
normalized output: decrementing 5 crosses to the exact value 4, whereas
decrementing any odd value at least 7 stays in category 6. For category
6, representatives 6 and 8 suffice as well. Thus representatives

    a              if a<=4,
    a or a+2       if a is category 5 or 6

simultaneously cover the categories of every possible offset -1,0,1.
The boundary coordinate need only range over 0,...,8. Native pair
compatibility uses zero and parity, which these replacements preserve.
Every source in P has nonnegative prefix heights and H_6>=5; appending
any nonnegative boundary value still leaves H_7>=4. No admissible
boundary is lost to an assumed higher floor or an occupancy/mass cap.

The independent constructor starts at (3,3,3,1,0,2), enumerates these
representatives and every native-compatible boundary, applies the scalar
gate implementation, and inserts the normalized first six outputs.
It terminates with:

* 114 vertices and 171 distinct directed edges;
* 2,745 boundary trials, of which 1,405 are compatible;
* 1,405 scalar sweeps and 8,430 scalar gates;
* all vertices in one strongly connected component;
* coordinatewise minimum prefix heights (0,2,3,3,5,5).

The constructed set is compared with the production table only after
the search finishes. The artifact retains every vertex and directed
edge, with representative multiplicities and a separate construction
ledger. Node/trial caps abort without producing a complete certificate.
The algorithm never enumerates a physical period to construct P.

The representative lemma makes forward closure valid for all physical
native states, not merely the enumerated small integers. At each fixed
width the native domain is finite and A permutes it. A forward-closed
subset of a finite permutation domain is a union of entire cycles, so
membership in P is conserved in both directions. This proves the rho
theorem. Checking the minimum representative in each category proves
(1), since larger representatives only increase the static heights.

## 3. Exact endpoint and observation reduction

For rho=1 let m_h be the first cut k>=6 with H_k=h, for h=4,3,2,1,0.
These cuts exist because H_6>=5, H_n=0, and height falls by at most one
per cell. The height-locality lemma from the
[joint-floor theorem](color-floor-profiles.md#2-permanent-crossings-of-each-lower-height)
shows that all five cuts are permanent, x_(m_h)=0, and m_h=h mod 2.
It applies starting at the all-time lower bound at cut six just as it
previously applied at cut three.

Put

    q = x[:m_4],            u = q || 0000,
    y_j = x[m_j:m_(j-1)-1], j=4,3,2,1,
    z = x[m_0:].

All nonempty factors are ordinary native Catalan words. Their widths
sum to n. The same inactive-gate proof gives, at every t>=0,

    A^t(x) = A^t(u)[:-4]
             || A^t(y_4) || 0 || A^t(y_3) || 0
             || A^t(y_2) || 0 || A^t(y_1) || 0 || A^t(z). (2)

The leading factor's four padding zeros remain fixed, so removing them
does not lose information. Periods combine by lcm, but computing the
factor periods remains a task. For a supplied power horizon, (2)
preserves the endpoint and clock exactly.

The first four heights in (1) also prevent extra balanced prefixes
before m_0. Only an initial singleton marker can occur there, and its
deletion time is one. Markers at k>=m_0 use z's marker k-m_0; terminal
visits also come entirely from z. If z is empty, they are zero. Thus
the reduction preserves the full recursive profile, including exact
terminal-visit parity, rather than just a static decomposition.

For the actual width-26 input

    (3,3,3,1,0,2,0,4,5,1,1,1,0,0,0,0,0,0,0,0,0,2,0,0,0,0),

the cuts (m_4,m_3,m_2,m_1,m_0) are (20,21,24,25,26), giving widths
(24,0,2,0,0,0). The earlier color floor had widths (26,0,0,0).

The implementation charges the fixed table's 114 entries and 684
coordinates once per relevant engine, every six-coordinate lookup,
the height scan, factor construction, all recursive queries and joins.
There is no per-query graph search or uncharged supplied endpoint.
The table is constant storage; it is separate from the engine's
variable retained-record cap. Selected operations remain an explicit
ledger, not a complete bit-complexity or resident-memory measure.

## 4. Matched audit: a local saving does not improve total work

The complete transition audit enumerates 226,386 Catalan inputs at even
widths two through twelve, including all 3,544 native states. It checks
rho conservation on every native state and the exact factor join on
all positive inputs. Exactly twenty positive states occur, all at width
twelve. Twenty-one tests with related suites pass, including the finite
graph reconstruction, explicit cap failures, larger occupancies, both
power-cache modes, marker events and the actual width-26 power.

The matched counter audit reuses the original caps, cut policies, 2,055
small states through width eight, four power horizons, 35 canonical
attempts, three hard codes and three huge powers. All 33 completed
canonical counts and all hard codes match independent references. The
two incomplete width-69 attempts return no period.

On the isolated 435-step width-26 query, selected work falls from 49,605
to 47,349, including the new table's initialization and both engines'
explicit plan inspection. This is a real endpoint-construction saving.
It does not persist as a reduction of total work on the saved jobs:

| Hard code width | Previous joint-floor ops | Six-cell ops | Level-five splits |
|---:|---:|---:|---:|
| 50 | 39,844,586 | 39,863,524 | 424 |
| 42 | 6,389,224 | 6,391,417 | 33 |
| 48 | 6,257,933 | 6,260,248 | 35 |

Across these jobs, literal gate work falls from 11,858,496 to 11,841,848
(0.140%). Selected work rises from 52,491,743 to 52,515,189 (0.0447%),
and literal sweeps rise from 435,269 to 435,385. There are 492 new
level-five splits, but recognition, additional small factors and
changed recursive work absorb the small gate saving. This variant is
an experimental transformation, not a replacement recommendation.

| Complete canonical counter | Previous joint-floor ops | Six-cell ops |
|---|---:|---:|
| n=35, largest | 15,987,652 | 15,988,485 |
| n=50, largest | 49,069,893 | 49,085,168 |
| n=50, balanced | 45,794,933 | 45,808,243 |

At n=69 the largest-cut run hits the 200,000-record cap at outer clock
68, after 1,854,112 literal sweeps and 225,469,774 selected operations.
The balanced run hits the two-million-sweep cap at outer clock 439,841,
after 294,027,318 selected operations. These are capped computations,
not completed counters or evidence of asymptotic progress.

The fresh matched references cost 1,689,559 sweeps and 55,860,809 gates;
the separate native-transition and representative-power checks cost
5,304 sweeps and 80,960 gates. The finite graph's work is recorded
separately above. The audit stores source and fixture hashes; final
unit-test validation also checks the stated primitive twenty-cycle.

## 5. Scope and next structural question

This is a new all-width invariant and an exact additional reduction on
a hard input. It does not give a uniform width contraction: the leading
factor u can still have the whole source width. A fixed six-cell table
alone supplies no subexponential recurrence.

The structural question is whether the closed prefix family comes from
a parameterized local identity with height as a parameter. Such a rule
would need a controlled construction size and a bound on the resulting
power queries. Merely collecting larger finite pattern tables would not
establish that. The current finite invariant is useful both as a proved
Snaperz result and as a tested transformation; the general counting
objective remains open.

Implementation: [six_cell_floor.py](six_cell_floor.py).
Independent constructor: [six_cell_certificate.py](six_cell_certificate.py).
Reproduction: `python six_cell_audit.py`.
Evidence: [results/six-cell-floor.json](results/six-cell-floor.json).
