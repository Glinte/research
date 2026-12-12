# A sharp height threshold for critical rings

Consider the periodic-boundary inverse Snaperz rule F at mass equal to
width N. Normalize its cumulative height to minimum zero, as in the
[parking theorem](ring-parking.md). Write R(x) for its maximum height.

**Computer-assisted theorem, for every width.** If R(F^t x)<=2 for all
t>=0, then the eventual primitive period is **1, 3, or 10**. For periods
3 and 10 the preperiod is at most five; for period one it is at most
fifteen and the final state is all ones. Every such state can be
recognized, or rejected, in at most eighteen literal ring sweeps.

Consequently this entire class has exact long powers and occupancy-one
counts in O(N) coordinate work plus arithmetic on the binary time T.
A straightforward bit bound is O(N log(N+2)+log(T+2)).
The constructor stores at most eighteen states. The graph certificate
below is fixed, independent of N and T; queries do not build it.

The threshold is sharp: height three already permits primitive periods
3N-8 for every N>=5, via the existing silent traveling waves. This
does not imply that all height-three states are difficult to count:
the wave family itself has exact arithmetic long powers.

These are ring results. The canonical ordinary sweep has a pinned
boundary and is a different map. Its general pulse count remains open.

The [canonical embedding follow-up](critical-canonical-embedding.md)
shows why the persistent height promise is essential: two critical-ring
families with initial height exactly two already recover the full
canonical period and pulse count. Their later heights grow with n.

## 1. Use the unnormalized local height rule

For a height sequence h with h_(i-1)-h_i<=1, put

    x_i=1+h_i-h_(i-1).

The unnormalized height update J follows from the current identity:

    J(a,b,c) = b,     if a=b+1;
               a,     if a!=b+1 and b=c+1;
               b+1,   otherwise.                         (1)

Here (a,b,c)=(h_(i-1),h_i,h_(i+1)). Illegal downward slopes are rejected.
On a nonconstant ring, the minimum of h is preserved by J. On a
constant height h=a, J h=a+1. This is precisely the all-one exception
in the normalized parking update. Thus a normalized critical ring
trajectory lifts to J until it reaches all ones.

We classify spatially periodic words over {0,1,2} whose **unnormalized**
J trajectory stays in that alphabet. The distinction matters: constant
heights leave this alphabet after at most three steps, even though their
occupancy configuration is fixed.

## 2. A finite graph proof of the infinite-time condition

A graph edge labelled a emits a height value a. All vertices are allowed
starting points. A periodic input word is admitted when its infinite
repetition labels an infinite path. The graph path can have a period
which is a multiple of the input word's period.

Start with the graph for legal downward slopes. Repeatedly take a
preimage under (1), restricting input heights to {0,1,2}. If the current
graph has a vertex q and transition q --d--> q', the preimage has

    (q,a,b) --c--> (q',b,c)  iff  d=J(a,b,c).            (2)

The output labels describe J h, with a harmless spatial shift. Thus
the depth-t graph describes words which survive t updates in the height
alphabet, including the initial row.

After each preimage operation apply two exact reductions:

1. Remove edges between different strongly connected components, and
   vertices on no cycle. This preserves every closed walk.
2. Merge vertices with the same deterministic follower language. Begin
   with one partition and refine by the three labelled transitions,
   including missing transitions, until it stabilizes. The implementation
   checks that the resulting quotient transitions are well defined.

The second reduction preserves periodic label sequences too. Every
finite prefix readable from a quotient class is readable from any
representative. An admitted infinite periodic sequence therefore has
an infinite lift in the original finite graph; some repeated graph
state and input phase give a closed walk there. This also explains
why a single traversal of the input word need not close its lift.

These operations are implemented in
[height_two_certificate.py](height_two_certificate.py). The complete
construction has the following vertex counts at depths 0 through 18:

    2, 2, 4, 7, 14, 27, 39, 67, 105, 156,
    212, 265, 312, 361, 372, 290, 217, 155, 74.

At depth eighteen the graph has 74 vertices and 80 edges. Its next
preimage, after those same exact reductions, is **the identical labelled
graph**. This finite equality proves stability, not an extrapolation
from the first eighteen depths. A periodic word surviving eighteen
updates consequently survives forever.

## 3. Check the surviving components

The fixed graph has thirteen strongly connected components:

- One component has ten vertices and sixteen edges. All of its 347
  paths of length seven satisfy J^3(h)_0=h_0. These finite local cones
  prove J^3 h=h on the entire component, including nonperiodic spatial
  sequences.
- The other twelve components are simple directed cycles, with spatial
  periods at most ten. The following table lists one emitted word from
  each component and the exact J orbit calculation.

| Height word | Preperiod | Primitive temporal period |
| --- | ---: | ---: |
| 21100 | 1 | 10 |
| 21000 | 0 | 10 |
| 11010 | 0 | 10 |
| 2101100010 | 0 | 10 |
| 1000 | 1 | 3 |
| 21010010 | 2 | 3 |
| 211100 | 5 | 3 |
| 210101 | 4 | 3 |
| 211000 | 3 | 3 |
| 110 | 2 | 3 |
| 210 | 1 | 3 |
| 100 | 0 | 3 |

Translations of these words and their repetitions obey the same
identities. A closed graph walk stays in one component. Therefore
every periodic word in the fixed graph has preperiod at most five
and eventual period three or ten. A bounded periodic height cannot
be fixed by J: at a spatial minimum preceded by another minimum
equation (1) increases it; if there is no such pair, a minimum followed
by a rise also forces a change. Alternatively the finite component
checks rule out period one directly.

If a normalized ring reaches all ones at time a without having exceeded
height two, its unnormalized height is constant zero at time a, one
at a+1, two at a+2, and three at a+3. If a>=16, its initial word would
survive eighteen steps, contradicting the fixed-graph conclusion.
Hence a<=15. For any other trajectory that has not exited by time
eighteen, the preceding classification gives a repeated state by time
5+10=15. This proves the recognition bound and the theorem.

All three periods occur: all ones has period one; (0,1,2) has period
three; the height word 21000 gives occupancy word (3,0,0,1,1) of period
ten. The preperiod-five bound is attained by height word 211100.
The bound fifteen for absorption is sufficient, not claimed optimal.

## 4. Height three has unbounded periods

The existing wave W_N(t) has period 3N-8 and a permanently zero final
cell. That cell makes its ring closing flux zero, so its ordinary
inverse orbit is also a ring orbit with the same period.

Every background B_(k,s) has prefix heights between zero and two.
In the wave formula, the single extra unit raises subsequent heights
by one. During the outbound splice, the prefix agrees with one
background phase, and the suffix heights agree with the other phase
plus one: the two prefix masses at the splice differ by exactly one.
Thus every phase has height at most three. The phase with a leading
occupancy four attains height three. This proves the claimed sharp
threshold at every N>=5 using the existing all-width wave formula.

## 5. Consequence for stationary bulk laws

The graph also treats a restricted critical-density bulk class. Suppose
there is a jointly space/time stationary height process h_i in {0,1,2}
with legal downward slopes, evolving by J, and x_i=1+h_i-h_(i-1).
Then E x_i=1 and **J^30 h=h almost surely**, so its occupancy process
has zero temporal entropy.

To justify the graph reductions for a stationary spatial law, lift it
to a stationary measure on graph paths. Such a lift exists: take any
lift and average its spatial translates, then take a subsequential
limit in the compact finite-alphabet path space. An invariant path
measure puts no mass on edges between strongly connected components,
since every such edge can be crossed only finitely often. All the
successive graph reductions therefore preserve the law. On the final
graph, every component has period dividing thirty after at most five
updates. Time stationarity removes that transient, proving the claim.

This assumption is a bound on a height lift, not merely an occupancy
bound or an average-density condition. The critical geometric product
law has unbounded spatial height fluctuations and is not covered.
At density one the [geometric law](critical-records.md) has zero time
entropy, while [mixing laws of height three](height-three-shift.md)
can have positive time entropy.

## 6. Exact queries and proof scope

[height_two_rings.py](height_two_rings.py) constructs the bounded orbit,
then answers long-time endpoints and occupancy-one counts at any site.
Counts use source times 0,...,T-1. They are ring observations, not the
canonical physical pulse count. Invalid mass is an error; a valid state
whose trajectory exceeds height two returns a rejection.

The all-width conclusion is computer-assisted: its finite certificate
is the explicit graph fixed point, the 347 local identities, and the
twelve small periodic controls. Independent finite rings test the
implementation, while the graph-language proof explains why the
certificate covers widths beyond those enumerated.

## 7. Independent audit

Six dedicated tests and all 43 related tests pass. The
[saved audit](results/height-two-rings.json) contains the full 74-vertex
graph, every construction round, the 347 local-cone checks and all
83 states in the twelve small temporal controls.

Separately, all 159570 normalized height words with maximum at most
two through width twelve are compared against ordinary inverse gates
on three repeated copies. That reference has no eighteen-sweep cutoff.
Together with 14352 height-three wave phases and the large control,
the audit charges 312219 reference sweeps and 13629759 inverse gates.
Constructor work is recorded separately.

A 100065-cell concatenation of three different silent blocks is
recognized in three ring sweeps. Exact endpoint and occupancy-one
queries use a 3322-bit time. Eleven source hashes accompany the report.
Reproduce the certificate and census from this directory with

```sh
python height_two_audit.py
python -m unittest test_height_two_rings test_ring_parking test_ring_dynamics test_ring_transport test_bounded_three test_bounded_four_wave test_bulk_entropy -q
```
