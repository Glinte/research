# All erodible period-21 states: a finite normal form and affine completion clocks

Let E_21(n) count width-n Catalan states which are erased by G and fixed
by the ordinary sweep A^21. Include the empty state at width zero.
Every member of width greater than one has primitive ordinary period 21.
This note gives a computer-assisted classification at **every width**,
including exact counts, compressed states and full completion queries.
The canonical subexponential counting objective remains open.

The subsequent [contact-lattice classification](period21-contact-torsion.md)
finds exactly ten torsion cycles in this complete catalogue, including
full-rank modular relations at width 17. A common unit minor determines
the contact quotient of every repeated family at once.

## The classification

There are a common ten-particle history B, a common 21-particle history W,
and exactly 92 finite right contexts C_j such that the unbounded part is

    B W^k C_j,     0 <= j < 92, k >= 0,

together with its 21 temporal phases. Each C_j has between four and 49
particles. These are words of complete particle profiles, not generally
concatenations of occupancy vectors. The [certificate](results/period21-normal-form-certificate.json)
specifies every profile, join requirement, edge phase and path.

The remaining states are the singleton, the empty state, and 66 ordinary
21-cycles at widths at most 38. This is a disjoint decomposition: every
state has exactly one catalogue description including its temporal phase.
The finite exceptions are paths avoiding the chosen loop edge; no claim
is made that they cannot be extended by another choice of insertion site.

Consequently every member at width at least 60 contains a removable copy
of the same complete 21-particle loop. Deleting that copy preserves an
erodible, ordinary period-21 history. The finite seed widths range from
14 to 59.

## Complete counting formula

For n >= 35, the number of ordinary cycles is the following function of
n modulo 21. Multiply by 21 for the number of states:

```
residue:  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20
cycles:   2  4  6  6  2  3  3 10  9  5  7  3  8  4  2  3  3  7  2  3  0
```

For widths zero through 34, the complete state counts are:

```
n =  0.. 6:   1,   1,   0,   0,   0,   0,   0
n =  7..13:   0,   0,  21,  21,   0,   0,   0
n = 14..20:  21,  21,   0,  84,  63,  42,  42
n = 21..27:  21,  63,  84, 147,  84,  63,  63
n = 28..34: 126, 252, 147, 105,  63, 168, 126
```

Thus E_21(n+21)=E_21(n) for every n>=35. The starting point is sharp:
E_21(34)=126 while E_21(55)=84. At most **252 states**, or twelve
nontrivial ordinary cycles, occur at any width; the bound is attained
at width 29. Eventually there are at most ten cycles per width.

Equivalently, the exact generating function is

    sum E_21(n) z^n = F(z) + G(z)/(1-z^21).

The certificate stores the dense coefficients. F has degree 38,
F(1)=1388=2+21*66, while G has degree 59 and G(1)=1932=21*92.
All their coefficients are nonnegative. The combined numerator
N=(1-z^21)F+G has degree 55 and coefficient -42 at degree 55.
Taking coefficients in (1-z^21)E=N proves the exact periodicity threshold;
it does not extrapolate a finite list of counts.

## Why the finite computation proves every width

The [particle transfer theorem](particle-contact-transfer.md) gives a
bijection between accepted raw paths and ordinary erodible histories.
At temporal period 21 the completed rotation quotient has 48,560
frontiers and 48,742 edge positions. Retaining precisely the vertices
from which an accepting boundary is reachable leaves 156 vertices and
162 edges. All were initially reachable from the first-particle frontier.

Remove the edge 3586 -> 5152. The remaining successful graph is acyclic.
It has exactly one path from 5152 back to 3586, of twenty edges, and one
path from the initial vertex to 3586, of nine edges. Therefore the only
directed cycle is the 21-edge loop closed by the removed edge. There
are 92 paths from 5152 to an accepting boundary in the cut graph and
67 accepting paths from the initial vertex which avoid the cut.

Every accepted path either avoids the cut entirely, or decomposes
uniquely at its cut crossings: the common head, zero or more complete
loops, then one of the 92 final exits. The 67 cut-free paths consist of
the singleton path and the 66 exceptional cycles. Counting the initial
particle gives head length ten and loop length 21, with the exit paths
counted as their target-particle words.

There is exactly one nonunit edge: 0 -> 1125 has multiplicity 21. It
supplies global temporal phase. All nontrivial accepted paths traverse
it once, and all other successful edges have multiplicity one. The
height profile at vertex 1125 has primitive period 21 (the possible
proper divisors 1, 3 and 7 are excluded). Hence its 21 choices are
distinct states on one ordinary cycle, rather than independent hidden
branches. This also excludes primitive periods 3 and 7 everywhere in
the catalogue.

Rotational normalization is not silently discarded. If normalization
rotates a raw child by s and its actual parent has offset a, the actual
child has offset a-s modulo 21. Re-enumerating every raw successful edge
recovers these offsets. The full loop has total offset zero; its ending
frontier equals its incoming frontier, including the join requirements.
The [context-capable pump compiler](particle-pump-completion.md) verifies
the local rules on B W C_j and proves validity for every repetition k.
The final context supplies the ordinary right boundary even when the
interior loop boundary itself requires a neighbour.

The small certificate alone proves consistency of its listed families.
**Completeness uses the fresh full-graph enumeration**, reverse trimming,
and exact path decomposition. The audit performs all of these operations
without using a capped or partial graph as a classification.

## The general one-edge transfer identity

The auxiliary [transfer module](single_loop_transfer.py) works on any
completed weighted particle graph for which removal of one edge makes
the successful graph acyclic. Write the cut edge as u -> v with weight w.
Let L(z) count cut-free paths from the root to u, C(z) paths from v to u,
and T(z) paths from v to any accepting vertex, with edges counted by z.
If F counts accepted paths avoiding the cut, including the empty state,
then the complete series is

    F(z) + z^2 w L(z) T(z) / (1 - z w C(z)).

Each walk is split at successive cut crossings. The initial factor z
counts the first particle, and the other factor z counts the first cut
edge. Every further excursion contributes z w C(z). This proves the
formula directly, including multiplicities. At period 21, z w C(z)=z^21.

This is a specialization of the standard weighted transfer-matrix
method; see Stanley, [Enumerative Combinatorics, volume 1, section 4.7](https://math.mit.edu/~rstan/ec/ec1.pdf).
Eventual periodicity here depends on the **unit monomial** return
polynomial. A finite graph in general can have exponentially growing
coefficients. The tests include both a weighted loop with exponential
counts and two distinct return lengths requiring a genuine recurrence.
The implementation tries edges of a discovered cycle until the cut is
acyclic; failed attempts count against its work cap.

## Exact completion: one reset phase and 63 sweeps per repetition

The common temporal origin is fixed by choosing zero offset at the
21-way first edge. All phases below refer to that origin.

For each particle height profile h, let Q_h(t) be the phase of its
strictly positive next contact h=1. Removing particles from right to
left composes these maps, retaining the positive waiting times. This is
the balanced-prefix coupling used by the completion compiler; intermediate
prefix profiles need not themselves be closed ordinary histories.

Finite exact compilation gives:

* Every right context C_j sends every starting phase to phase 8. Write
  d_j(t) for its waiting time from phase t.
* The block W sends every starting phase to phase 8, with clock
  D_W(t)=71-t+21[t>=10]. In particular D_W(8)=63.
* The head B has formal completion clock D_B(t)=34-t+21[t>=10],
  always ending at phase 13. In particular D_B(8)=26.

It follows for every j,k,t that

    H_j,k(t) = d_j(t) + 63k + 26,
    completion endpoint = (j, k, phase 13).

Here the endpoint is the original-width ordinary state after H sweeps;
it is not the empty erasure state. If v_j is the terminal-one count in
one ordinary period, then the post-sweep terminal count satisfies

    V_j,k(t) = V_j,0(t) + 3k v_j.

Thus deleting one repeated block reduces the full completion clock by
exactly 63 and its terminal count by 3v_j, preserving the endpoint phase.
At phase 13 the completion winding is 3k+w_j, where the 92 base windings
w_j have multiplicities {2:6, 3:5, 4:16, 5:1, 6:18, 7:24, 8:19, 9:3}.

All 66 exceptional cycles also have a one-state completion image:
33 end at phase 8 and 33 at phase 13. Therefore **every nontrivial
erodible ordinary 21-cycle has a one-state completion image**.

## Connection with synchronization, and a smaller certificate

The phase maps Q_h are letters of a finite deterministic automaton on
21 phases. A product sending every phase to the same phase is a reset
word, in the standard terminology of [synchronizing automata](https://www.mathnet.ru/eng/rm10005).
Our maps carry waiting-time weights as well. This identifies an exact
mathematical connection, without requiring a conjectural bound on reset
lengths or ignoring those weights.

There is a useful general lemma at any temporal period: if the first m
particle contact maps, composed in erasure order, send all phases to c,
then every compatible erodible full history with that left prefix has
completion phase c. All particles to its right only determine the phase
entering that fixed composition. They cannot change its constant output.

In the present catalogue, only **three synchronizing left prefixes**
are needed. Two have nine particles and reset to phase 8; one has seven
particles and resets to phase 13. Every nontrivial accepted history
starts with one of them. The audit records their exact frontier paths.
For the seven-particle prefix shared by all 92 families, image sizes
after including successive left-prefix particles are

    21, 8, 4, 3, 3, 2, 1.

This explains the one-state completion image through a short boundary
certificate. The full normal form is still needed for completeness,
counts and the 63k clock. A useful next question is whether similarly
short synchronizing contact descriptions can be constructed without
first discovering the entire ordinary temporal history.

## Implementation, cost and verification

`period21_normal_form.catalogue()` loads and compiles the fixed certificate.
`count(n)` gives exact state counts; `unrank(n,r)` selects a state in
catalogue order; `power` and `completion` return compressed endpoints,
elapsed time, terminal count and parity. Random access reads an occupancy
without expansion. Explicit materialization is linear in width and has a
separate allocation cap. Catalogue order is not lexicographic order.

Once this fixed-period certificate has been constructed, count, selection,
random access and completion require only a fixed number of operations
on O(log(n+1))-bit integers. Arbitrary power queries also depend on the
bit length of their elapsed-time argument. This is a fixed-period query
result, with a separately paid construction, not a canonical counter.

The graph construction costs 9,355,090 selected operations; extracting
the series costs 50,100, raw phase recovery costs 1,968,318, and compiling
the 92 general pump certificates costs 849,807. These ledgers count the
named operations, not every Python or bit operation. The complete
[audit report](results/period21-normal-form.json) also records independent
simulation work and source hashes.

Verification completed:

* 25 related tests pass, including weighted-transfer counterexamples,
  every right context, exact powers, and comparison of affine completion
  with the general weighted compiler at k=10^100 and all phases.
* 7,184 completion queries agree with independent erasure and full-width
  marker simulation: all exceptional phases and all 92 families at
  k=0,1,2.
* All counts through width 140 agree with weighted paths in the full
  graph. Independent scalar cycles decode 11,531 distinct states there;
  catalogue unranking has no collisions and covers those same states.
* All 42 states at width 14+21*10^100 admit compressed completion queries.
  For rank zero, H=63*10^100+34, terminal visits=18*10^100+11, and the
  endpoint is phase 13. No width-sized state is allocated.

Run the focused checks and full reconstruction with:

```sh
python -m unittest test_single_loop_transfer test_period21_normal_form test_particle_pump_completion test_particle_contact_transfer test_period21_erodible
python period21_normal_form_audit.py
```

The all-width results follow from the completed finite graph and exact
decomposition; bounded scalar checks audit their implementation. The
canonical no-repeated-frontier theorem remains in force. A new profile
or temporal-clock transformation is still required to use these ideas
for the original subexponential pulse-counting objective.
