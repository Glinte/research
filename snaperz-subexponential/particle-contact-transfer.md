# A four-letter particle transfer for erodible fixed-period states

The [prefix increment transfer](gap-transfer.md) lowers the construction
bound to poly(p) times 2.58^p using cyclic runs and restrictions on
their neighbors.

**Theorem.** For a supplied temporal period p>=1, all erodible Catalan
states fixed by A^p have an exact spatial transfer with at most

    binom(2p,p) <= 4^p

frontiers. The complete graph is constructible in poly(p)*8^p bit work.
It counts states at any specified width and decides whether their widths
are bounded. This improves the previous
[cell-flux construction](periodic-contact-transfer.md), whose bound was
exp(O(p log(p+1))). Both count time-zero states, including those whose
primitive period properly divides p; neither assumes a primitive-period
oracle.

The new representation completes period 21 and discovers an
[infinite erodible family](period21-erodible-family.md). This disproves
the general erodible contact-lattice and period-at-least-width conjectures.
The parameter p is supplied and can be much larger than spatial width n.
The construction is therefore not a subexponential canonical pulse counter.

## 1. Exact particle frontiers

Use the particle heights H_i(t)=i-p_i(t), with temporal indices modulo p.
A frontier is (H,q), where min H=1 and q(t) in {-1,0,1} records the exact
allowed next-join bits: both, only zero, or only one. The
[family proof](period21-erodible-family.md#1-particle-profiles-and-exact-boundary-requirements)
derives the Catalan conditions, velocities, next-join meaning, and
equivalence of erodibility to every particle profile having minimum one.

The initial frontier is ((1)^p,(-1)^p) and represents **one** particle.
For a proposed next height profile K, the existing requirement q gives

    q(t)= 1: K(t)=H(t)+1,
    q(t)= 0: 1<=K(t)<=H(t),
    q(t)=-1: 1<=K(t)<=H(t)+1.

At phase t the incoming velocity is H(t)-H(t+1) and the old gap is
1+H(t)-K(t). For each possible next-join bit, the proved local carrier
rule gives the new particle's velocity and hence K(t+1). If both join
bits give the same successor, merge them into one free requirement.
Otherwise each successor has its uniquely forced bit. Close the temporal
walk and require min K=1. End at a frontier with no forced-one requirement
to impose the ordinary right boundary at every phase.

These rules are necessary and sufficient. Reading an accepted path gives
a complete ordinary periodic Catalan history and contact at every cut.
Conversely, an erodible state fixed by A^p supplies all these particle
profiles. Its deterministic history also determines the exact requirement
sets uniquely. Thus accepted paths and physical time-zero states are in
bijection. Different choices of a free bit do not create multiple paths.

## 2. Four letters and the uniform bound

Inspect the carrier table at a noninitial particle. In terms of the
height increment Delta H=H(t+1)-H(t), the only possibilities are

| Increment | Next-join requirement | Letter |
| ---: | --- | --- |
| -1 | forced zero | D |
| +1 | free | U |
| 0 | free | F |
| 0 | forced one | J |

The initial all-one profile uses only F. The word of p letters determines
the increments and requirements; normalizing the minimum height to one
determines H uniquely. Temporal closure requires equal numbers of U and
D. Consequently the number of possible frontiers is at most

    [x^0](x + 2 + x^-1)^p
      = [x^p](1+x)^(2p)
      = binom(2p,p).

This is a connection to closed lattice walks with two colors of horizontal
step. It is an upper bound, not an assertion that every such word is
reachable. The contact minimum is essential: without it the same word
could be shifted to arbitrarily large heights.

Each height is at most 1+floor(p/2). For one source frontier there are
O(p) possible initial K(0), and at most two temporal successors per step.
Enumeration, exact requirement merging, and normalization therefore cost
poly(p)*2^p per frontier. Over at most 4^p frontiers this is poly(p)*8^p,
including polynomial bit costs for O(log(p+1))-bit heights and O(p)-bit
graph addresses. Explicit edges and weighted multiplicities obey the
same bound. This is a worst-case construction bound; the operation ledger
in the code measures only selected operations.

## 3. Counts, rationality, and the rotation quotient

Let B be the weighted adjacency matrix, e the initial vector, and a the
accepting indicator. Including the empty state, the width series is

    E_p(z) = 1 + z e^T (I-zB)^(-1) a.

In particular, the coefficient of z^n for n>=1 is e^T B^(n-1) a. The
leading z accounts for the initial particle. Trimming vertices that
cannot reach acceptance gives a finite polynomial precisely when the
remaining graph is acyclic; a surviving directed cycle gives unbounded
accepted width. Weighted dynamic programming counts through width n
with exp(O(p))*poly(n) bit work. Counts can have O(n) bits; this statement
does not promise bit complexity polynomial in log n.

Simultaneous temporal rotation acts on frontiers and transitions. The
initial frontier is fixed and acceptance is invariant. Thus the number
of raw successors in each rotation orbit is independent of the selected
representative. Sum those numbers as edge multiplicities: this exact
weighted quotient retains time-zero state counts. Deduplicating targets
without weights would instead undercount. A profile whose primitive
temporal period divides p must not receive an automatic factor p.

[particle_contact_transfer.py](particle_contact_transfer.py) enumerates
distinct raw profiles before rotation, uses an iterative temporal search,
and explicitly caps frontiers, candidate profiles, and selected work.
A cap returns an inconclusive record without a counting or support
classification. The generic graph routines receive a dummy width-zero
source to handle the one-particle initial condition correctly.

## 4. Fresh verification and the first infinite case

The [audit](particle_contact_audit.py) and its
[saved result](results/particle-contact-transfer.json) rebuild both
representations independently through period 20. Every complete all-width
polynomial agrees. All their maximum widths are at most their supplied
period. Fresh scalar enumeration checks all 23,713 nonempty Catalan states
through width ten in 826 cycles, using independent erasure on one source
per cycle; all period-divisor counts through period 21 agree.

At period 21 the completed rotation quotient has 48,560 frontiers, 48,742
weighted edge positions, and 156 frontiers that can reach acceptance.
It has infinite support. Construction records 9,355,090 selected operations,
including 4,290,790 carrier evaluations and 2,038,116 temporal-walk nodes.
The former cell-flux audit had capped at this period. The subsequent
[pump audit](particle-pump-completion.md#7-verification) also completes
period 22, with finite maximum erodible width nineteen.

There are 63 erodible width-22 states fixed by A^21. One is

    (1,3,0,1,1,0,3,1,2,1,0,0,0,1,2,0,2,1,2,1,0,0).

Its ordinary primitive period is 21, its erasure time is 59, and its
contact rank is 21. Since the complete graphs at all periods <=20 have
maximum width no greater than period, **22 is the smallest width of an
erodible counterexample to p>=n**. Likewise 21 is the smallest temporal
period admitting erodible states of unbounded width. These are exhaustive
finite-transfer certificates, separate from the explicit all-k pump proof.

The quotient tests also compare against the unquotiented particle graph
through period ten, exercise the four-letter encoding, and check capped
outputs. Run:

    python -m unittest test_particle_contact_transfer test_period21_erodible
    python particle_contact_audit.py

The new family supplies the previously missing erodible fixed-period
example. It does not automatically satisfy canonical feature tables or
the sixteen-zero suspension promise used by earlier filter obstructions;
that suspension requires a return duration at least 467. Nor does the
smaller frontier bound remove the cost of constructing an unknown long
canonical history. The useful next question is which repeating particle
boundaries can be recognized and composed without constructing that whole
history.
