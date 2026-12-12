# Counting binary returns on critical rings by duration

Consider the [aligned critical flow](orbit-lift-flow.md) on d labelled
boxes of total mass d. A binary row has one unit per box, with bit
e_i indicating that the unit waits at box i. Write N_T(d) for the
number of the 2^d binary sources whose first positive visit to any
binary row takes exactly T ticks.

**Theorem.** For prescribed T the width series of N_T is rational.
The [algorithm](orbit_lift_returns.py) constructs it in exp(O(T))
bit work. Given a modulus m it evaluates N_T(d) modulo m using

    exp(O(T)) poly(log d + log(m+1))

bit work, including construction. Exact counts instead cost
exp(O(T)) poly(d). In particular the cost is subexponential in d for
T=o(d). This is a fixed-duration count. No upper bound on the actual
return time follows. The [canonical embeddings](critical-canonical-embedding.md)
in critical rings can avoid the exceptional section altogether.

Already T=6 gives exponentially many first returns. These binary
sources are exactly the cyclic concatenations of 01 and 011 with at
least one occurrence of 011. If

    a_0=3,    a_1=0,    a_2=2,    a_j=a_(j-2)+a_(j-3) for j>=3,

then N_6(d)=a_d-2[2 divides d]. These are counts of labelled words
and include repetitions of shorter spatial words.

## 1. One edge by the inverse position rule

Both constants have first return one, and every nonconstant binary
source has even first return by the flow theorem. Set T=2r. Through
a first return each box sends exactly r units. Write w for their
sorted departure ticks including repetitions. The cumulative bound
(4) of the flow theorem gives

    0 <= w_j <= 2j+1,             0<=j<r.                 (1)

These words are the possible vertices of a graph. Given w on the
right and v on its left, draw w --> v with final digit f if

    F_2^(-1)(0,1,3+e,5+w) = (0,0,3+v,3+2r+f),            (2)

where e,f are bits and the additions on w and v act on all entries.
Here e=v_0, the initial bit on the left. The map in (2) is the
[inverse position scan](fuss-sweep.md) on r+3 ranks.

To check the edge, prepare an empty box and feed it the arrivals
on the left side of (2). The first two arrivals produce two units
at time two. The arrival at 3+e leaves state (1-e,e) at time five.
Now feed w at the shifted times 5+w. If this gives the desired
outputs at 5+v, the box has one unit left after the 2r ticks, and
without further arrivals emits it at 5+2r+f for final state (1-f,f).
The input satisfies the ordinary 2-Dyck bounds by (1). Thus the
[isolated response](orbit-lift-flow.md) subtracts two from these
departure times to give exactly (2). The same calculation in
reverse proves sufficiency. At time zero of the unshifted interval
a source bit zero sends one. A source bit one sends nothing and
always sends at least one at time one, proving e=v_0.

Only two candidates per w are needed, trying the two values of e.
The implementation also shortens vertex enumeration by causality.
Starting with the empty history, extend every t-entry history of
right-neighbor emissions to t+1 local emissions with both possible
initial bits, then remove duplicates. The local rule uses just
those t entries. Inductively every possible t+1 history on every
binary ring is included. At depth 2r retain the outputs of mass r
satisfying (1). Finally remove edges on no closed walk.

## 2. First visits and a rational series

A closed walk of length d prescribes one row of bits and compatible
histories. Chronological induction on the flow rule reconstructs
every box of the actual orbit. Thus each source gives at most one
walk, with a fixed box used as the trace origin. Conversely every
first visit of duration 2r gives such a closed walk.

For nonconstant sources exclude any walk with a common cut k for
some 1<=k<r, where the cut test at a vertex is

    w_k >= 2k.                                             (3)

By (1) this is exactly k units sent in the first 2k ticks. When
true at every box, flow conservation gives one unit remaining in
each box at that time. Conversely, an earlier first return has
even duration 2k and each box has then sent k units. This proves
the exclusion. The constant zero bit source sends 2r units per
box so never occurs. The constant one bit source sends 2r-1 units
and occurs only at r=1, where it is the sole walk and is discarded.

For r>=2, let A_S be the adjacency matrix restricted to the vertices
satisfying all tests (3) for k in S. Then

    N_(2r)(d) = sum_(S subset of {1,...,r-1}) (-1)^|S| tr(A_S^d).
                                                               (4)

One matrix with D(z)=det(I-zA) contributes -zD'(z)/D(z) to the
series starting at d=1. This follows by the eigenvalue factorization
with multiplicities, or by formal matrix differentiation. Newton
identities compute D from the first dim(A) traces. For evaluating
at larger d the reciprocal polynomial gives a power recurrence,
so repeated squaring modulo that monic polynomial suffices, even
for composite integer moduli.

All history sets have size at most 2^(2r), and (4) uses at most
2^(r-1) subsets. Every matrix has row sums at most two. The traces
used in construction have O(dim(A)+log dim(A)) bits, and the same
bound suffices for determinant coefficients by the eigenvalue
bound two. These give the stated bit costs. For exact queries one
can for example use the modulus 2^d+1 since N_T(d)<=2^d.

## 3. Small durations

In the table a polynomial D denotes the series -zD'/D. Signs
outside the parentheses apply to the series. The middle column
counts vertices on closed walks before excluding earlier visits.

| T | Vertices | Series for first visits |
|---:|---:|---|
| 2 | 1 | zero |
| 4 | 2 | (1-z^2) |
| 6 | 4 | (1-z^2-z^3) minus (1-z^2) |
| 8 | 3 | (1-z^3) |
| 10 | 4 | (1-z^4) |
| 12 | 3 | zero |
| 14 | 44 | (1-z^3-3z^4+3z^7-z^8) minus (1-z^3) minus (1-z^4) |

For T=6 write a vertex by its three unit times. Its graph consists
of the two circuits

    115 --> 035 --> 115,
    115 --> 124 --> 033 --> 115.

They spell 01 and 011 on reading box labels in spatial order up
to cyclic rotation. Condition (3) removes only the pure two-cycle
repetitions. The trace recurrence in the introduction follows, with
exponential growth for example by concatenating either three copies
of the length-two block or two of the length-three block freely.

Run `python3 -m unittest test_orbit_lift_returns`. The tests check
(2) against direct queue responses on every allowed input through
r=5, compare (4) to actual first visits through d=8 and T=20,
verify the table, and exercise exact and modular powering.
