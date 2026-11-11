# Contracting a tree edge computes the global sweep sign

For the ordinary sweep A_n on all Catalan states of width n>=1,

    det(A_n) = (-1)^((n-1) C_(n-1)).                       (1)

Consequently A_n is an odd permutation exactly when n is a power of
two greater than one. This also determines the parity of the total
number of cycles, without constructing a single orbit. The proof uses
the plane-tree interpretation directly: positive cycles of one local
gate correspond to contracting a parent and its first child.

This is a global structural theorem, not a formula for the distinguished
canonical period p_n. In particular the terminal-signed sweep has
determinant +1 for every n>=2, despite the varying canonical pulse count.

## 1. Local gate cycles are contracted Catalan trees

Write g_i for the gate at adjacent coordinates i,i+1, with zero-based
indices. It fixes a pair with left occupancy zero. For a pair of mass
s>=1, its positive left occupancies form exactly the cycle

    (s,0) -> (s-1,1) -> ... -> (1,s-1) -> (s,0).           (2)

Fix the other coordinates. For a positive pair (a,b), contract it to
the one coordinate c=a+b-1. The resulting (n-1)-word y has mass n-1.
All its Catalan prefix inequalities agree with the original ones,
except for the removed inequality inside the pair. Conversely, given
y in C_(n-1), replace its coordinate c=y_i by

    (a,c+1-a),       1<=a<=c+1.                            (3)

Every such expansion is Catalan. The prefix before the pair already
has at least i units, so a>=1 supplies the removed prefix inequality;
the inequality after the pair is exactly the one for y after adding
one to both mass and width. Other prefixes are unchanged or shift
mass and width by one together.

Thus, for each i and each y in C_(n-1), (3) is exactly one positive
gate cycle, of length y_i+1. All remaining states have left occupancy
zero and are fixed by g_i.

In preorder outdegree coordinates, a positive-degree vertex is followed
by its first child. Contracting their edge changes their combined degree
from a+b to a+b-1. This is precisely the operation above. The omitted
last leaf in the Catalan-word convention does not change the argument:
gates i=0,...,n-2 contract two recorded vertices, and the final omitted
leaf remains a leaf.

## 2. The sign of an entire sweep

A cycle of length y_i+1 has sign (-1)^y_i. Zero-left fixed points
contribute no sign. Therefore

    det(g_i) = (-1)^(sum_(y in C_(n-1)) y_i).

Signs multiply under composition. Each local gate occurs once in a
sweep, and every contracted word has mass n-1, giving

    det(A_n)
      = (-1)^(sum_y sum_(i=0..n-2) y_i)
      = (-1)^((n-1) C_(n-1)).

The same sign formula holds for any ordering of the same once-used local
gates. This is a statement about their sign; their full cycle structures
need not agree. At n=1 the empty product is the identity, as in (1).

For completeness, Catalan parity follows from factorial valuations:

    v_2(C_m) = s_2(m+1)-1,

where s_2 is the number of ones in binary. Indeed
v_2(k!)=k-s_2(k), by summing the numbers of multiples of powers of two,
and adding one in binary gives the displayed equality after division
by m+1. Hence C_m is odd exactly when m=2^j-1. For m=n-1>0 this is odd,
so (1) is negative exactly at n=2^j with j>=1.

## 3. Two global cycle parities and the terminal twist

Let c_n be the number of all cycles, and e_n the number with even
primitive length. The usual cycle-sign identities give

    e_n = [n is a power of two greater than one] mod 2,
    c_n = C_n + (n-1) C_(n-1) mod 2.                      (4)

Thus c_n is odd exactly when n is a power of two or one less than a
power of two. These statements include n=1 and require no cycle census.

Now use the terminal bit to sign the permutation matrix:

    W_n e_x = (-1)^(x_(n-1)) e_(A_n x).

Every terminal coordinate in C_n is zero or one, and deleting a terminal
one is a bijection from the terminal-one section to C_(n-1). Consequently

    det(W_n) = det(A_n) (-1)^C_(n-1)
             = (-1)^(n C_(n-1))
             = +1 for every n>=2.                         (5)

At n=1 it is -1. On a whole blockless cycle the product of its terminal
signs is (-1)^v, the same parity that controls the physical payload's
period doubling on a cycle meeting the terminal-one section. The number
of cycles with odd v has parity C_(n-1), so for n>=2 it has the same
parity as e_n. Individual cycle parities, including the canonical one,
are not determined by these aggregate identities.

## 4. The aggregate cycle inventory of the local gates

The contraction gives more than the sign. Put m=n-1>=1. Across all m
gates, the number K_l of positive gate cycles of length l is

    K_1 = binomial(2m-1,m-1) - C_m,
    K_l = binomial(2m-l,m-1),              2<=l<=m+1.       (6)

The additional zero-left fixed points, summed across the gates, number

    Z = m (C_(m+1)-2C_m).                                 (7)

To see (6), append the omitted final leaf to each Catalan m-word. Among
all plane trees with m edges, the total number of vertices of outdegree
k is binomial(2m-k-1,m-1). One elementary counting proof uses degree
words of length m+1 and sum m. Their increments degree-1 sum to -1;
the cycle lemma gives one valid tree rotation among the m+1 positions.
Here this follows by rotating after the first global minimum of the
partial sums: all proper new partial sums are nonnegative and the final
one is -1. The integer strict inequalities before that first minimum
also give uniqueness.
Every rotation class has size m+1 because gcd(m,m+1)=1. Marking a
degree-k position and dividing the rotation count by m+1 gives the
number of weak compositions of m-k into m coordinates, as claimed.
Remove one omitted degree-zero leaf per tree, then set l=k+1.

For (7), the total size of all positive gate cycles is

    sum_y sum_i (y_i+1) = 2m C_m.

There are m C_(m+1) state/gate pairs altogether; the difference consists
of zero-left fixed points. In particular

    Z + sum_l l K_l = m C_(m+1),
    product_(i=0..n-2) det(I-z g_i)
       = (1-z)^Z product_(l=1..n) (1-z^l)^K_l.             (8)

This product of local characteristic determinants is not
det(I-z A_n). The latter depends on composing the noncommuting gates.
Equations (6)--(8) provide exact local spectral data, but do not remove
that composition problem or evaluate the canonical root resolvent.

## 5. Implementation and verification

[gate_contraction_sign.py](gate_contraction_sign.py) evaluates the three
cycle parities and both determinants using binary power-of-two tests.
It does not construct Catalan numbers or orbits for those queries. The
factored local inventory uses O(n) binomial counts; its output integers
have O(n) bits. No characteristic polynomial of exponential degree is
expanded.

Five tests check every positive contraction/expansion at small widths,
local gate inventories, complete sweep parities, the width-one exception,
and direct queries at width 2^100. The
[independent audit](results/gate-contraction-sign.json), produced by
[gate_contraction_audit.py](gate_contraction_audit.py), exhausts all local
gate cycles through width ten (203,526 gate evaluations). It also follows
every ordinary cycle through width twelve, covering 290,511 Catalan
states, and compares each step with a separate scalar implementation.
Each full-sweep implementation costs 290,511 sweeps and 3,079,518 gates.
The five source hashes in the saved result match the verified files.

For example, width twelve has 3,452 cycles, with aggregate sign +1.
This agrees with (4), but that census is not needed by the theorem or
the sign evaluator. Nor is it a computation of all-width canonical
periods: the proof determines global parities and local spectra only.
